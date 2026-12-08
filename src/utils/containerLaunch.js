/**
 * The one dockerode path for starting workflow containers:
 * create -> attach -> start -> wait -> stop/remove. `User` always comes from the
 * locked container-user mode (containerUser.js), so nothing skips the probe.
 *
 * Containers get `HostConfig.Init: true`: otherwise the workflow shell is PID 1,
 * the kernel drops SIGTERM, and Stop always waits the full timeout before
 * SIGKILL. If the engine has no init binary the container is recreated without
 * it (remembered per engine connection).
 */
const { PassThrough } = require("stream");
const { applyUserMode } = require("./containerUser");
const { applyEngineHostConfig, engineId, getCachedRuntime, prepareBindMounts } = require("./containerRuntime");
const { AMD64, qualify } = require("./images");

const STOP_TIMEOUT_SECONDS = 10;
// Every workflow container carries it, so leftovers can be found and only
// PipeCraft's own containers are ever removed by name.
const APP_LABEL = "pipecraft.app";
const initUnsupportedEngines = new Set();

const errorText = (err) => String(err?.json?.message || err?.message || err || "");
const statusOf = (err) => err?.statusCode || Number(/HTTP code (\d{3})/.exec(errorText(err))?.[1]) || null;
// remove(): 404 = gone; a 409 "is running" is not benign (needs force), only "already in progress" is.
const benignRemove = (err) => statusOf(err) === 404 || (statusOf(err) === 409 && /already in progress/i.test(errorText(err)));

/** Stop (SIGTERM, SIGKILL after `timeout` s), then remove. Safe if already stopped or gone. */
async function stopAndRemoveContainer(container, timeout = STOP_TIMEOUT_SECONDS) {
  if (!container) return;
  try {
    await container.stop({ t: timeout });
  } catch (err) {
    if (![304, 404].includes(statusOf(err))) console.warn("Non-fatal stop error:", err);
  }
  try {
    await container.remove({ v: true });
  } catch (err) {
    if (benignRemove(err)) return;
    // Still running (stop failed) or stuck: force, so the next run's name is free.
    await container.remove({ v: true, force: true }).catch((e) => benignRemove(e) || console.warn("Non-fatal remove error:", e));
  }
}

/** Force-remove containers labelled `label` ("key=value"); `stoppedOnly` spares running ones. */
async function sweepByLabel(docker, label, { stoppedOnly = false } = {}) {
  try {
    const list = await docker.listContainers({ all: true, filters: { label: [label] } });
    const doomed = list.filter((c) => !stoppedOnly || c.State !== "running");
    await Promise.all(doomed.map((c) => docker.getContainer(c.Id).remove({ v: true, force: true }).catch(() => {})));
  } catch {
    // engine gone: nothing more to do
  }
}

/** Build the dockerode create config; the only place engine-specific bind/HostConfig fixes are applied. */
function buildCreateConfig(spec, userMode, { init = true } = {}) {
  const { imageName, containerName, command, env = [], binds = [], workingDir, hostConfig = {} } = spec;
  return applyUserMode(
    {
      Image: qualify(imageName),
      name: containerName,
      Labels: { [APP_LABEL]: "1" },
      Tty: false,
      AttachStdout: true,
      AttachStderr: true,
      platform: AMD64, // dockerode sends create options as the query too; Docker reads lowercase "platform"
      Env: env,
      HostConfig: { ...applyEngineHostConfig(hostConfig), Binds: prepareBindMounts(binds), ...(init ? { Init: true } : {}) },
      ...(Array.isArray(command) && command.length ? { Cmd: command } : {}),
      ...(workingDir ? { WorkingDir: workingDir } : {}),
    },
    userMode
  );
}

/**
 * Collect a container's demuxed output; resolves to `{ stdout, stderr }` once
 * both streams end. Each chunk is echoed to the console and, if given, `log`.
 */
function collectStreams(stdoutStream, stderrStream, { log = null, sanitizeChunk = null } = {}) {
  return new Promise((resolve) => {
    const out = { stdout: "", stderr: "" };
    let open = 2;
    for (const [stream, key] of [[stdoutStream, "stdout"], [stderrStream, "stderr"]]) {
      stream.on("data", (data) => {
        const text = sanitizeChunk ? sanitizeChunk(data.toString()) : data.toString();
        console.log(text);
        out[key] += text;
        if (log) log.write(text);
      });
      stream.on("end", () => (open -= 1) || resolve(out));
    }
  });
}

/** The engine could not find/run its init binary (docker-init, catatonit). */
const isInitError = (err) => /docker-init|catatonit|\btini\b|container-init binary/i.test(errorText(err));

/**
 * How a run ended. A user-requested stop is "stopped" whatever the exit code
 * (143, 137, 130, 1, or 0 from a script that traps SIGTERM); without one, 137
 * (often out of memory) is an error.
 */
function classifyRunEnd({ stopRequested = false, statusCode = null, error = null } = {}) {
  if (stopRequested) return "stopped";
  return !error && statusCode === 0 ? "success" : "error";
}

async function createAttachStart(docker, createConfig, handleStreams, shouldAbort) {
  const container = await docker.createContainer(createConfig);
  try {
    // Stop pressed during create/attach/start: the Stop button's own stop call
    // may have missed this container, so remove it here instead of running it.
    const abortIfRequested = async (stopFirst) => {
      if (!shouldAbort?.()) return;
      if (stopFirst) await stopAndRemoveContainer(container, 0);
      throw Object.assign(new Error("Workflow stopped"), { stopped: true });
    };
    await abortIfRequested(false);
    const attachStream = await container.attach({ stream: true, stdout: true, stderr: true });
    const stdoutStream = new PassThrough();
    const stderrStream = new PassThrough();
    container.modem.demuxStream(attachStream, stdoutStream, stderrStream);
    const endStreams = () => {
      for (const stream of [stdoutStream, stderrStream]) {
        try { stream.end(); } catch (err) { console.debug("stream.end failed:", err && err.message); }
      }
    };
    attachStream.on("end", endStreams);
    attachStream.on("close", endStreams);
    const logPromise = handleStreams(stdoutStream, stderrStream);
    await abortIfRequested(false);
    await container.start();
    await abortIfRequested(true);
    return { container, logPromise, endStreams };
  } catch (err) {
    err.container = container;
    throw err;
  }
}

/**
 * Run one container to completion. `handleStreams(stdout, stderr)` must resolve
 * to `{ stdout, stderr }` once both streams end.
 */
async function launchContainer(docker, spec, { userMode, handleStreams = collectStreams, shouldAbort = null }) {
  const key = engineId(getCachedRuntime());
  let container = null;
  try {
    let started;
    for (const init of initUnsupportedEngines.has(key) ? [false] : [true, false]) {
      try {
        started = await createAttachStart(docker, buildCreateConfig(spec, userMode, { init }), handleStreams, shouldAbort);
        break;
      } catch (err) {
        container = err.container || null;
        if (!init || err.stopped || !isInitError(err)) throw err;
        console.warn("Container engine has no init binary; running without Init:", errorText(err));
        initUnsupportedEngines.add(key);
        await stopAndRemoveContainer(container, 0);
        container = null;
      }
    }
    container = started.container;
    const data = await container.wait();
    started.endStreams();

    let output = { stdout: "", stderr: "" };
    try {
      // Give the log streams 2 s to drain after the container exits.
      let timer;
      output = await Promise.race([
        started.logPromise,
        new Promise((_, reject) => { timer = setTimeout(() => reject(new Error("timeout")), 2000); }),
      ]).finally(() => clearTimeout(timer));
    } catch (err) {
      console.debug("log drain timeout or error:", err && err.message);
    }
    return { StatusCode: data.StatusCode, stdout: output.stdout || "", stderr: output.stderr || "" };
  } finally {
    await stopAndRemoveContainer(container);
  }
}

function resetInitSupportForTests() {
  initUnsupportedEngines.clear();
}

module.exports = {
  APP_LABEL,
  buildCreateConfig,
  classifyRunEnd,
  collectStreams,
  errorText,
  launchContainer,
  resetInitSupportForTests,
  stopAndRemoveContainer,
  sweepByLabel,
};
