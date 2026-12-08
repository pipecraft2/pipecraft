/**
 * The one dockerode path for starting workflow containers:
 * create -> attach -> start -> wait -> stop/remove.
 *
 * Every container PipeCraft runs goes through `launchContainer`, which always
 * sets `User` from the locked container-user mode (see containerUser.js), so
 * nothing can skip the per-engine probe.
 *
 * Containers get `HostConfig.Init: true` (docker-init / Podman's catatonit as
 * PID 1). Without it the workflow shell is PID 1, the kernel drops SIGTERM, and
 * Stop always waits the full timeout before SIGKILL. If the engine has no init
 * binary, the container is recreated without it (and Init is skipped for the
 * rest of the session).
 */

const { PassThrough } = require("stream");
const { applyUserMode } = require("./containerUser");

const STOP_TIMEOUT_SECONDS = 10;

// Engines (by dockerode connection) that have no init binary.
const initUnsupportedEngines = new Set();

function engineKeyOf(docker) {
  const o = (docker && docker.modem) || {};
  return [o.socketPath || "", o.host || "", o.port || "", o.protocol || ""].join("|");
}

function errorText(err) {
  return String((err && (err.json?.message || err.message)) || err || "");
}

function statusOf(err) {
  if (err && err.statusCode) {
    return err.statusCode;
  }
  const match = /HTTP code (\d{3})/.exec(errorText(err));
  return match ? Number(match[1]) : null;
}

/** stop(): 304 = already stopped, 404 = gone. */
function ignorableStopError(err) {
  const status = statusOf(err);
  return status === 304 || status === 404;
}

/**
 * remove(): 404 = gone; 409 only when a removal is already in progress.
 * A 409 "container is running" is NOT ignorable: it needs the force fallback.
 */
function ignorableRemoveError(err) {
  const status = statusOf(err);
  if (status === 404) {
    return true;
  }
  return status === 409 && /already in progress/i.test(errorText(err));
}

/**
 * Stop with a grace period (SIGTERM, then SIGKILL after `timeout` seconds),
 * then remove. Safe on containers that already exited or are gone.
 */
async function stopAndRemoveContainer(container, timeout = STOP_TIMEOUT_SECONDS) {
  if (!container) {
    return;
  }
  try {
    await container.stop({ t: timeout });
  } catch (err) {
    if (!ignorableStopError(err)) {
      console.warn("Non-fatal stop error:", err);
    }
  }
  try {
    await container.remove({ v: true });
  } catch (err) {
    if (!ignorableRemoveError(err)) {
      // Still running (stop failed) or stuck: force so the next run's name is free.
      try {
        await container.remove({ v: true, force: true });
      } catch (forceErr) {
        if (!ignorableRemoveError(forceErr)) {
          console.warn("Non-fatal remove error:", forceErr);
        }
      }
    }
  }
}

function waitWithTimeout(promise, ms) {
  return new Promise((resolve, reject) => {
    const timer = setTimeout(() => reject(new Error("timeout")), ms);
    promise.then(
      (value) => {
        clearTimeout(timer);
        resolve(value);
      },
      (err) => {
        clearTimeout(timer);
        reject(err);
      }
    );
  });
}

/** Build the dockerode create config. Pure; exported for tests. */
function buildCreateConfig(spec, userMode, { init = true } = {}) {
  const { imageName, containerName, command, env = [], binds = [], workingDir, hostConfig = {} } = spec;
  const createConfig = {
    Image: imageName,
    name: containerName,
    Tty: false,
    AttachStdout: true,
    AttachStderr: true,
    Platform: "linux/amd64",
    Env: [...env],
    HostConfig: { ...hostConfig, Binds: binds },
  };
  if (init) {
    createConfig.HostConfig.Init = true;
  }
  if (Array.isArray(command) && command.length > 0) {
    createConfig.Cmd = command;
  }
  if (workingDir) {
    createConfig.WorkingDir = workingDir;
  }
  return applyUserMode(createConfig, userMode);
}

/** The engine could not find/run its init binary (docker-init, catatonit). */
function isInitError(err) {
  return /docker-init|catatonit|\btini\b|container-init binary/i.test(errorText(err));
}

/**
 * How a finished or failed run should be reported. A user-requested stop is
 * "stopped" whatever the exit code (143 SIGTERM, 137 SIGKILL, 130, 1, or 0 from
 * a script that traps SIGTERM). Without a stop request, 137 is a kill (often
 * out of memory) and is reported as an error.
 */
function classifyRunEnd({ stopRequested = false, statusCode = null, error = null } = {}) {
  if (stopRequested) {
    return "stopped";
  }
  if (!error && statusCode === 0) {
    return "success";
  }
  return "error";
}

async function createAttachStart(docker, createConfig, handleStreams, shouldAbort) {
  const container = await docker.createContainer(createConfig);
  try {
    const abortError = () => {
      const error = new Error("Workflow stopped");
      error.stopped = true;
      return error;
    };
    // Stop pressed while this container was being created: the Stop button's
    // own stop call got "no such container". Remove it without starting it.
    if (shouldAbort && shouldAbort()) {
      throw abortError();
    }
    const abortIfRequested = async () => {
      if (shouldAbort && shouldAbort()) {
        // Also stops a start that raced with the Stop button's own stop call.
        await stopAndRemoveContainer(container, 0);
        throw abortError();
      }
    };
    const attachStream = await container.attach({ stream: true, stdout: true, stderr: true });
    const stdoutStream = new PassThrough();
    const stderrStream = new PassThrough();
    container.modem.demuxStream(attachStream, stdoutStream, stderrStream);
    const endStreams = () => {
      try { stdoutStream.end(); } catch (err) { console.debug("stdoutStream.end failed:", err && err.message); }
      try { stderrStream.end(); } catch (err) { console.debug("stderrStream.end failed:", err && err.message); }
    };
    attachStream.on("end", endStreams);
    attachStream.on("close", endStreams);
    const logPromise = handleStreams(stdoutStream, stderrStream);
    // Stop pressed during attach: do not start it.
    if (shouldAbort && shouldAbort()) {
      throw abortError();
    }
    await container.start();
    await abortIfRequested();
    return { container, logPromise, endStreams };
  } catch (err) {
    err.container = container;
    throw err;
  }
}

/**
 * Run one container to completion.
 * `handleStreams(stdout, stderr)` must resolve to `{ stdout, stderr }` once
 * both streams end. Binds must already be prepared for the engine.
 */
async function launchContainer(docker, spec, { userMode, handleStreams, shouldAbort = null }) {
  let container = null;
  const engineKey = engineKeyOf(docker);
  try {
    let started;
    const useInit = !initUnsupportedEngines.has(engineKey);
    try {
      started = await createAttachStart(docker, buildCreateConfig(spec, userMode, { init: useInit }), handleStreams, shouldAbort);
    } catch (err) {
      if (!useInit || err.stopped || !isInitError(err)) {
        container = err.container || null;
        throw err;
      }
      console.warn("Container engine has no init binary; running without Init:", errorText(err));
      initUnsupportedEngines.add(engineKey);
      await stopAndRemoveContainer(err.container, 0);
      try {
        started = await createAttachStart(docker, buildCreateConfig(spec, userMode, { init: false }), handleStreams, shouldAbort);
      } catch (retryErr) {
        container = retryErr.container || null;
        throw retryErr;
      }
    }
    container = started.container;
    const data = await container.wait();
    started.endStreams();

    let stdout = "";
    let stderr = "";
    try {
      const res = await waitWithTimeout(started.logPromise, 2000);
      stdout = res.stdout || "";
      stderr = res.stderr || "";
    } catch (err) {
      console.debug("log drain timeout or error:", err && err.message);
    }
    return { StatusCode: data.StatusCode, stdout, stderr };
  } finally {
    await stopAndRemoveContainer(container);
  }
}

function resetInitSupportForTests() {
  initUnsupportedEngines.clear();
}

module.exports = {
  STOP_TIMEOUT_SECONDS,
  buildCreateConfig,
  classifyRunEnd,
  ignorableRemoveError,
  ignorableStopError,
  isInitError,
  launchContainer,
  resetInitSupportForTests,
  stopAndRemoveContainer,
  waitWithTimeout,
};
