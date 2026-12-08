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
const { engineId, getCachedRuntime } = require("./containerRuntime");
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

// ---- Engine-specific bind and HostConfig fixes (applied in buildCreateConfig) ----

// True when the last ":..." part of a bind is options (ro/rw/Z), not a path.
function lastSegmentIsMountOptions(segment) {
  if (!segment) {
    return false;
  }
  if (segment.startsWith("/") || segment.startsWith("\\")) {
    return false;
  }
  // SELinux relabel flags are a single letter; must not be treated as a drive letter.
  if (/^[zZ]$/.test(segment)) {
    return true;
  }
  // Reject other single letters (e.g. stray Windows drive-letter fragments).
  if (/^[A-Za-z]$/.test(segment)) {
    return false;
  }
  return /^(ro|rw|z|Z)(,|$)/.test(segment) || segment.includes(",");
}

// Split "host:container[:opts]" safely — Windows drives use "C:" too.
function parseBindSpec(bind) {
  if (!bind || typeof bind !== "string") {
    return null;
  }
  const windowsHost = bind.match(/^([A-Za-z]:[\\/][^:]*):(.*)$/);
  let host;
  let remainder;
  if (windowsHost) {
    host = windowsHost[1];
    remainder = windowsHost[2];
  } else {
    const idx = bind.indexOf(":");
    if (idx === -1) {
      return null;
    }
    host = bind.slice(0, idx);
    remainder = bind.slice(idx + 1);
  }

  const optionSep = remainder.lastIndexOf(":");
  if (optionSep > 0 && lastSegmentIsMountOptions(remainder.slice(optionSep + 1))) {
    return {
      host,
      container: remainder.slice(0, optionSep),
      options: remainder.slice(optionSep + 1),
    };
  }
  return { host, container: remainder, options: "" };
}

function formatBindSpec({ host, container, options }) {
  if (!host || !container) {
    return null;
  }
  return options ? `${host}:${container}:${options}` : `${host}:${container}`;
}

// C:\Users\... → /mnt/c/Users/... (how Podman's Windows VM sees the host disk).
function windowsPathToWslMount(hostPath) {
  const normalized = String(hostPath || "").replace(/\\/g, "/");
  const match = normalized.match(/^([A-Za-z]):\/(.*)$/);
  if (!match) {
    return normalized;
  }
  return `/mnt/${match[1].toLowerCase()}/${match[2]}`;
}

// Rewrite Windows host paths for Podman: use machine mounts if known, else /mnt/<drive>/.
function rewriteHostPathForPodman(hostPath, runtime) {
  if (process.platform !== "win32") {
    return String(hostPath || "").replace(/\\/g, "/");
  }
  const normalized = String(hostPath || "").replace(/\\/g, "/");
  const mounts = Array.isArray(runtime?.machineMounts) ? runtime.machineMounts : [];
  for (const mount of mounts) {
    const source = String(mount.Source || mount.source || "").replace(/\\/g, "/");
    const destination = mount.Destination || mount.destination || mount.Target || mount.target;
    if (!source || !destination) {
      continue;
    }
    if (normalized.toLowerCase().startsWith(source.toLowerCase())) {
      const suffix = normalized.slice(source.length);
      return `${destination}${suffix}`.replace(/\\/g, "/");
    }
  }
  return windowsPathToWslMount(normalized);
}

// Append a mount option like :Z without duplicating it.
function appendBindOption(bind, option) {
  if (!bind) {
    return bind;
  }
  const optionPattern = new RegExp(`(^|,)${option}(,|$)`);
  const lastColon = bind.lastIndexOf(":");
  if (lastColon === -1) {
    return `${bind}:${option}`;
  }
  const lastPart = bind.slice(lastColon + 1);
  if (lastSegmentIsMountOptions(lastPart)) {
    if (optionPattern.test(lastPart) || /(^|,)z(,|$)/i.test(lastPart)) {
      return bind;
    }
    return `${bind},${option}`;
  }
  return `${bind}:${option}`;
}

/**
 * Final pass on HostConfig.Binds before create/run:
 * - Windows Podman: rewrite C:\... → /mnt/c/...
 * - Linux Podman: add :Z for SELinux
 */
function prepareBindMounts(binds) {
  if (!Array.isArray(binds)) {
    return binds;
  }
  const runtime = getCachedRuntime() || {};
  return binds.map((bind) => {
    const parsed = parseBindSpec(bind);
    if (!parsed) {
      return bind;
    }
    let { host, container, options } = parsed;
    if (runtime.engine === "podman" && process.platform === "win32") {
      host = rewriteHostPathForPodman(host, runtime);
    }
    let formatted = formatBindSpec({ host, container, options }) || bind;
    if (runtime.engine === "podman" && process.platform === "linux") {
      formatted = appendBindOption(formatted, "Z");
    }
    return formatted;
  });
}

// Podman 5/6 on WSL uses netavark+nftables. Very old WSL kernels (before
// 2.7.5) cannot apply that ruleset. Do not disable networking by default —
// taxonomy and some pipelines need outbound access. Opt in with
// PIPECRAFT_PODMAN_NETWORK_NONE=1 or localStorage pipecraft.podmanWindowsNetworkNone=1.
function applyEngineHostConfig(hostConfig = {}) {
  const runtime = getCachedRuntime() || {};
  if (
    runtime.engine === "podman" &&
    process.platform === "win32" &&
    !hostConfig.NetworkMode &&
    shouldDisableWindowsPodmanNetwork()
  ) {
    return { ...hostConfig, NetworkMode: "none" };
  }
  return hostConfig;
}

function shouldDisableWindowsPodmanNetwork() {
  if (process.env.PIPECRAFT_PODMAN_NETWORK_NONE === "1") {
    return true;
  }
  try {
    if (typeof localStorage !== "undefined") {
      const stored = localStorage.getItem("pipecraft.podmanWindowsNetworkNone");
      return stored === "1" || stored === "true";
    }
  } catch {
    // Renderer-only storage; ignore in Node/main.
  }
  return false;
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
  prepareBindMounts,
  resetInitSupportForTests,
  stopAndRemoveContainer,
  sweepByLabel,
};
