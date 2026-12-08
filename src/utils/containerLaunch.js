/**
 * The one dockerode path for starting workflow containers:
 * create -> attach -> start -> wait -> stop/remove.
 *
 * Every container PipeCraft runs goes through `launchContainer`, which always
 * sets `User` from the locked container-user mode (see containerUser.js), so
 * nothing can skip the per-engine probe.
 */

const { PassThrough } = require("stream");
const { applyUserMode } = require("./containerUser");

const STOP_TIMEOUT_SECONDS = 10;

function ignorableContainerError(err) {
  const msg = err && err.message ? err.message : "";
  const status = err && err.statusCode;
  // 304 = already stopped, 404 = gone, 409 = removal already in progress.
  return (
    status === 304 ||
    status === 404 ||
    status === 409 ||
    msg.includes("HTTP code 304") ||
    msg.includes("HTTP code 404") ||
    msg.includes("HTTP code 409")
  );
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
    if (!ignorableContainerError(err)) {
      console.warn("Non-fatal stop error:", err);
    }
  }
  try {
    await container.remove({ v: true });
  } catch (err) {
    if (!ignorableContainerError(err)) {
      // Last resort so a stuck container does not block the next run's name.
      try {
        await container.remove({ v: true, force: true });
      } catch (forceErr) {
        if (!ignorableContainerError(forceErr)) {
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
function buildCreateConfig(spec, userMode) {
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
  if (Array.isArray(command) && command.length > 0) {
    createConfig.Cmd = command;
  }
  if (workingDir) {
    createConfig.WorkingDir = workingDir;
  }
  return applyUserMode(createConfig, userMode);
}

/**
 * Run one container to completion.
 * `handleStreams(stdout, stderr)` must resolve to `{ stdout, stderr }` once
 * both streams end. Binds must already be prepared for the engine.
 */
async function launchContainer(docker, spec, { userMode, handleStreams }) {
  const createConfig = buildCreateConfig(spec, userMode);
  let container = null;
  try {
    container = await docker.createContainer(createConfig);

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

    await container.start();
    const data = await container.wait();
    endStreams();

    let stdout = "";
    let stderr = "";
    try {
      const res = await waitWithTimeout(logPromise, 2000);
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

module.exports = {
  STOP_TIMEOUT_SECONDS,
  buildCreateConfig,
  launchContainer,
  stopAndRemoveContainer,
  waitWithTimeout,
};
