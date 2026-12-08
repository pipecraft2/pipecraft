/**
 * Pick the user that workflow containers run as, by measuring it.
 *
 * Whether files written into a bind mount end up owned by the host user
 * depends on the engine (Docker / Podman), how it runs (rootful, rootless,
 * userns-remap, Desktop VM) and the host OS. Instead of guessing from flags,
 * a tiny busybox container writes a file into a host folder and we look at who
 * owns it on the host:
 *
 *   1. run as <uid>:<gid>          -> owned by the host user: use it
 *                                     (native Linux, rootful Docker/Podman)
 *   2. otherwise run as 0:0        -> owned by the host user: use it
 *                                     (rootless Docker/Podman, Docker Desktop)
 *   3. otherwise <uid>:<gid> with HostConfig.UsernsMode "host"
 *                                  -> owned by the host user: use it
 *                                     (Docker daemon with userns-remap)
 *   4. otherwise block runs with a clear error.
 *
 * On Windows and macOS hosts the engine runs inside a VM and file sharing
 * makes every written file appear as the host user's, so ownership cannot be
 * measured; 0:0 is used without probing. The same applies to remote engines
 * (tcp:// or ssh:// hosts), whose bind paths are not on this machine.
 *
 * Results are cached per engine (engine type + socket/host + engine version),
 * so switching engines back and forth does not re-probe, while a new socket or
 * engine version does. Callers lock one result per workflow run, so every
 * container of a run uses the same user.
 *
 * Plain CommonJS with no Electron/Vue imports so the decision logic can be
 * unit tested with `node --test`.
 */

const fs = require("fs");
const os = require("os");
const path = require("path");

const PROBE_IMAGE = "docker.io/library/busybox:1.36";
const PROBE_MOUNT = "/pipecraft-probe";
const ROOT_USER = "0:0";

const OUTCOME = {
  OWNED: "owned", // file written and owned by the host user
  FOREIGN: "foreign", // file written but owned by another UID (root, subuid, remap)
  DENIED: "denied", // container could not write the file
  ERROR: "error", // container could not be created or started at all
};

/** Classify one probe attempt from the container exit code and the file owner. */
function classifyOutcome({ fileUid, hostUid, error } = {}) {
  if (error) {
    return OUTCOME.ERROR;
  }
  if (fileUid == null) {
    return OUTCOME.DENIED;
  }
  // The exit code does not matter once the file exists: ownership is the signal.
  return Number(fileUid) === Number(hostUid) ? OUTCOME.OWNED : OUTCOME.FOREIGN;
}

/** The attempts, in order. Pure data so the sequence is easy to test. */
function probeAttempts(hostUid, hostGid) {
  const hostUser = `${hostUid}:${hostGid}`;
  return [
    { id: "host-user", user: hostUser, usernsHost: false },
    { id: "root", user: ROOT_USER, usernsHost: false },
    { id: "host-user-userns-host", user: hostUser, usernsHost: true },
  ];
}

function makeMode(attempt, extra = {}) {
  return {
    user: attempt.user,
    usernsHost: Boolean(attempt.usernsHost),
    mode: attempt.id,
    blocked: false,
    error: "",
    ...extra,
  };
}

/**
 * Run the attempts in order and stop at the first one whose file is owned by
 * the host user. `runAttempt(attempt)` resolves to an outcome string or to
 * `{ outcome, detail }`. Never throws; a fully failed probe returns a blocked
 * mode whose `error` explains what happened.
 */
async function decideContainerUser({ hostUid, hostGid, runAttempt }) {
  const history = [];
  for (const attempt of probeAttempts(hostUid, hostGid)) {
    let result;
    try {
      result = await runAttempt(attempt);
    } catch (error) {
      result = { outcome: OUTCOME.ERROR, detail: error?.message || String(error) };
    }
    const outcome = typeof result === "string" ? result : result?.outcome;
    const detail = typeof result === "object" && result ? result.detail || "" : "";
    history.push({ attempt: attempt.id, user: attempt.user, usernsHost: attempt.usernsHost, outcome, detail });
    if (outcome === OUTCOME.OWNED) {
      return makeMode(attempt, { source: "probe", history });
    }
  }
  return {
    user: null,
    usernsHost: false,
    mode: "unusable",
    blocked: true,
    source: "probe",
    history,
    error: blockedMessage(history),
  };
}

function blockedMessage(history) {
  const tried = history
    .map((h) => {
      const how = h.usernsHost ? `${h.user} with --userns=host` : h.user;
      const detail = h.detail ? ` (${h.detail})` : "";
      return `${how}: ${h.outcome}${detail}`;
    })
    .join("; ");
  return (
    "PipeCraft could not find a container user that writes files you own in " +
    "your folders, so workflows are blocked to avoid creating files you " +
    "cannot edit or delete. The container engine may use a user-namespace " +
    "remapping that cannot be turned off for single containers, or folder " +
    `access is denied (e.g. SELinux). Tried ${tried}.`
  );
}

/** Mode used where ownership cannot be measured from this machine. */
function unmeasuredMode(reason) {
  return {
    user: ROOT_USER,
    usernsHost: false,
    mode: "root",
    blocked: false,
    error: "",
    source: reason,
    history: [],
  };
}

/**
 * Hosts/engines where a probe is meaningless. Returns a reason string or "".
 * - Windows/macOS: the engine is in a VM; shared folders always look owned
 *   by the host user and container root is the right choice.
 * - Remote engines: bind paths and file ownership live on another machine.
 */
function skipProbeReason({ platform = process.platform, runtime } = {}) {
  if (platform === "win32" || platform === "darwin") {
    return "non-linux-host";
  }
  const options = runtime?.options || {};
  if (options.host && !options.socketPath) {
    return "remote-engine";
  }
  return "";
}

/** Cache key: engine + endpoint + version. A new socket or version re-probes. */
function engineKey(runtime, version) {
  const options = runtime?.options || {};
  const endpoint = options.socketPath || [options.protocol, options.host, options.port].filter(Boolean).join(":");
  return [runtime?.engine || "unknown", endpoint || "default", version || "unknown"].join("|");
}

/** dockerode create options for a container running as `mode`. */
function applyUserMode(createConfig, mode) {
  if (!mode || mode.blocked || !mode.user) {
    throw new Error(mode?.error || "Container user has not been determined.");
  }
  const config = { ...createConfig, User: mode.user };
  const env = Array.isArray(config.Env) ? [...config.Env] : [];
  if (mode.user !== ROOT_USER) {
    // Images have no passwd entry for the host UID, so HOME would be "/".
    const hasVar = (name) => env.some((entry) => String(entry).startsWith(`${name}=`));
    if (!hasVar("HOME")) {
      env.push("HOME=/tmp");
    }
    if (!hasVar("XDG_CACHE_HOME")) {
      env.push("XDG_CACHE_HOME=/tmp/.cache");
    }
  }
  config.Env = env;
  if (mode.usernsHost) {
    config.HostConfig = { ...(config.HostConfig || {}), UsernsMode: "host" };
  }
  return config;
}

function currentIds() {
  if (typeof process.getuid !== "function") {
    return { uid: null, gid: null };
  }
  return { uid: process.getuid(), gid: process.getgid() };
}

// A probe folder under the home directory mirrors where work folders usually
// live (snap-confined Docker, for example, cannot see the host /tmp).
function makeProbeDir() {
  const bases = [path.join(os.homedir(), ".cache", "pipecraft"), os.tmpdir()];
  for (const base of bases) {
    try {
      fs.mkdirSync(base, { recursive: true });
      return fs.mkdtempSync(path.join(base, "user-probe-"));
    } catch {
      // try the next base
    }
  }
  throw new Error("Could not create a temporary folder for the container user probe.");
}

async function imagePresent(docker, image) {
  try {
    await docker.getImage(image).inspect();
    return true;
  } catch {
    return false;
  }
}

async function pullImage(docker, image) {
  await new Promise((resolve, reject) => {
    docker.pull(image, (err, stream) => {
      if (err) return reject(err);
      if (!stream) return reject(new Error(`Image '${image}' could not be pulled`));
      docker.modem.followProgress(stream, (e) => (e ? reject(e) : resolve()));
    });
  });
}

/** Make sure busybox is available. Resolves false when it cannot be pulled. */
async function ensureProbeImage(docker, image = PROBE_IMAGE) {
  if (await imagePresent(docker, image)) {
    return true;
  }
  try {
    await pullImage(docker, image);
    return true;
  } catch (error) {
    console.warn(`Container user probe: cannot pull ${image}:`, error?.message || error);
    return false;
  }
}

/** Run one attempt: write <dir>/<attempt>.txt as the attempt's user. */
async function runProbeContainer({ docker, image, attempt, probeDir, hostUid, prepareBinds, platform }) {
  const fileName = `${attempt.id}.txt`;
  const hostFile = path.join(probeDir, fileName);
  const binds = prepareBinds([`${probeDir}:${PROBE_MOUNT}`]);
  const createConfig = {
    Image: image,
    // Override image entrypoints (conda activation etc.) on workflow images.
    Entrypoint: ["sh", "-c"],
    Cmd: [`echo pipecraft > ${PROBE_MOUNT}/${fileName}`],
    User: attempt.user,
    Tty: false,
    HostConfig: { Binds: binds, ...(attempt.usernsHost ? { UsernsMode: "host" } : {}) },
  };
  if (platform) {
    createConfig.Platform = platform;
  }
  let container = null;
  let exitCode = null;
  try {
    container = await docker.createContainer(createConfig);
    await container.start();
    const data = await container.wait();
    exitCode = data?.StatusCode;
  } catch (error) {
    return { outcome: OUTCOME.ERROR, detail: error?.message || String(error) };
  } finally {
    if (container) {
      try {
        await container.remove({ v: true, force: true });
      } catch {
        // already gone
      }
    }
  }
  let fileUid = null;
  try {
    fileUid = fs.statSync(hostFile).uid;
  } catch {
    fileUid = null;
  }
  const outcome = classifyOutcome({ fileUid, hostUid });
  const detail = fileUid == null ? `exit ${exitCode}` : `file uid ${fileUid}`;
  return { outcome, detail };
}

/**
 * Measure the container user for one engine. `image` defaults to busybox.
 * Returns a mode object; `deferred: true` means busybox was unavailable and
 * the caller should probe again with a workflow image.
 */
async function probeContainerUser({
  docker,
  runtime,
  image = null,
  platform = process.platform,
  ids = currentIds(),
  prepareBinds = (binds) => require("./containerRuntime").prepareBindMounts(binds),
} = {}) {
  const skip = skipProbeReason({ platform, runtime });
  if (skip) {
    return unmeasuredMode(skip);
  }
  if (ids.uid == null || ids.gid == null) {
    return unmeasuredMode("no-host-uid");
  }

  let probeImage = image;
  let imagePlatform = null;
  if (!probeImage) {
    if (!(await ensureProbeImage(docker))) {
      return { deferred: true, blocked: false, user: null, mode: "deferred", error: "", history: [] };
    }
    probeImage = PROBE_IMAGE;
  } else {
    // Workflow images are amd64-only and pulled for linux/amd64.
    imagePlatform = "linux/amd64";
  }

  const probeDir = makeProbeDir();
  try {
    // Writable by the owner only: a mapped/foreign UID must not succeed by
    // accident through "other" permission bits.
    fs.chmodSync(probeDir, 0o700);
    const mode = await decideContainerUser({
      hostUid: ids.uid,
      hostGid: ids.gid,
      runAttempt: (attempt) =>
        runProbeContainer({
          docker,
          image: probeImage,
          attempt,
          probeDir,
          hostUid: ids.uid,
          prepareBinds,
          platform: imagePlatform,
        }),
    });
    return { ...mode, image: probeImage };
  } finally {
    try {
      fs.rmSync(probeDir, { recursive: true, force: true });
    } catch (error) {
      console.warn("Could not remove probe folder", probeDir, error?.message || error);
    }
  }
}

// ---- per-engine cache --------------------------------------------------------

const cache = new Map(); // key -> mode
const inflight = new Map(); // key -> Promise<mode>

function clearContainerUserCache() {
  cache.clear();
  inflight.clear();
}

async function engineVersion(docker) {
  try {
    const info = await docker.version();
    return info?.Version || info?.ApiVersion || "";
  } catch {
    return "";
  }
}

/**
 * Cached probe for the active engine. Concurrent callers share one probe.
 * With `fallbackImage`, a busybox-less (offline) engine is probed with that
 * image instead; without it such engines return a `deferred` mode.
 */
async function ensureContainerUser({ docker, runtime, fallbackImage = null, probe = probeContainerUser, ...rest } = {}) {
  const version = await engineVersion(docker);
  const key = engineKey(runtime, version);
  const cached = cache.get(key);
  if (cached && !(cached.deferred && fallbackImage)) {
    return cached;
  }
  const inflightKey = cached?.deferred ? `${key}|${fallbackImage}` : key;
  if (inflight.has(inflightKey)) {
    const shared = await inflight.get(inflightKey);
    if (!(shared.deferred && fallbackImage)) {
      return shared;
    }
  }
  const run = (async () => {
    let mode = cached?.deferred ? cached : await probe({ docker, runtime, ...rest });
    if (mode.deferred && fallbackImage) {
      mode = await probe({ docker, runtime, image: fallbackImage, ...rest });
    }
    mode = { ...mode, key };
    cache.set(key, mode);
    console.log(
      `Container user for ${key}: ${mode.blocked ? "blocked" : mode.deferred ? "deferred" : mode.user}` +
        ` (${mode.mode}${mode.source ? `, ${mode.source}` : ""})`,
      mode.history || []
    );
    return mode;
  })();
  inflight.set(inflightKey, run);
  try {
    return await run;
  } finally {
    inflight.delete(inflightKey);
  }
}

/**
 * Per-run lock: the first container of a run resolves the mode (probing with
 * its own image if busybox was unavailable); later containers reuse it.
 */
function createUserLock(resolve) {
  let promise = null;
  return {
    get(fallbackImage) {
      if (!promise) {
        promise = Promise.resolve(resolve(fallbackImage)).then((mode) => {
          if (!mode || mode.deferred) {
            throw new Error("Could not determine which user containers should run as.");
          }
          if (mode.blocked) {
            throw new Error(mode.error);
          }
          return mode;
        });
        // Allow a retry on a later run if this one failed.
        promise.catch(() => {});
      }
      return promise;
    },
  };
}

module.exports = {
  OUTCOME,
  PROBE_IMAGE,
  ROOT_USER,
  applyUserMode,
  classifyOutcome,
  clearContainerUserCache,
  createUserLock,
  decideContainerUser,
  engineKey,
  ensureContainerUser,
  probeAttempts,
  probeContainerUser,
  skipProbeReason,
};
