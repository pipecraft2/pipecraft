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
 * Results are cached per engine (type + socket/host + version + security
 * options), so switching engines back and forth does not re-probe, while a new
 * socket, version or daemon config does. Blocked results are never cached, so
 * the next run probes again. Callers lock one result per workflow run, so
 * every container of a run uses the same user.
 *
 * Every engine call is bounded by a timeout: a busybox pull that times out is
 * treated like being offline (the first run probes with its own image), and a
 * probe attempt that times out counts as an engine error, and no further
 * attempts are made, so a stalled engine cannot multiply the wait.
 *
 * Plain CommonJS with no Electron/Vue imports so the decision logic can be
 * unit tested with plain Node.
 */

const fs = require("fs");
const os = require("os");
const path = require("path");

const PROBE_IMAGE = "docker.io/library/busybox:1.36";
const PROBE_MOUNT = "/pipecraft-probe";
const ROOT_USER = "0:0";
const PROBE_DIR_PREFIX = "pipecraft-user-probe-";

const DEFAULT_TIMEOUTS = {
  pullMs: 30000, // busybox pull; on timeout probe with the workflow image
  attemptMs: 15000, // one probe container: create + start + wait
  engineMs: 10000, // version / info / image inspect
};

const OUTCOME = {
  OWNED: "owned", // file written and owned by the host user
  FOREIGN: "foreign", // file written but owned by another UID (root, subuid, remap)
  DENIED: "denied", // container ran but could not write the file
  ERROR: "error", // container could not be created, started or finished in time
};

class TimeoutError extends Error {
  constructor(what, ms) {
    super(`${what} timed out after ${ms >= 1000 ? `${Math.round(ms / 1000)} s` : `${ms} ms`}`);
    this.name = "TimeoutError";
    this.timeout = true;
  }
}

function withTimeout(promise, ms, what) {
  let timer = null;
  return Promise.race([
    promise,
    new Promise((_, reject) => {
      timer = setTimeout(() => reject(new TimeoutError(what, ms)), ms);
    }),
  ]).finally(() => clearTimeout(timer));
}

/** Classify one probe attempt from the owner of the file it wrote. */
function classifyOutcome({ fileUid, hostUid } = {}) {
  if (fileUid == null) {
    return OUTCOME.DENIED;
  }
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

/** True when no attempt produced a measurement (all engine errors). */

function allErrored(history) {
  return history.length > 0 && history.every((h) => h.outcome === OUTCOME.ERROR);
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
    const timedOut = typeof result === "object" && result ? Boolean(result.timedOut) : false;
    history.push({ attempt: attempt.id, user: attempt.user, usernsHost: attempt.usernsHost, outcome, detail, timedOut });
    if (outcome === OUTCOME.OWNED) {
      return makeMode(attempt, { source: "probe", history });
    }
    if (timedOut) {
      break;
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
  if (allErrored(history)) {
    return (
      "PipeCraft could not run its small test container to find out which user " +
      "workflows should run as, so workflows are blocked for now. Check that the " +
      "container engine is running and can pull or use the busybox image, and " +
      "that it can access folders in your home directory. Starting a run tries " +
      `again. Tried ${tried}.`
    );
  }
  return (
    "PipeCraft could not find a container user that writes files you own in " +
    "your folders, so workflows are blocked to avoid creating files you " +
    "cannot edit or delete. The container engine may use a user-namespace " +
    "remapping that cannot be turned off for single containers, or folder " +
    `access is denied (e.g. SELinux). Starting a run tries again. Tried ${tried}.`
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

function deferredMode(reason) {
  return { deferred: true, blocked: false, user: null, mode: "deferred", source: reason, error: "", history: [] };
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

/**
 * Cache key: engine + endpoint + version + daemon identity. A new socket,
 * version, or daemon security config (rootless, userns-remap) re-probes.
 */
function engineKey(runtime, version, identity = "") {
  const options = runtime?.options || {};
  const endpoint = options.socketPath || [options.protocol, options.host, options.port].filter(Boolean).join(":");
  return [runtime?.engine || "unknown", endpoint || "default", version || "unknown", identity || ""].join("|");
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

function defaultProbeBases(home = os.homedir()) {
  const cacheHome = process.env.XDG_CACHE_HOME || path.join(home, ".cache");
  return [path.join(cacheHome, "pipecraft"), os.tmpdir()];
}

// mkdtemp creates the folder with mode 0700: writable by the host user only,
// so a mapped/foreign UID cannot succeed by accident through "other" bits.
function makeProbeDir(bases, prefix) {
  for (const base of bases) {
    try {
      fs.mkdirSync(base, { recursive: true });
      return fs.mkdtempSync(path.join(base, prefix));
    } catch {
      // try the next base
    }
  }
  throw new Error("Could not create a temporary folder for the container user probe.");
}

async function imagePresent(docker, image, timeouts) {
  try {
    await withTimeout(docker.getImage(image).inspect(), timeouts.engineMs, "image inspect");
    return true;
  } catch {
    return false;
  }
}

function pullImage(docker, image) {
  return new Promise((resolve, reject) => {
    docker.pull(image, (err, stream) => {
      if (err) return reject(err);
      if (!stream) return reject(new Error(`Image '${image}' could not be pulled`));
      docker.modem.followProgress(stream, (e) => (e ? reject(e) : resolve()));
    });
  });
}

/**
 * Make sure busybox is available. Resolves "present", "pulled", or "missing"
 * (cannot pull, pull timed out, or pulling not allowed).
 */
async function ensureProbeImage(docker, { image = PROBE_IMAGE, allowPull = true, timeouts = DEFAULT_TIMEOUTS } = {}) {
  if (await imagePresent(docker, image, timeouts)) {
    return "present";
  }
  if (!allowPull) {
    return "missing";
  }
  try {
    await withTimeout(pullImage(docker, image), timeouts.pullMs, `pulling ${image}`);
    return "pulled";
  } catch (error) {
    console.warn(`Container user probe: cannot pull ${image}:`, error?.message || error);
    return "missing";
  }
}

async function forceRemove(docker, container, name) {
  const target = container || (name ? docker.getContainer(name) : null);
  if (!target) {
    return;
  }
  try {
    await target.remove({ v: true, force: true });
  } catch {
    // already gone
  }
}

let probeCounter = 0;

/** Run one attempt: write <dir>/<attempt>.txt as the attempt's user. */
async function runProbeContainer({ docker, image, attempt, probeDir, hostUid, prepareBinds, platform, timeouts }) {
  const fileName = `${attempt.id}.txt`;
  const hostFile = path.join(probeDir, fileName);
  const binds = prepareBinds([`${probeDir}:${PROBE_MOUNT}`]);
  probeCounter += 1;
  // Named, so a container whose create call resolves late can still be removed.
  const name = `pipecraft-user-probe-${process.pid}-${Date.now()}-${probeCounter}`;
  const createConfig = {
    Image: image,
    name,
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
  let aborted = false;
  // Abort-aware: if the timeout fires while createContainer is still in
  // flight, the container does not exist yet and cannot be removed. When the
  // late create resolves, do not start it and remove it right away, so it can
  // never run against a probe folder that has been deleted.
  const work = (async () => {
    const created = await docker.createContainer(createConfig);
    container = created;
    if (aborted) {
      await forceRemove(docker, created, name);
      return;
    }
    await created.start();
    const data = await created.wait();
    exitCode = data?.StatusCode;
  })();
  try {
    await withTimeout(work, timeouts.attemptMs, "probe container");
  } catch (error) {
    aborted = true;
    await forceRemove(docker, container, name);
    // Whichever way the remaining work ends, remove the container once more
    // after it settles (a late create, or a start that was in flight).
    work.then(
      () => forceRemove(docker, container, name),
      () => forceRemove(docker, container, name)
    );
    if (!container) {
      const entry = { settled: false, promise: null };
      entry.promise = work.then(
        () => {
          entry.settled = true;
        },
        () => {
          entry.settled = true;
        }
      );
      pendingLateCreates.add(entry);
    }
    return {
      outcome: OUTCOME.ERROR,
      timedOut: error instanceof TimeoutError,
      detail: error?.message || String(error),
    };
  }
  await forceRemove(docker, container, name);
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

// Timed-out probe containers whose create call is still in flight. Such a
// create may (re)create the bind source folder when it finally resolves.
// Plain objects with a `settled` flag; entries are dropped once settled.
const pendingLateCreates = new Set();

function removeProbeDir(probeDir) {
  try {
    fs.rmSync(probeDir, { recursive: true, force: true });
  } catch (error) {
    console.warn("Could not remove probe folder", probeDir, error?.message || error);
  }
}

function pendingLateCreatePromises() {
  for (const entry of [...pendingLateCreates]) {
    if (entry.settled) {
      pendingLateCreates.delete(entry);
    }
  }
  return [...pendingLateCreates].map((entry) => entry.promise);
}

async function waitForPendingLateCreates(ms) {
  const pending = pendingLateCreatePromises();
  if (pending.length === 0) {
    return true;
  }
  let timer = null;
  const timeout = new Promise((resolve) => {
    timer = setTimeout(() => resolve(false), ms);
  });
  try {
    return await Promise.race([Promise.all(pending).then(() => true), timeout]);
  } finally {
    clearTimeout(timer);
  }
}

async function probeInDir({ bases, prefix, timeouts = DEFAULT_TIMEOUTS, ...attemptArgs }) {
  // Wait (bounded) for earlier timed-out probe creates to settle so this
  // probe's folder is not confused with theirs.
  if (!(await waitForPendingLateCreates(timeouts.attemptMs))) {
    return {
      user: null,
      usernsHost: false,
      mode: "unusable",
      blocked: true,
      source: "probe",
      history: [{ attempt: "previous-probe", outcome: OUTCOME.ERROR, timedOut: true, detail: "an earlier probe container is still pending" }],
      error:
        "The container engine has not finished an earlier test container yet, so " +
        "PipeCraft could not check which user workflows should run as. Starting a run tries again.",
    };
  }
  const probeDir = makeProbeDir(bases, prefix);
  try {
    const mode = await decideContainerUser({
      hostUid: attemptArgs.hostUid,
      hostGid: attemptArgs.hostGid,
      runAttempt: (attempt) => runProbeContainer({ ...attemptArgs, timeouts, attempt, probeDir }),
    });
    return { ...mode, probeDir };
  } finally {
    removeProbeDir(probeDir);
    // A timed-out create may still be in flight (and may re-create the bind
    // source folder). Remove the folder again once that work has settled.
    const pending = pendingLateCreatePromises();
    if (pending.length > 0) {
      Promise.all(pending).then(() => removeProbeDir(probeDir));
    }
  }
}

/**
 * Measure the container user for one engine. `image` defaults to busybox.
 * Returns a mode object; `deferred: true` means busybox was unavailable (or
 * pulling was not allowed) and the caller should probe again with a workflow
 * image.
 */
async function probeContainerUser({
  docker,
  runtime,
  image = null,
  allowPull = true,
  platform = process.platform,
  ids = currentIds(),
  prepareBinds = (binds) => require("./containerRuntime").prepareBindMounts(binds),
  probeBases = defaultProbeBases(),
  timeouts = DEFAULT_TIMEOUTS,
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
    const status = await ensureProbeImage(docker, { allowPull, timeouts });
    if (status === "missing") {
      return deferredMode(allowPull ? "busybox-unavailable" : "busybox-not-pulled");
    }
    probeImage = PROBE_IMAGE;
  } else {
    // Workflow images are amd64-only and pulled for linux/amd64.
    imagePlatform = "linux/amd64";
  }

  const attemptArgs = {
    docker,
    image: probeImage,
    hostUid: ids.uid,
    hostGid: ids.gid,
    prepareBinds,
    platform: imagePlatform,
    timeouts,
  };
  const mode = await probeInDir({ bases: probeBases, prefix: PROBE_DIR_PREFIX, ...attemptArgs });
  return { ...mode, image: probeImage };
}

// ---- per-engine cache --------------------------------------------------------

const cache = new Map(); // key -> mode (never blocked; deferred allowed)
const inflight = new Map(); // key -> Promise<mode>

function clearContainerUserCache() {
  cache.clear();
  inflight.clear();
}

async function engineIdentity(docker, timeouts = DEFAULT_TIMEOUTS) {
  const [version, info] = await Promise.all([
    withTimeout(docker.version(), timeouts.engineMs, "engine version").catch(() => null),
    typeof docker.info === "function"
      ? withTimeout(docker.info(), timeouts.engineMs, "engine info").catch(() => null)
      : null,
  ]);
  const security = Array.isArray(info?.SecurityOptions) ? [...info.SecurityOptions].sort().join(",") : "";
  return {
    version: version?.Version || version?.ApiVersion || "",
    // Not info.ID: Podman's compat API returns a new random ID on every call.
    identity: security,
  };
}

/**
 * Cached probe for the active engine. Concurrent callers share one probe.
 * With `fallbackImage`, a busybox-less (offline) engine is probed with that
 * image instead; without it such engines return a `deferred` mode.
 * With `allowPull: false` (background probe at engine activation) busybox is
 * not pulled; the probe then happens at the first run.
 * Blocked results are returned but not cached, so the next call re-probes.
 */
async function ensureContainerUser({
  docker,
  runtime,
  fallbackImage = null,
  allowPull = true,
  probe = probeContainerUser,
  timeouts = DEFAULT_TIMEOUTS,
  ...rest
} = {}) {
  const { version, identity } = await engineIdentity(docker, timeouts);
  const key = engineKey(runtime, version, identity);
  const cached = cache.get(key);
  const usable = (mode) => mode && !mode.blocked && !(mode.deferred && (fallbackImage || allowPull));
  if (usable(cached)) {
    return cached;
  }
  if (inflight.has(key)) {
    const shared = await inflight.get(key);
    if (usable(shared) || (!fallbackImage && !allowPull)) {
      return shared;
    }
  }
  const run = (async () => {
    let mode = await probe({ docker, runtime, allowPull, timeouts, ...rest });
    if (mode.deferred && fallbackImage) {
      mode = await probe({ docker, runtime, image: fallbackImage, timeouts, ...rest });
    }
    mode = { ...mode, key };
    if (!mode.blocked && !(mode.deferred && mode.source === "busybox-not-pulled")) {
      cache.set(key, mode);
    } else {
      cache.delete(key);
    }
    if (process.env.NODE_ENV !== "test") {
      console.log(
        `Container user for ${key}: ${mode.blocked ? "blocked" : mode.deferred ? "deferred" : mode.user}` +
          ` (${mode.mode}${mode.source ? `, ${mode.source}` : ""})`,
        mode.history || []
      );
    }
    return mode;
  })();
  inflight.set(key, run);
  try {
    return await run;
  } finally {
    if (inflight.get(key) === run) {
      inflight.delete(key);
    }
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
      }
      return promise;
    },
  };
}

module.exports = {
  DEFAULT_TIMEOUTS,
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
  withTimeout,
};
