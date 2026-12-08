/**
 * Pick the user workflow containers run as, by measuring it.
 *
 * Whether files written into a bind mount end up owned by the host user depends
 * on the engine (rootful, rootless, userns-remap, Desktop VM). So a busybox
 * container writes a file into a host folder and we check who owns it:
 *   1. as uid:gid                   -> owned by us: use it (rootful Docker/Podman)
 *   2. as 0:0                       -> owned by us: use it (rootless, Desktop)
 *   3. as uid:gid + UsernsMode host -> owned by us: use it (Docker userns-remap)
 *   4. otherwise runs are blocked (not cached, so the next run probes again).
 * Windows/macOS hosts and remote engines are not measured: 0:0. If busybox
 * cannot be pulled (offline), 0:0 is used with a warning and is not cached.
 *
 * One timeout covers the whole probe. Probe containers carry a label and are
 * swept by it at the end, so even a create call that resolves late is removed.
 * Plain CommonJS without Electron/Vue imports, so it runs under node:test.
 */
const fs = require("fs");
const os = require("os");
const path = require("path");

const PROBE_IMAGE = "docker.io/library/busybox:1.36";
const PROBE_MOUNT = "/pipecraft-probe";
const ROOT_USER = "0:0";
const PROBE_TIMEOUT_MS = 60000;

const cache = new Map(); // engine type + socket -> mode (only clean results)
const inflight = new Map(); // same key -> running probe, shared by concurrent callers
let probeCounter = 0;

function clearContainerUserCache() {
  cache.clear();
  inflight.clear();
}

const unmeasured = (reason, extra = {}) => ({ user: ROOT_USER, usernsHost: false, mode: reason, ...extra });

/** Win/mac hosts (engine in a VM) and remote engines cannot be measured. */
function skipProbeReason({ platform = process.platform, runtime } = {}) {
  if (platform === "win32" || platform === "darwin") return "non-linux-host";
  const o = runtime?.options || {};
  return o.host && !o.socketPath ? "remote-engine" : "";
}

function probeAttempts(uid, gid) {
  const hostUser = `${uid}:${gid}`;
  return [
    { id: "host-user", user: hostUser, usernsHost: false },
    { id: "root", user: ROOT_USER, usernsHost: false },
    { id: "host-user-userns-host", user: hostUser, usernsHost: true },
  ];
}

function engineKey(runtime) {
  const o = runtime?.options || {};
  return `${runtime?.engine || "unknown"}|${o.socketPath || [o.protocol, o.host, o.port].filter(Boolean).join(":")}`;
}

/** dockerode create options for a container running as `mode`. */
function applyUserMode(createConfig, mode) {
  if (!mode || mode.blocked || !mode.user) {
    throw new Error(mode?.error || "Container user has not been determined.");
  }
  const config = { ...createConfig, User: mode.user, Env: [...(createConfig.Env || [])] };
  if (mode.user !== ROOT_USER) {
    // Images have no passwd entry for the host UID, so HOME would be "/".
    for (const [name, value] of [["HOME", "/tmp"], ["XDG_CACHE_HOME", "/tmp/.cache"]]) {
      if (!config.Env.some((e) => String(e).startsWith(`${name}=`))) config.Env.push(`${name}=${value}`);
    }
  }
  if (mode.usernsHost) {
    config.HostConfig = { ...config.HostConfig, UsernsMode: "host" };
  }
  return config;
}

async function ensureProbeImage(docker) {
  try {
    await docker.getImage(PROBE_IMAGE).inspect();
    return true;
  } catch {
    try {
      await new Promise((resolve, reject) =>
        docker.pull(PROBE_IMAGE, (err, stream) =>
          err || !stream ? reject(err || new Error("no pull stream")) : docker.modem.followProgress(stream, (e) => (e ? reject(e) : resolve()))
        )
      );
      return true;
    } catch (error) {
      console.warn(`Container user probe: cannot pull ${PROBE_IMAGE}:`, error?.message || error);
      return false;
    }
  }
}

/** Run one attempt; resolves to a short description and whether the host user owns the file. */
async function runAttempt({ docker, attempt, dir, uid, prepareBinds, label, state }) {
  const file = `${attempt.id}.txt`;
  const name = `pipecraft-user-probe-${label}-${(probeCounter += 1)}`;
  let container = null;
  try {
    container = await docker.createContainer({
      Image: PROBE_IMAGE,
      name,
      Labels: { "pipecraft.probe": label },
      Entrypoint: ["sh", "-c"],
      Cmd: [`echo pipecraft > ${PROBE_MOUNT}/${file}`],
      User: attempt.user,
      HostConfig: { Binds: prepareBinds([`${dir}:${PROBE_MOUNT}`]), ...(attempt.usernsHost ? { UsernsMode: "host" } : {}) },
    });
    if (state.aborted) return { owned: false, detail: "aborted" }; // late create: never started, swept by label
    await container.start();
    const { StatusCode } = await container.wait();
    try {
      const owner = fs.statSync(path.join(dir, file)).uid;
      return { owned: owner === uid, detail: `file uid ${owner}` };
    } catch {
      return { owned: false, detail: `no file written, exit ${StatusCode}` };
    }
  } catch (error) {
    return { owned: false, detail: `error: ${error?.message || error}` };
  } finally {
    if (container) await container.remove({ v: true, force: true }).catch(() => {});
    // An engine may re-create the bind source when a late create finally lands.
    if (state.aborted) fs.rmSync(dir, { recursive: true, force: true });
  }
}

/** Force-remove every container this probe labelled, however far it got. */
async function sweepProbeContainers(docker, label) {
  try {
    const list = await docker.listContainers({ all: true, filters: { label: [`pipecraft.probe=${label}`] } });
    await Promise.all(list.map((c) => docker.getContainer(c.Id).remove({ v: true, force: true }).catch(() => {})));
  } catch {
    // engine gone: nothing more to do
  }
}

/**
 * Measure the container user for one engine. Never throws.
 * Returns `{ user, usernsHost, mode, history? , warning? }` or `{ blocked: true, error }`.
 */
async function probeContainerUser({
  docker,
  runtime,
  platform = process.platform,
  ids = { uid: process.getuid?.(), gid: process.getgid?.() },
  prepareBinds = (binds) => require("./containerRuntime").prepareBindMounts(binds),
  baseDir = path.join(process.env.XDG_CACHE_HOME || path.join(os.homedir(), ".cache"), "pipecraft"),
  timeoutMs = PROBE_TIMEOUT_MS,
} = {}) {
  const skip = skipProbeReason({ platform, runtime });
  if (skip || ids.uid == null) return unmeasured(skip || "no-host-uid");

  const label = `${process.pid}-${Date.now()}-${(probeCounter += 1)}`;
  const state = { aborted: false, phase: "pull", history: [] };
  const offline = (why) => unmeasured("offline", { warning: `Could not get ${PROBE_IMAGE} (${why}); containers run as root (0:0) for now.` });
  const blocked = (why) => ({
    blocked: true,
    mode: "unusable",
    history: state.history,
    error:
      `PipeCraft could not find a container user that writes files you own in your folders (${why}), ` +
      `so workflows are blocked. Tried ${state.history.map((h) => `${h.user}${h.usernsHost ? " +userns=host" : ""}: ${h.detail}`).join("; ") || "nothing"}. ` +
      "Starting a run tries again.",
  });

  let dir = null;
  let timer = null;
  try {
    fs.mkdirSync(baseDir, { recursive: true });
    dir = fs.mkdtempSync(path.join(baseDir, "probe-")); // mode 0700: foreign UIDs cannot write by accident
    const work = (async () => {
      if (!(await ensureProbeImage(docker))) return offline("pull failed");
      state.phase = "run";
      for (const attempt of probeAttempts(ids.uid, ids.gid)) {
        const { owned, detail } = await runAttempt({ docker, attempt, dir, uid: ids.uid, prepareBinds, label, state });
        state.history.push({ ...attempt, detail });
        if (owned) return { user: attempt.user, usernsHost: attempt.usernsHost, mode: attempt.id, history: state.history };
      }
      return blocked("every attempt failed");
    })();
    const timeout = new Promise((resolve) => {
      timer = setTimeout(() => resolve("timeout"), timeoutMs);
    });
    const result = await Promise.race([work, timeout]);
    if (result !== "timeout") return result;
    state.aborted = true;
    return state.phase === "pull" ? offline("pull timed out") : blocked(`timed out after ${Math.round(timeoutMs / 1000)} s`);
  } catch (error) {
    return blocked(error?.message || String(error));
  } finally {
    clearTimeout(timer);
    state.aborted = true;
    await sweepProbeContainers(docker, label);
    if (dir) fs.rmSync(dir, { recursive: true, force: true });
  }
}

/** Cached probe for the active engine. Blocked and offline results are not cached. */
async function ensureContainerUser({ docker, runtime, probe = probeContainerUser, ...rest }) {
  const key = engineKey(runtime);
  if (cache.has(key)) return cache.get(key);
  if (!inflight.has(key)) {
    inflight.set(key, probe({ docker, runtime, ...rest }).finally(() => inflight.delete(key)));
  }
  const mode = await inflight.get(key);
  console.log(`Container user for ${key}: ${mode.blocked ? "BLOCKED" : mode.user} (${mode.mode})`);
  if (!mode.blocked && !mode.warning) cache.set(key, mode);
  return mode;
}

/** Per-run lock: the first container resolves the mode, later ones reuse it. */
function createUserLock(resolve) {
  let pending = null;
  return {
    get() {
      if (!pending) {
        pending = Promise.resolve(resolve()).then((mode) => {
          if (mode.blocked) throw new Error(mode.error);
          return mode;
        });
      }
      return pending;
    },
  };
}

module.exports = {
  PROBE_IMAGE,
  ROOT_USER,
  applyUserMode,
  clearContainerUserCache,
  createUserLock,
  ensureContainerUser,
  probeAttempts,
  probeContainerUser,
  skipProbeReason,
};
