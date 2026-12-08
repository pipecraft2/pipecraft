/* Unit tests for the container-user probe and launcher. Run with `yarn test:unit`. */
const test = require("node:test");
const assert = require("node:assert/strict");
const fs = require("fs");
const os = require("os");
const path = require("path");
const { PassThrough } = require("stream");

const {
  applyUserMode,
  clearContainerUserCache,
  createUserLock,
  ensureContainerUser,
  probeContainerUser,
  skipProbeReason,
} = require("../../src/utils/containerUser");
const { buildCreateConfig, classifyRunEnd, launchContainer, resetInitSupportForTests, stopAndRemoveContainer } = require("../../src/utils/containerLaunch");

const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
const HOST_UID = process.getuid ? process.getuid() : 1000;
const linux = { skip: process.platform === "win32" };
const runtime = { engine: "docker", options: { socketPath: "/var/run/docker.sock" } };

const baseDir = fs.mkdtempSync(path.join(os.tmpdir(), "pc-unit-"));
process.on("exit", () => fs.rmSync(baseDir, { recursive: true, force: true }));
const leftovers = () => fs.readdirSync(baseDir);

// Fake engine. `script` maps "user" or "user+userns" -> "write" (the file appears,
// owned by us since tests are not root) or "none" (nothing written).
function fakeEngine({ script = {}, hasImage = true, pullFails = false, createDelay = 0, hang = false } = {}) {
  const e = { created: [], removed: [], tried: [], containers: new Map() };
  e.docker = {
    modem: { followProgress: (s, done) => done() },
    getImage: () => ({ inspect: async () => { if (!hasImage) throw new Error("no such image"); } }),
    pull: (img, cb) => (pullFails ? cb(new Error("offline")) : cb(null, {})),
    createContainer: async (config) => {
      if (createDelay) await sleep(createDelay);
      const id = `id${e.created.length}`;
      e.created.push(config);
      const dir = config.HostConfig.Binds[0].split(":")[0];
      const key = config.User + (config.HostConfig.UsernsMode ? "+userns" : "");
      const c = {
        start: async () => e.tried.push(key),
        wait: async () => {
          if (hang) await sleep(500);
          if (script[key] === "write") fs.writeFileSync(path.join(dir, config.Cmd[0].match(/([\w-]+\.txt)/)[1]), "x");
          return { StatusCode: script[key] === "none" ? 1 : 0 };
        },
        remove: async () => { e.removed.push(id); e.containers.delete(id); },
      };
      e.containers.set(id, c);
      return c;
    },
    listContainers: async () => [...e.containers.keys()].map((Id) => ({ Id })),
    getContainer: (id) => e.containers.get(id) || { remove: async () => e.removed.push(id) },
  };
  return e;
}
const probe = (engine, extra = {}) =>
  probeContainerUser({ docker: engine.docker, runtime, baseDir, prepareBinds: (b) => b, timeoutMs: 2000, ids: { uid: HOST_UID, gid: HOST_UID }, ...extra });

test("decision: host user owns the file -> uid:gid after one attempt", linux, async () => {
  const e = fakeEngine({ script: { [`${HOST_UID}:${HOST_UID}`]: "write" } });
  const mode = await probe(e);
  assert.deepEqual([mode.user, mode.usernsHost, mode.blocked], [`${HOST_UID}:${HOST_UID}`, false, undefined]);
  assert.equal(e.tried.length, 1);
});

test("decision: rootless (uid:gid not written, root writes our file) -> 0:0", linux, async () => {
  const mode = await probe(fakeEngine({ script: { "0:0": "write" } }));
  assert.equal(mode.user, "0:0");
});

test("decision: the file owner must equal the host uid, else blocked", linux, async () => {
  // Files end up owned by us, but the probe expects uid+1: no attempt matches.
  const e = fakeEngine({ script: { [`${HOST_UID + 1}:${HOST_UID + 1}`]: "write", "0:0": "none" } });
  const mode = await probe(e, { ids: { uid: HOST_UID + 1, gid: HOST_UID + 1 } });
  assert.equal(mode.blocked, true);
});

test("decision: userns-remap -> uid:gid with UsernsMode host", linux, async () => {
  const e = fakeEngine({ script: { [`${HOST_UID}:${HOST_UID}+userns`]: "write" } });
  const mode = await probe(e);
  assert.deepEqual([mode.user, mode.usernsHost], [`${HOST_UID}:${HOST_UID}`, true]);
  assert.equal(e.created[2].HostConfig.UsernsMode, "host");
});

test("nothing works -> blocked with a clear error listing the attempts; probe dir and containers removed", linux, async () => {
  const e = fakeEngine();
  const mode = await probe(e);
  assert.equal(mode.blocked, true);
  assert.match(mode.error, /workflows are blocked.*Tried/s);
  assert.equal(e.tried.length, 3);
  assert.equal(e.removed.length, 3);
  assert.deepEqual(leftovers(), []);
});

test("blocked and offline results are not cached; clean results are", linux, async () => {
  clearContainerUserCache();
  let calls = 0;
  const results = [{ blocked: true, error: "x" }, { user: "0:0", warning: "offline" }, { user: "0:0", mode: "root" }];
  const fake = async () => results[calls++];
  await ensureContainerUser({ docker: {}, runtime, probe: fake });
  await ensureContainerUser({ docker: {}, runtime, probe: fake });
  const clean = await ensureContainerUser({ docker: {}, runtime, probe: fake });
  const again = await ensureContainerUser({ docker: {}, runtime, probe: fake });
  assert.equal(calls, 3);
  assert.equal(again, clean);
  await ensureContainerUser({ docker: {}, runtime: { engine: "podman", options: { socketPath: "/run/p.sock" } }, probe: fake }).catch(() => {});
  assert.equal(calls, 4, "another engine is probed separately");
});

test("timeout: one overall limit, no more attempts, containers force-removed, dir deleted", linux, async () => {
  const e = fakeEngine({ hang: true });
  const mode = await probe(e, { timeoutMs: 100 });
  assert.equal(mode.blocked, true);
  assert.match(mode.error, /timed out/);
  assert.equal(e.created.length, 1, "stopped after the first timeout");
  assert.equal(e.removed.length, 1);
  assert.deepEqual(leftovers(), []);
});

test("a create call that resolves after the timeout is never started and is removed", linux, async () => {
  const e = fakeEngine({ createDelay: 300 });
  const mode = await probe(e, { timeoutMs: 100 });
  assert.equal(mode.blocked, true);
  await sleep(500);
  assert.equal(e.tried.length, 0);
  assert.equal(e.containers.size, 0);
  assert.deepEqual(leftovers(), []);
});

test("offline (busybox missing, pull fails) -> 0:0 with a warning, no probe run", linux, async () => {
  const e = fakeEngine({ hasImage: false, pullFails: true });
  const mode = await probe(e);
  assert.equal(mode.user, "0:0");
  assert.match(mode.warning, /busybox/);
  assert.equal(e.created.length, 0);
  assert.deepEqual(leftovers(), []);
});

test("Windows/macOS hosts and remote engines are not probed: 0:0", async () => {
  assert.equal(skipProbeReason({ platform: "win32", runtime }), "non-linux-host");
  assert.equal(skipProbeReason({ platform: "darwin", runtime }), "non-linux-host");
  assert.equal(skipProbeReason({ platform: "linux", runtime: { options: { host: "h", port: 2375 } } }), "remote-engine");
  assert.equal(skipProbeReason({ platform: "linux", runtime }), "");
  const e = fakeEngine();
  assert.equal((await probe(e, { platform: "win32" })).user, "0:0");
  assert.equal(e.created.length, 0);
});

test("applyUserMode always sets User; HOME only for non-root; userns only when needed", () => {
  const cfg = { Env: ["A=1"], HostConfig: { Binds: [] } };
  const user = applyUserMode(cfg, { user: "1000:1000", usernsHost: false });
  assert.equal(user.User, "1000:1000");
  assert.deepEqual(user.Env, ["A=1", "HOME=/tmp", "XDG_CACHE_HOME=/tmp/.cache"]);
  assert.equal(user.HostConfig.UsernsMode, undefined);
  assert.deepEqual(applyUserMode(cfg, { user: "0:0" }).Env, ["A=1"]);
  assert.equal(applyUserMode(cfg, { user: "1000:1000", usernsHost: true }).HostConfig.UsernsMode, "host");
  assert.deepEqual(applyUserMode({ Env: ["HOME=/x"] }, { user: "1:1" }).Env, ["HOME=/x", "XDG_CACHE_HOME=/tmp/.cache"]);
  assert.throws(() => applyUserMode(cfg, { blocked: true, error: "no" }), /no/);
  assert.throws(() => buildCreateConfig({ imageName: "i" }, null));
});

test("createUserLock resolves once per run and throws for a blocked mode", async () => {
  let n = 0;
  const lock = createUserLock(async () => ({ user: "0:0", n: (n += 1) }));
  assert.equal((await lock.get()).n, 1);
  assert.equal((await lock.get()).n, 1);
  await assert.rejects(createUserLock(async () => ({ blocked: true, error: "blocked!" })).get(), /blocked!/);
});

// ---- launcher ----

function launchDocker({ createDelay = 0, initFails = false } = {}) {
  const events = [];
  const configs = [];
  return {
    events,
    configs,
    createContainer: async (config) => {
      configs.push(config);
      if (createDelay) await sleep(createDelay);
      const attach = new PassThrough();
      return {
        modem: { demuxStream: () => {} },
        attach: async () => attach,
        start: async () => {
          if (initFails && config.HostConfig.Init) throw new Error('(HTTP code 500) exec: "docker-init": executable file not found');
          events.push("started");
        },
        wait: async () => (attach.end(), { StatusCode: 0 }),
        stop: async () => events.push("stopped"),
        remove: async () => events.push("removed"),
      };
    },
  };
}
const drain = (o, e) => (o.end(), e.end(), Promise.resolve({ stdout: "ok", stderr: "" }));
const spec = { imageName: "img", containerName: "c", binds: [] };
const userMode = { user: "0:0" };

test("launchContainer sets User and Init, and retries without Init if the engine has no init binary", async () => {
  resetInitSupportForTests();
  const docker = launchDocker({ initFails: true });
  const result = await launchContainer(docker, spec, { userMode, handleStreams: drain });
  assert.equal(result.stdout, "ok");
  assert.deepEqual(docker.configs.map((c) => [c.User, Boolean(c.HostConfig.Init)]), [["0:0", true], ["0:0", false]]);
  await launchContainer(docker, spec, { userMode, handleStreams: drain });
  assert.equal(docker.configs.length, 3, "Init is not retried once known unsupported");
});

test("Stop during create or start: the container is never run / is stopped right away", async () => {
  resetInitSupportForTests();
  let stop = false;
  const early = launchDocker({ createDelay: 50 });
  setTimeout(() => (stop = true), 20);
  await assert.rejects(launchContainer(early, spec, { userMode, handleStreams: drain, shouldAbort: () => stop }), (e) => e.stopped);
  assert.ok(!early.events.includes("started") && early.events.includes("removed"));

  stop = false;
  const late = launchDocker();
  const create = late.createContainer;
  late.createContainer = async (c) => {
    const k = await create(c);
    k.start = async () => (late.events.push("started"), (stop = true));
    return k;
  };
  await assert.rejects(launchContainer(late, spec, { userMode, handleStreams: drain, shouldAbort: () => stop }), (e) => e.stopped);
  assert.ok(late.events.includes("stopped") && late.events.includes("removed"));
});

test("stopAndRemoveContainer: graceful stop, then remove; force only when needed", async () => {
  const calls = [];
  const make = (stopErr, removeErrs = []) => ({
    stop: async (o) => { calls.push(["stop", o.t]); if (stopErr) throw stopErr; },
    remove: async (o) => { calls.push(["remove", Boolean(o.force)]); const err = removeErrs.shift(); if (err) throw err; },
  });
  await stopAndRemoveContainer(make(), 7);
  assert.deepEqual(calls.splice(0), [["stop", 7], ["remove", false]]);
  await stopAndRemoveContainer(make(Object.assign(new Error("x"), { statusCode: 304 })));
  assert.deepEqual(calls.splice(0), [["stop", 10], ["remove", false]]);
  await stopAndRemoveContainer(make(null, [Object.assign(new Error("container is running"), { statusCode: 409 })]));
  assert.deepEqual(calls.splice(0), [["stop", 10], ["remove", false], ["remove", true]]);
  await stopAndRemoveContainer(make(null, [Object.assign(new Error("gone"), { statusCode: 404 })]));
  assert.deepEqual(calls.splice(0), [["stop", 10], ["remove", false]]);
});

test("classifyRunEnd: a requested stop is 'stopped' whatever the exit code", () => {
  for (const statusCode of [0, 1, 130, 137, 143]) assert.equal(classifyRunEnd({ stopRequested: true, statusCode }), "stopped");
  assert.equal(classifyRunEnd({ statusCode: 0 }), "success");
  assert.equal(classifyRunEnd({ statusCode: 137 }), "error");
  assert.equal(classifyRunEnd({ statusCode: 0, error: new Error("x") }), "error");
});
