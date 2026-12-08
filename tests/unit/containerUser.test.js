/* Unit tests for the container-user probe. Run with `yarn test:unit`. */
const test = require("node:test");
const assert = require("node:assert/strict");
const fs = require("fs");
const os = require("os");
const path = require("path");

const {
  OUTCOME,
  PROBE_IMAGE,
  applyUserMode,
  classifyOutcome,
  clearContainerUserCache,
  createUserLock,
  decideContainerUser,
  engineKey,
  ensureContainerUser,
  probeContainerUser,
  skipProbeReason,
} = require("../../src/utils/containerUser");
const {
  buildCreateConfig,
  classifyRunEnd,
  launchContainer,
  resetInitSupportForTests,
  stopAndRemoveContainer,
} = require("../../src/utils/containerLaunch");

// Probe folders go to a scratch area, never the real home directory.
const scratchRoots = [];
process.on("exit", () => scratchRoots.forEach((r) => fs.rmSync(r, { recursive: true, force: true })));
function scratchBases() {
  const root = fs.mkdtempSync(path.join(os.tmpdir(), "pc-unit-"));
  scratchRoots.push(root);
  const cache = path.join(root, ".cache", "pipecraft");
  return { root, probeBases: [cache], cache };
}
const FAST = { pullMs: 50, attemptMs: 50, engineMs: 50 };

const UID = 1000;
const GID = 1000;

// Scripted engine: map attempt id -> outcome, record what was tried.
function scripted(outcomes) {
  const tried = [];
  return {
    tried,
    runAttempt: async (attempt) => {
      tried.push(attempt);
      const result = outcomes[attempt.id];
      if (result instanceof Error) {
        throw result;
      }
      return result || OUTCOME.DENIED;
    },
  };
}

test("classifyOutcome", () => {
  assert.equal(classifyOutcome({ fileUid: 1000, hostUid: 1000 }), OUTCOME.OWNED);
  assert.equal(classifyOutcome({ fileUid: 0, hostUid: 1000 }), OUTCOME.FOREIGN);
  assert.equal(classifyOutcome({ fileUid: 100999, hostUid: 1000 }), OUTCOME.FOREIGN);
  assert.equal(classifyOutcome({ fileUid: null, hostUid: 1000 }), OUTCOME.DENIED);
});

test("rootful Docker/Podman on Linux: host user owns the file -> uid:gid, one attempt", async () => {
  const engine = scripted({ "host-user": OUTCOME.OWNED });
  const mode = await decideContainerUser({ hostUid: UID, hostGid: GID, runAttempt: engine.runAttempt });
  assert.equal(mode.user, "1000:1000");
  assert.equal(mode.usernsHost, false);
  assert.equal(mode.blocked, false);
  assert.equal(engine.tried.length, 1);
});

test("rootless engine: uid:gid write denied -> 0:0", async () => {
  const engine = scripted({ "host-user": OUTCOME.DENIED, root: OUTCOME.OWNED });
  const mode = await decideContainerUser({ hostUid: UID, hostGid: GID, runAttempt: engine.runAttempt });
  assert.equal(mode.user, "0:0");
  assert.equal(mode.mode, "root");
  assert.deepEqual(engine.tried.map((a) => a.id), ["host-user", "root"]);
});

test("rootless engine / Docker Desktop: uid:gid lands on a subuid -> 0:0", async () => {
  const engine = scripted({ "host-user": OUTCOME.FOREIGN, root: OUTCOME.OWNED });
  const mode = await decideContainerUser({ hostUid: UID, hostGid: GID, runAttempt: engine.runAttempt });
  assert.equal(mode.user, "0:0");
  assert.equal(mode.usernsHost, false);
});

test("userns-remap: both remapped -> uid:gid with UsernsMode host", async () => {
  const engine = scripted({
    "host-user": OUTCOME.FOREIGN,
    root: OUTCOME.FOREIGN,
    "host-user-userns-host": OUTCOME.OWNED,
  });
  const mode = await decideContainerUser({ hostUid: UID, hostGid: GID, runAttempt: engine.runAttempt });
  assert.equal(mode.user, "1000:1000");
  assert.equal(mode.usernsHost, true);
  assert.equal(engine.tried[2].usernsHost, true);
});

test("nothing works -> blocked with a clear error listing the attempts", async () => {
  const engine = scripted({
    "host-user": OUTCOME.FOREIGN,
    root: OUTCOME.FOREIGN,
    "host-user-userns-host": new Error("privileged userns opt-out not allowed"),
  });
  const mode = await decideContainerUser({ hostUid: UID, hostGid: GID, runAttempt: engine.runAttempt });
  assert.equal(mode.blocked, true);
  assert.equal(mode.user, null);
  assert.match(mode.error, /blocked/);
  assert.match(mode.error, /userns opt-out not allowed/);
  assert.equal(mode.history.length, 3);
  assert.throws(() => applyUserMode({}, mode), /blocked/);
});

test("Windows/macOS hosts and remote engines skip the probe and use 0:0", async () => {
  assert.equal(skipProbeReason({ platform: "win32" }), "non-linux-host");
  assert.equal(skipProbeReason({ platform: "darwin" }), "non-linux-host");
  assert.equal(
    skipProbeReason({ platform: "linux", runtime: { options: { host: "10.0.0.2", port: 2375 } } }),
    "remote-engine"
  );
  assert.equal(skipProbeReason({ platform: "linux", runtime: { options: { socketPath: "/run/docker.sock" } } }), "");

  const docker = { createContainer: () => assert.fail("must not create containers") };
  for (const platform of ["win32", "darwin"]) {
    const mode = await probeContainerUser({ docker, runtime: {}, platform, ids: { uid: null, gid: null } });
    assert.equal(mode.user, "0:0");
    assert.equal(mode.blocked, false);
  }
});

// Fake dockerode: the "container" writes the probe file on the host when
// `writes(createConfig)` says so. Files are created by this process, so they
// are owned by the current UID, which the test passes as the host UID.
function fakeDocker({ writes, hasImage = true, canPull = true, version = "5.4.2", hangWait = false, hangPull = false, failCreate = null }) {
  const created = [];
  const pulls = [];
  const removed = [];
  return {
    created,
    pulls,
    removed,
    getContainer: (name) => ({ remove: async () => removed.push(name) }),
    version: async () => ({ Version: version }),
    getImage: () => ({
      inspect: async () => {
        if (!hasImage) throw new Error("no such image");
        return {};
      },
    }),
    pull: (image, cb) => {
      pulls.push(image);
      if (hangPull) return undefined;
      if (!canPull) return cb(new Error("network unreachable"));
      cb(null, {});
    },
    modem: { followProgress: (stream, done) => done(null) },
    createContainer: async (config) => {
      created.push(config);
      if (failCreate && failCreate(config)) {
        throw new Error("bind source path does not exist");
      }
      const [hostDir, containerDir] = config.HostConfig.Binds[0].split(":");
      const target = config.Cmd[0].split(" > ")[1];
      return {
        start: async () => {},
        wait: async () => {
          if (hangWait) return new Promise(() => {});
          if (writes(config)) {
            fs.writeFileSync(path.join(hostDir, path.relative(containerDir, target)), "x");
            return { StatusCode: 0 };
          }
          return { StatusCode: 1 };
        },
        remove: async () => removed.push(config.name),
      };
    },
  };
}

const realIds = () => ({ uid: process.getuid(), gid: process.getgid() });

test("probeContainerUser end to end with a fake rootless engine", { skip: process.platform === "win32" }, async () => {
  const docker = fakeDocker({ writes: (c) => c.User === "0:0" });
  const mode = await probeContainerUser({
    docker,
    runtime: { engine: "podman", options: { socketPath: "/tmp/podman.sock" } },
    platform: "linux",
    ids: realIds(),
    prepareBinds: (binds) => binds.map((b) => `${b}:Z`),
    probeBases: scratchBases().probeBases,
  });
  assert.equal(mode.user, "0:0");
  assert.equal(mode.image, PROBE_IMAGE);
  assert.equal(docker.created.length, 2);
  assert.equal(docker.created[0].User, `${process.getuid()}:${process.getgid()}`);
  assert.ok(docker.created[0].HostConfig.Binds[0].endsWith(":Z"), "keeps engine bind labeling");
  assert.deepEqual(docker.created[0].Entrypoint, ["sh", "-c"]);
});

test("probeContainerUser end to end with a fake rootful engine", { skip: process.platform === "win32" }, async () => {
  const ids = realIds();
  const docker = fakeDocker({ writes: (c) => c.User === `${ids.uid}:${ids.gid}` && !c.HostConfig.UsernsMode });
  const mode = await probeContainerUser({
    docker,
    runtime: { engine: "docker", options: { socketPath: "/var/run/docker.sock" } },
    platform: "linux",
    ids,
    prepareBinds: (b) => b,
    probeBases: scratchBases().probeBases,
  });
  assert.equal(mode.user, `${ids.uid}:${ids.gid}`);
  assert.equal(docker.created.length, 1);
});

test("offline: busybox missing -> deferred, then probed with the workflow image", { skip: process.platform === "win32" }, async () => {
  clearContainerUserCache();
  const docker = fakeDocker({ hasImage: false, canPull: false, writes: (c) => c.User === "0:0" });
  const runtime = { engine: "podman", options: { socketPath: "/tmp/offline.sock" } };
  const common = { docker, runtime, platform: "linux", ids: realIds(), prepareBinds: (b) => b, probeBases: scratchBases().probeBases };

  const deferred = await ensureContainerUser(common);
  assert.equal(deferred.deferred, true);
  assert.equal(docker.created.length, 0);

  const mode = await ensureContainerUser({ ...common, fallbackImage: "pipecraft/cutadapt:5.2-pc1.2.0" });
  assert.equal(mode.user, "0:0");
  assert.ok(docker.created.every((c) => c.Image === "pipecraft/cutadapt:5.2-pc1.2.0"));
  assert.equal(docker.created[0].Platform, "linux/amd64");
});

test("cache per engine: no re-probe on switch back, re-probe on new version or socket", async () => {
  clearContainerUserCache();
  let probes = 0;
  const probe = async () => {
    probes += 1;
    return { user: "0:0", usernsHost: false, mode: "root", blocked: false, history: [] };
  };
  const dockerV1 = { version: async () => ({ Version: "27.0" }) };
  const dockerV2 = { version: async () => ({ Version: "28.0" }) };
  const docker = { engine: "docker", options: { socketPath: "/var/run/docker.sock" } };
  const podman = { engine: "podman", options: { socketPath: "/run/user/1000/podman/podman.sock" } };

  await ensureContainerUser({ docker: dockerV1, runtime: docker, probe });
  await ensureContainerUser({ docker: dockerV1, runtime: podman, probe });
  await ensureContainerUser({ docker: dockerV1, runtime: docker, probe }); // switched back
  assert.equal(probes, 2);

  await ensureContainerUser({ docker: dockerV2, runtime: docker, probe }); // engine upgraded
  assert.equal(probes, 3);
  await ensureContainerUser({
    docker: dockerV2,
    runtime: { engine: "docker", options: { socketPath: "/run/user/1000/docker.sock" } },
    probe,
  }); // different socket
  assert.equal(probes, 4);

  // Concurrent callers share one probe.
  clearContainerUserCache();
  await Promise.all([1, 2, 3].map(() => ensureContainerUser({ docker: dockerV1, runtime: docker, probe })));
  assert.equal(probes, 5);

  assert.notEqual(engineKey(docker, "27.0"), engineKey(podman, "27.0"));
});

test("applyUserMode / buildCreateConfig always set User; HOME only for non-root", () => {
  const hostUser = { user: "1000:1000", usernsHost: false, blocked: false };
  const root = { user: "0:0", usernsHost: false, blocked: false };
  const remap = { user: "1000:1000", usernsHost: true, blocked: false };
  const spec = { imageName: "img", containerName: "c", env: ["A=1"], binds: ["/h:/input"], hostConfig: { Memory: 1 } };

  const a = buildCreateConfig(spec, hostUser);
  assert.equal(a.User, "1000:1000");
  assert.ok(a.Env.includes("HOME=/tmp"));
  assert.ok(a.Env.includes("XDG_CACHE_HOME=/tmp/.cache"));
  assert.equal(a.HostConfig.UsernsMode, undefined);
  assert.deepEqual(a.HostConfig.Binds, ["/h:/input"]);
  assert.equal(a.HostConfig.Memory, 1);
  assert.equal(a.HostConfig.Init, true, "init forwards SIGTERM to the workflow script");

  const b = buildCreateConfig(spec, root);
  assert.equal(b.User, "0:0");
  assert.ok(!b.Env.some((e) => e.startsWith("HOME=")));

  const c = buildCreateConfig(spec, remap);
  assert.equal(c.HostConfig.UsernsMode, "host");

  const d = buildCreateConfig({ ...spec, env: ["HOME=/custom"] }, hostUser);
  assert.deepEqual(d.Env.filter((e) => e.startsWith("HOME=")), ["HOME=/custom"]);

  assert.throws(() => buildCreateConfig(spec, null));
});

test("createUserLock resolves once per run and surfaces blocked/deferred modes", async () => {
  let calls = 0;
  const lock = createUserLock(async (image) => {
    calls += 1;
    return { user: "0:0", blocked: false, image };
  });
  const first = await lock.get("img-a");
  const second = await lock.get("img-b");
  assert.equal(calls, 1);
  assert.equal(first, second);
  assert.equal(first.image, "img-a");

  const blocked = createUserLock(async () => ({ blocked: true, error: "nope" }));
  await assert.rejects(blocked.get("x"), /nope/);
  const deferred = createUserLock(async () => ({ deferred: true }));
  await assert.rejects(deferred.get("x"), /Could not determine/);
});

// ---- review fixes -----------------------------------------------------------

test("blocked results are not cached: the next call re-probes (B1)", async () => {
  clearContainerUserCache();
  let probes = 0;
  const probe = async () => {
    probes += 1;
    if (probes === 1) {
      return { user: null, blocked: true, error: "engine hiccup", history: [{ outcome: OUTCOME.ERROR }] };
    }
    return { user: "0:0", usernsHost: false, mode: "root", blocked: false, history: [] };
  };
  const docker = { version: async () => ({ Version: "5.4.2" }) };
  const runtime = { engine: "podman", options: { socketPath: "/tmp/b1.sock" } };
  const first = await ensureContainerUser({ docker, runtime, probe });
  assert.equal(first.blocked, true);
  const second = await ensureContainerUser({ docker, runtime, probe });
  assert.equal(second.blocked, false);
  assert.equal(second.user, "0:0");
  assert.equal(probes, 2);
  await ensureContainerUser({ docker, runtime, probe });
  assert.equal(probes, 2, "good results stay cached");
});

test("a hung probe container times out, is force-removed, and leaves no probe dirs (S1)", { skip: process.platform === "win32" }, async () => {
  const bases = scratchBases();
  const docker = fakeDocker({ writes: () => true, hangWait: true });
  const started = Date.now();
  const mode = await probeContainerUser({
    docker,
    runtime: { engine: "docker", options: { socketPath: "/var/run/docker.sock" } },
    platform: "linux",
    ids: realIds(),
    prepareBinds: (b) => b,
    probeBases: bases.probeBases,
    timeouts: FAST,
  });
  assert.ok(Date.now() - started < 5000);
  assert.equal(mode.blocked, true);
  assert.ok(mode.history.every((h) => h.outcome === OUTCOME.ERROR));
  assert.match(mode.history[0].detail, /timed out/);
  // A timeout stops further attempts (L2), so only one container was tried.
  assert.equal(docker.created.length, 1);
  assert.deepEqual(new Set(docker.removed), new Set(docker.created.map((c) => c.name)));
  assert.deepEqual(fs.readdirSync(bases.cache), []);
  assert.match(mode.error, /could not run its small test container/);
});

test("busybox pull timeout -> deferred, then the workflow image is probed (S1)", { skip: process.platform === "win32" }, async () => {
  clearContainerUserCache();
  const docker = fakeDocker({ hasImage: false, hangPull: true, writes: (c) => c.User === "0:0" });
  const runtime = { engine: "podman", options: { socketPath: "/tmp/pull-timeout.sock" } };
  const mode = await ensureContainerUser({
    docker,
    runtime,
    fallbackImage: "pipecraft/fastp:0.23.2-pc1.2.0",
    platform: "linux",
    ids: realIds(),
    prepareBinds: (b) => b,
    probeBases: scratchBases().probeBases,
    timeouts: FAST,
  });
  assert.equal(mode.user, "0:0");
  assert.equal(docker.pulls.length, 1);
  assert.ok(docker.created.every((c) => c.Image === "pipecraft/fastp:0.23.2-pc1.2.0"));
});

test("background probe never pulls busybox and caches nothing when it is missing (N5)", { skip: process.platform === "win32" }, async () => {
  clearContainerUserCache();
  const docker = fakeDocker({ hasImage: false, writes: (c) => c.User === "0:0" });
  const runtime = { engine: "podman", options: { socketPath: "/tmp/background.sock" } };
  const common = { docker, runtime, platform: "linux", ids: realIds(), prepareBinds: (b) => b, probeBases: scratchBases().probeBases };
  const background = await ensureContainerUser({ ...common, allowPull: false });
  assert.equal(background.deferred, true);
  assert.equal(docker.pulls.length, 0);
  assert.equal(docker.created.length, 0);
  const run = await ensureContainerUser({ ...common, fallbackImage: "img" });
  assert.equal(run.user, "0:0");
  assert.equal(docker.pulls.length, 1, "the run pulls busybox");
});


test("engine identity is part of the cache key (N4)", async () => {
  clearContainerUserCache();
  let probes = 0;
  const probe = async () => {
    probes += 1;
    return { user: "0:0", blocked: false, history: [] };
  };
  const runtime = { engine: "docker", options: { socketPath: "/var/run/docker.sock" } };
  const make = (security) => ({ version: async () => ({ Version: "27.0" }), info: async () => ({ ID: String(Math.random()), SecurityOptions: security }) });
  await ensureContainerUser({ docker: make(["name=seccomp"]), runtime, probe });
  await ensureContainerUser({ docker: make(["name=seccomp"]), runtime, probe });
  assert.equal(probes, 1);
  await ensureContainerUser({ docker: make(["name=seccomp", "name=userns"]), runtime, probe });
  assert.equal(probes, 2, "turning on userns-remap re-probes");
});


function fakeContainer({ stopError, removeErrors = [] } = {}) {
  const calls = [];
  return {
    calls,
    stop: async (opts) => {
      calls.push(["stop", opts]);
      if (stopError) throw stopError;
    },
    remove: async (opts) => {
      calls.push(["remove", opts]);
      const err = removeErrors.shift();
      if (err) throw err;
    },
  };
}
const httpError = (code, message) => Object.assign(new Error(`(HTTP code ${code}) ${message}`), { statusCode: code });

test("stopAndRemoveContainer: graceful stop, then remove; force only when needed (N1)", async () => {
  const normal = fakeContainer();
  await stopAndRemoveContainer(normal, 7);
  assert.deepEqual(normal.calls, [["stop", { t: 7 }], ["remove", { v: true }]]);

  const alreadyStopped = fakeContainer({ stopError: httpError(304, "container already stopped") });
  await stopAndRemoveContainer(alreadyStopped);
  assert.deepEqual(alreadyStopped.calls.map((c) => c[0]), ["stop", "remove"]);

  const stillRunning = fakeContainer({
    stopError: httpError(500, "stop failed"),
    removeErrors: [httpError(409, "cannot remove container: container is running")],
  });
  await stopAndRemoveContainer(stillRunning);
  assert.deepEqual(stillRunning.calls[2], ["remove", { v: true, force: true }], "running container is force-removed");

  const inProgress = fakeContainer({ removeErrors: [httpError(409, "removal of container x is already in progress")] });
  await stopAndRemoveContainer(inProgress);
  assert.equal(inProgress.calls.length, 2, "no force when a removal is already running");

  const gone = fakeContainer({ stopError: httpError(404, "no such container"), removeErrors: [httpError(404, "no such container")] });
  await stopAndRemoveContainer(gone);
  assert.equal(gone.calls.length, 2);
});

test("classifyRunEnd: a requested stop is 'stopped' whatever the exit code (S3)", () => {
  for (const statusCode of [0, 1, 130, 137, 143]) {
    assert.equal(classifyRunEnd({ stopRequested: true, statusCode }), "stopped");
  }
  assert.equal(classifyRunEnd({ statusCode: 0 }), "success");
  assert.equal(classifyRunEnd({ statusCode: 137 }), "error", "OOM kill without Stop is an error");
  assert.equal(classifyRunEnd({ statusCode: 143 }), "error");
  assert.equal(classifyRunEnd({ statusCode: 0, error: new Error("x") }), "error");
});

test("launchContainer retries without Init when the engine has no init binary (S2)", async () => {
  resetInitSupportForTests();
  const { PassThrough } = require("stream");
  const configs = [];
  const docker = {
    createContainer: async (config) => {
      configs.push(config);
      const attach = new PassThrough();
      return {
        modem: { demuxStream: () => {} },
        attach: async () => attach,
        start: async () => {
          if (config.HostConfig.Init) {
            throw new Error('(HTTP code 500) exec: "docker-init": executable file not found in $PATH');
          }
        },
        wait: async () => {
          attach.end();
          return { StatusCode: 0 };
        },
        stop: async () => {},
        remove: async () => {},
      };
    },
  };
  const handleStreams = (o, e) => {
    o.end();
    e.end();
    return Promise.resolve({ stdout: "ok", stderr: "" });
  };
  const spec = { imageName: "img", containerName: "c", binds: [] };
  const userMode = { user: "0:0", blocked: false };
  const result = await launchContainer(docker, spec, { userMode, handleStreams });
  assert.equal(result.StatusCode, 0);
  assert.deepEqual(configs.map((c) => Boolean(c.HostConfig.Init)), [true, false]);
  await launchContainer(docker, spec, { userMode, handleStreams });
  assert.equal(configs.length, 3, "Init is skipped for the rest of the session");
  assert.equal(configs[2].HostConfig.Init, undefined);
  resetInitSupportForTests();
});

// ---- second review ----------------------------------------------------------

const sleepMs = (ms) => new Promise((resolve) => setTimeout(resolve, ms));

// Fake engine that keeps a set of existing containers, so a leak is visible.
// `createDelay` makes createContainer resolve late.
function trackingDocker({ createDelay = 0, hangWait = false } = {}) {
  const existing = new Set();
  const started = [];
  const log = [];
  return {
    existing,
    started,
    log,
    version: async () => ({ Version: "5.4.2" }),
    getImage: () => ({ inspect: async () => ({}) }),
    getContainer: (name) => ({
      remove: async () => {
        log.push(`remove-by-name ${name} exists=${existing.has(name)}`);
        existing.delete(name);
      },
    }),
    createContainer: async (config) => {
      if (createDelay) await sleepMs(createDelay);
      existing.add(config.name);
      log.push(`created ${config.name}`);
      return {
        start: async () => {
          started.push(config.name);
          log.push(`start ${config.name}`);
        },
        wait: async () => (hangWait ? new Promise(() => {}) : { StatusCode: 1 }),
        remove: async () => {
          log.push(`remove ${config.name}`);
          existing.delete(config.name);
        },
      };
    },
  };
}

const probeOpts = (docker, bases, timeouts) => ({
  docker,
  runtime: { engine: "docker", options: { socketPath: "/var/run/docker.sock" } },
  platform: "linux",
  ids: realIds(),
  prepareBinds: (b) => b,
  probeBases: bases.probeBases,
  timeouts,
});

test("a probe timeout while createContainer is in flight never starts the late container and removes it (M1)", { skip: process.platform === "win32" }, async () => {
  const bases = scratchBases();
  const docker = trackingDocker({ createDelay: 300 });
  const mode = await probeContainerUser(probeOpts(docker, bases, { pullMs: 1000, attemptMs: 80, engineMs: 1000 }));
  assert.equal(mode.blocked, true);
  assert.equal(mode.history.length, 1, "a timeout stops further attempts");
  assert.equal(mode.history[0].timedOut, true);
  await sleepMs(700); // let the late creates resolve
  assert.deepEqual(docker.started, [], "late containers are not started");
  assert.equal(docker.existing.size, 0, `no leaked containers: ${docker.log.join(" | ")}`);
  assert.deepEqual(fs.readdirSync(bases.cache), [], "probe folder removed");
});

test("after a probe timeout no further attempts are made, in the cache dir either (L2)", { skip: process.platform === "win32" }, async () => {
  const bases = scratchBases();
  const docker = trackingDocker({ hangWait: true });
  const mode = await probeContainerUser(probeOpts(docker, bases, { pullMs: 1000, attemptMs: 60, engineMs: 1000 }));
  assert.equal(mode.blocked, true);
  assert.equal(docker.existing.size, 0);
  // Exactly one create: no attempt 2/3 and no visible-folder retry.
  const tried = new Set(docker.log.flatMap((l) => l.match(/pipecraft-user-probe-[\w-]+/) || []));
  assert.equal(tried.size, 1, docker.log.join(" | "));
  assert.deepEqual(fs.readdirSync(bases.cache), []);
});

function launchDocker({ createDelay = 0 } = {}) {
  const { PassThrough } = require("stream");
  const events = [];
  return {
    events,
    createContainer: async () => {
      if (createDelay) await sleepMs(createDelay);
      events.push("created");
      const attach = new PassThrough();
      return {
        modem: { demuxStream: () => {} },
        attach: async () => attach,
        start: async () => events.push("started"),
        wait: async () => {
          attach.end();
          return { StatusCode: 0 };
        },
        stop: async () => events.push("stopped"),
        remove: async () => events.push("removed"),
      };
    },
  };
}
const drainStreams = (o, e) => {
  o.end();
  e.end();
  return Promise.resolve({ stdout: "", stderr: "" });
};

test("Stop pressed while the workflow container is being created: it is removed without starting (L3)", async () => {
  resetInitSupportForTests();
  const docker = launchDocker({ createDelay: 100 });
  let stopRequested = false;
  setTimeout(() => {
    stopRequested = true;
  }, 30);
  await assert.rejects(
    launchContainer(
      docker,
      { imageName: "img", containerName: "c", binds: [] },
      { userMode: { user: "0:0", blocked: false }, handleStreams: drainStreams, shouldAbort: () => stopRequested }
    ),
    (err) => err.stopped === true
  );
  assert.ok(!docker.events.includes("started"), docker.events.join(","));
  assert.ok(docker.events.includes("removed"), docker.events.join(","));
});

test("Stop pressed while the workflow container is starting: it is stopped right away (L3)", async () => {
  resetInitSupportForTests();
  const docker = launchDocker();
  const original = docker.createContainer;
  let stopRequested = false;
  docker.createContainer = async (config) => {
    const c = await original(config);
    c.start = async () => {
      docker.events.push("started");
      stopRequested = true; // user clicks Stop while start is in flight
    };
    return c;
  };
  await assert.rejects(
    launchContainer(
      docker,
      { imageName: "img", containerName: "c", binds: [] },
      { userMode: { user: "0:0", blocked: false }, handleStreams: drainStreams, shouldAbort: () => stopRequested }
    ),
    (err) => err.stopped === true
  );
  assert.ok(docker.events.includes("stopped") && docker.events.includes("removed"), docker.events.join(","));
});
