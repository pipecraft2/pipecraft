/* Unit tests for the container-user probe. Run with `yarn test:unit`. */
const test = require("node:test");
const assert = require("node:assert/strict");
const fs = require("fs");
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
const { buildCreateConfig } = require("../../src/utils/containerLaunch");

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
  assert.equal(classifyOutcome({ error: new Error("x"), hostUid: 1000 }), OUTCOME.ERROR);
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
function fakeDocker({ writes, hasImage = true, canPull = true, version = "5.4.2" }) {
  const created = [];
  const pulls = [];
  return {
    created,
    pulls,
    version: async () => ({ Version: version }),
    getImage: () => ({
      inspect: async () => {
        if (!hasImage) throw new Error("no such image");
        return {};
      },
    }),
    pull: (image, cb) => {
      pulls.push(image);
      if (!canPull) return cb(new Error("network unreachable"));
      cb(null, {});
    },
    modem: { followProgress: (stream, done) => done(null) },
    createContainer: async (config) => {
      created.push(config);
      const [hostDir, containerDir] = config.HostConfig.Binds[0].split(":");
      const target = config.Cmd[0].split(" > ")[1];
      return {
        start: async () => {},
        wait: async () => {
          if (writes(config)) {
            fs.writeFileSync(path.join(hostDir, path.relative(containerDir, target)), "x");
            return { StatusCode: 0 };
          }
          return { StatusCode: 1 };
        },
        remove: async () => {},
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
  });
  assert.equal(mode.user, `${ids.uid}:${ids.gid}`);
  assert.equal(docker.created.length, 1);
});

test("offline: busybox missing -> deferred, then probed with the workflow image", { skip: process.platform === "win32" }, async () => {
  clearContainerUserCache();
  const docker = fakeDocker({ hasImage: false, canPull: false, writes: (c) => c.User === "0:0" });
  const runtime = { engine: "podman", options: { socketPath: "/tmp/offline.sock" } };
  const common = { docker, runtime, platform: "linux", ids: realIds(), prepareBinds: (b) => b };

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
