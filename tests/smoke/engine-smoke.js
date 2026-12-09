// Engine smoke test: PipeCraft's real engine modules in plain Node.
// EXPECT=<docker|podman>-<rootful|rootless> node tests/smoke/engine-smoke.js
// EXPECT may be omitted on macOS/Windows: the engine found is only reported.
const fs = require("fs");
const os = require("os");
const path = require("path");
const rt = require("../../src/utils/containerRuntime");
const { ensureContainerUser } = require("../../src/utils/containerUser");
const cl = require("../../src/utils/containerLaunch");
const { AMD64, ensureImage } = require("../../src/utils/images");
const hostInfo = require("../../src/utils/hostInfo");

const expect = process.env.EXPECT || "";
const [engine, kind] = expect.split("-");
const linux = process.platform === "linux";
const BUSYBOX = "docker.io/library/busybox:1.36";
// Linux CI pulls as before; macOS/Windows pull the amd64 image the app runs.
const pullOptions = linux ? {} : { platform: AMD64 };
const { uid, gid } = hostInfo; // null on Windows
let failed = 0;
const check = (name, ok, detail = "") => {
  console.log(`${ok ? "PASS" : "FAIL"} ${name}${detail ? ` (${detail})` : ""}`);
  if (!ok) failed += 1;
};
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

// No EXPECT on macOS/Windows: use the engine that answers, Docker first.
async function connectAny() {
  for (const name of ["docker", "podman"]) {
    const known = rt.getKnownRuntime(name);
    const ensure = name === "podman" ? rt.ensurePodmanRuntime : rt.ensureDockerRuntime;
    const runtime = await ensure(known).catch(() => null);
    if (runtime?.options) return runtime;
  }
  return null;
}

(async () => {
  rt.detectRuntimes();
  let runtime;
  if (!expect && !linux) {
    runtime = await connectAny();
  } else {
    const known = rt.getKnownRuntime(engine);
    runtime = engine === "podman" ? await rt.ensurePodmanRuntime(known) : await rt.ensureDockerRuntime(known);
  }
  rt.setCachedRuntime(runtime);
  const where = runtime?.options?.socketPath || JSON.stringify(runtime?.options);
  const found = `${runtime?.engine} rootless=${runtime?.rootless} at ${where}`;
  if (!expect && !linux) console.log(`INFO engine detected (${found})`);
  else check("engine detected", runtime?.engine === engine && runtime.rootless === (kind === "rootless"), found);
  const docker = rt.getDocker();

  await docker.getImage(BUSYBOX).remove({ force: true }).catch(() => {});
  check("busybox pull", (await ensureImage(docker, BUSYBOX, pullOptions)) === true && (await ensureImage(docker, BUSYBOX, pullOptions)) === false);

  const mode = await ensureContainerUser({ docker, runtime });
  // macOS/Windows hosts are not probed: containers run as 0:0 (containerUser.js).
  const want = !linux || kind === "rootless" ? "0:0" : `${uid}:${gid}`;
  check("probe user", mode.user === want && !mode.warning, `got ${mode.user} (${mode.mode}), want ${want}`);

  const dir = fs.mkdtempSync(path.join(os.tmpdir(), "pc-smoke-"));
  const run = await cl.launchContainer(docker, {
    imageName: BUSYBOX, containerName: "pc-smoke-write", binds: [`${dir}:/w`],
    command: ["sh", "-c", "mkdir -p /w/sub && echo hi > /w/sub/f && touch /w/g"],
  }, { userMode: mode });
  // Ownership is only checked on Linux; macOS/Windows VMs map it to the host user.
  const files = ["sub", "sub/f", "g"].map((f) => fs.statSync(path.join(dir, f)));
  const owned = !linux || files.every((s) => s.uid === uid);
  let deleted = false;
  try { fs.rmSync(dir, { recursive: true }); deleted = !fs.existsSync(dir); } catch (e) { console.log(e.message); }
  check(linux ? "bind write owned by runner and deletable" : "bind write present and deletable",
    run.StatusCode === 0 && owned && deleted,
    `exit ${run.StatusCode}, ${linux ? `owners ${files.map((s) => `${s.uid}:${s.gid}`).join(",")}, ` : ""}deleted=${deleted}`);

  const long = cl.launchContainer(docker, { imageName: BUSYBOX, containerName: "pc-smoke-sleep", command: ["sleep", "300"] },
    { userMode: mode });
  const sleeper = docker.getContainer("pc-smoke-sleep");
  for (let i = 0; i < 60 && !(await sleeper.inspect().catch(() => null))?.State?.Running; i++) await sleep(250);
  const t0 = Date.now();
  await cl.stopAndRemoveContainer(sleeper);
  const end = await long.then((r) => ({ statusCode: r.StatusCode }), (error) => ({ error }));
  const secs = (Date.now() - t0) / 1000;
  const verdict = cl.classifyRunEnd({ stopRequested: true, ...end });
  check("stop returns fast and is classified stopped", secs < 5 && verdict === "stopped",
    `${secs.toFixed(1)} s, exit ${end.statusCode ?? cl.errorText(end.error)}, ${verdict}`);

  const create = async (name, labelled) => {
    const cfg = cl.buildCreateConfig({ imageName: BUSYBOX, containerName: name, command: ["sleep", "300"] }, mode);
    if (!labelled) delete cfg.Labels;
    const c = await docker.createContainer(cfg);
    await c.start();
  };
  await create("pc-smoke-labelled", true);
  await create("pc-smoke-control", false);
  await cl.sweepByLabel(docker, `${cl.APP_LABEL}=1`);
  const names = (await docker.listContainers({ all: true })).map((c) => c.Names[0].replace(/^\//, ""));
  check("label sweep spares unlabelled", !names.includes("pc-smoke-labelled") && names.includes("pc-smoke-control"),
    `left: ${names.filter((n) => n.startsWith("pc-smoke")).join(",") || "none"}`);
  await docker.getContainer("pc-smoke-control").remove({ force: true }).catch(() => {});
})()
  .catch((err) => { check("unexpected error", false, err.stack || err); })
  .finally(() => {
    console.log(failed ? `${failed} check(s) failed` : "All checks passed");
    process.exit(failed ? 1 : 0);
  });
