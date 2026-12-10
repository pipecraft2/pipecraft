// Engine smoke test: PipeCraft's real engine modules in plain Node.
// EXPECT=<docker|podman>-<rootful|rootless>  one engine, including the user probe
// EXPECT=both                                 Docker and Podman are both usable
// EXPECT omitted on macOS/Windows             whichever engine answers
//
// node --import ./tests/esm-register.mjs tests/smoke/engine-smoke.mjs
import fs from "fs";
import os from "os";
import path from "path";
import * as rt from "../../src/utils/containerRuntime";
import { ensureContainerUser } from "../../src/utils/containerUser";
import * as cl from "../../src/utils/containerLaunch";
import { AMD64, ensureImage } from "../../src/utils/images";
import hostInfo from "../../src/utils/hostInfo";

const expect = process.env.EXPECT || "";
const both = expect === "both";
const [engine, kind] = both ? [] : expect.split("-");
const linux = process.platform === "linux";
const BUSYBOX = "docker.io/library/busybox:1.36";
const GB = 1024 ** 3;
// Linux CI pulls as before; macOS/Windows pull the amd64 image the app runs.
const pullOptions = linux ? {} : { platform: AMD64 };
const { uid, gid } = hostInfo; // null on Windows
let failed = 0;
const check = (name, ok, detail = "") => {
  console.log(`${ok ? "PASS" : "FAIL"} ${name}${detail ? ` (${detail})` : ""}`);
  if (!ok) failed += 1;
};
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

// Same cap as the store's containerResources getter.
function capResources(requested, cap) {
  return {
    NCPU: cap.NCPU ? Math.min(requested.NCPU, cap.NCPU) : requested.NCPU,
    MemTotal: cap.MemTotal ? Math.min(requested.MemTotal, cap.MemTotal) : requested.MemTotal,
  };
}

async function connect(name) {
  const known = rt.getKnownRuntime(name);
  const ensure = name === "podman" ? rt.ensurePodmanRuntime : rt.ensureDockerRuntime;
  return ensure(known);
}

// No EXPECT on macOS/Windows: use the engine that answers, Docker first.
async function connectAny() {
  for (const name of ["docker", "podman"]) {
    const runtime = await connect(name).catch(() => null);
    if (runtime?.options) return runtime;
  }
  return null;
}

async function assertLimits(docker, name, limits) {
  const container = await docker.createContainer({
    Image: BUSYBOX,
    name,
    Cmd: ["true"],
    HostConfig: {
      NanoCpus: Math.round(limits.NCPU * 1e9),
      Memory: limits.MemTotal,
      MemorySwap: limits.MemTotal,
    },
  });
  try {
    await container.start();
    const info = await container.inspect();
    const gotCpu = info.HostConfig?.NanoCpus / 1e9;
    const gotMem = info.HostConfig?.Memory;
    const cpuOk = Math.abs(gotCpu - limits.NCPU) < 0.01;
    const memOk = gotMem === limits.MemTotal;
    check(
      `${name} has ${limits.NCPU} CPU and ${limits.MemTotal} bytes`,
      cpuOk && memOk,
      `NanoCpus=${info.HostConfig?.NanoCpus} Memory=${gotMem}`
    );
  } finally {
    await container.remove({ force: true }).catch(() => {});
  }
}

(async () => {
  const detected = rt.detectRuntimes();
  let runtime;
  if (both) {
    const docker = await connect("docker").catch((error) => {
      check("docker answers", false, error.message);
      return null;
    });
    const podman = await connect("podman").catch((error) => {
      check("podman answers", false, error.message);
      return null;
    });
    check(
      "both engines detected",
      Boolean(detected.available?.docker?.detected && detected.available?.podman?.detected && docker?.options && podman?.options),
      `docker=${docker?.engine || "no"} podman=${podman?.engine || "no"}`
    );
    runtime = docker;
  } else if (!expect && !linux) {
    runtime = await connectAny();
  } else {
    runtime = await connect(engine);
  }
  if (!runtime?.options) {
    check("engine connected", false, "no runtime");
    return;
  }
  rt.setCachedRuntime(runtime);
  const where = runtime?.options?.socketPath || JSON.stringify(runtime?.options);
  const found = `${runtime?.engine} rootless=${runtime?.rootless} at ${where}`;
  if (both) {
    check("checks run against docker", runtime.engine === "docker", found);
  } else if (!expect && !linux) {
    console.log(`INFO engine detected (${found})`);
  } else {
    check("engine detected", runtime?.engine === engine && runtime.rootless === (kind === "rootless"), found);
  }
  const docker = rt.getDocker();

  await docker.getImage(BUSYBOX).remove({ force: true }).catch(() => {});
  check("busybox pull", (await ensureImage(docker, BUSYBOX, pullOptions)) === true && (await ensureImage(docker, BUSYBOX, pullOptions)) === false);

  const info = await docker.info();
  const cap = { NCPU: info.NCPU, MemTotal: info.MemTotal };
  const fit = capResources({ NCPU: 2, MemTotal: GB }, cap);
  const over = capResources({ NCPU: cap.NCPU + 8, MemTotal: cap.MemTotal + GB }, cap);
  check(
    "oversized CPU/RAM request is capped at engine capacity",
    over.NCPU === cap.NCPU && over.MemTotal === cap.MemTotal,
    `cap ${cap.NCPU} CPU / ${cap.MemTotal} bytes, capped request ${over.NCPU} / ${over.MemTotal}`
  );
  await assertLimits(docker, "pc-smoke-limit-fit", fit);
  await assertLimits(docker, "pc-smoke-limit-over", over);

  const mode = await ensureContainerUser({ docker, runtime });
  // macOS/Windows are not probed and use 0:0. Linux rootless is 0:0.
  // Linux rootful, including the both-engines job, is the runner's uid:gid.
  const rootless = !both && kind === "rootless";
  const wantUser = !linux || rootless ? "0:0" : `${uid}:${gid}`;
  check("probe user", mode.user === wantUser && !mode.warning, `got ${mode.user} (${mode.mode}), want ${wantUser}`);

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
