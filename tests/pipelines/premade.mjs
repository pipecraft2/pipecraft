// Start one premade pipeline the way Run.vue does: steps with selected
// true or "always", scripts from src/pipecraft-core/service_scripts, and the
// values stored on those steps. Reads are copied into outDir and that folder
// is mounted at /input, so the download stays unchanged.
import fs from "fs";
import path from "path";
import slash from "slash";
import _ from "lodash";
import { stringify } from "envfile";
import store from "../../src/store/index.js";
import { buildFileBinds, containerPathsByInput } from "../../src/utils/fileMounts.js";
import { prepareDbCacheBind } from "../../src/utils/dbCache.js";
import { applyNextItsChimeraParams, getServiceScriptsPath } from "../../src/utils/scriptsPath.js";
import { APP_LABEL, collectStreams, launchContainer } from "../../src/utils/containerLaunch.js";
import { ensureContainerUser } from "../../src/utils/containerUser.js";
import { AMD64, IMAGES, ensureImage } from "../../src/utils/images.js";
import hostInfo from "../../src/utils/hostInfo.js";
import {
  ensureDockerRuntime,
  ensurePodmanRuntime,
  getCachedRuntime,
  getDocker,
  getKnownRuntime,
  setCachedRuntime,
} from "../../src/utils/containerRuntime.js";

function resolveScript(step) {
  const scriptName = step.scriptName;
  if (scriptName && typeof scriptName === "object") {
    return scriptName[store.state.data.dada2mode];
  }
  return scriptName;
}

function selectedSteps(workflow) {
  const steps = store.state[workflow];
  if (!Array.isArray(steps)) {
    throw new Error(`No workflow named ${workflow} in the store.`);
  }
  return steps.filter((step) => step.selected === true || step.selected === "always");
}

// Same env lines Run.vue createCustomVariableObj writes for one step.
function stepEnv(step, workflow) {
  let inputs = (step.Inputs || []).concat(step.extraInputs || []);
  const containerPaths = containerPathsByInput(inputs, store.getters.check_depends_on);
  if (Array.isArray(step.extraEnvFromServices)) {
    step.extraEnvFromServices.forEach((otherName) => {
      const other = store.state[workflow].find((service) => service.serviceName === otherName);
      if (other) {
        inputs = inputs.concat(other.Inputs || [], other.extraInputs || []);
      }
    });
  }
  const env = [];
  const nextFlowParams = {};
  inputs.forEach((input) => {
    const varObj = {};
    const containerPath = containerPaths.get(input);
    if (containerPath) {
      nextFlowParams[input.name] = containerPath;
      varObj[input.name] = containerPath;
    } else if (input.type === "boolfile") {
      if (input.active === true && input.value != "undefined" && input.value != "") {
        nextFlowParams[input.name] = Array.isArray(input.value) ? input.value.join() : input.value;
        varObj[input.name] = input.value;
      } else {
        varObj[input.name] = "undefined";
      }
    } else {
      if (input.value != "undefined" && input.value != "") {
        if (Array.isArray(input.value)) {
          nextFlowParams[input.name] = input.value.join();
        } else if (input.name == "ITSx_evalue") {
          nextFlowParams[input.name] = parseFloat(input.value);
        } else {
          nextFlowParams[input.name] = input.value;
        }
      }
      varObj[input.name] = input.value;
    }
    env.push(stringify(varObj).replace(/(\r\n|\n|\r)/gm, ""));
  });
  const dataInfo = {
    workingDir: store.state.workingDir,
    debugger: store.state.data.debugger,
    dada2mode: store.state.data.dada2mode,
    pipeline: store.state.data.pipeline,
    service: store.state.data.service,
    output_fasta: store.state.data.output_fasta,
    output_feature_table: store.state.data.output_feature_table,
  };
  Object.entries(dataInfo).forEach(([key, value]) => {
    env.push(stringify({ [key]: value }).replace(/(\r\n|\n|\r)/gm, ""));
  });
  return { env, nextFlowParams };
}

function bindsFor(step, inputDir) {
  const inputs = (step.Inputs || []).concat(step.extraInputs || []);
  const isHidden = store.getters.check_depends_on;
  const binds = [
    `${getServiceScriptsPath()}:/scripts:ro`,
    `${slash(inputDir)}:/input`,
    ...buildFileBinds(inputs, isHidden, step.scriptName),
  ];
  const dbCacheBind = prepareDbCacheBind(step, inputs, isHidden);
  if (dbCacheBind) binds.push(dbCacheBind);
  return binds;
}

function logValue(log, name) {
  const matches = String(log || "").match(new RegExp(`(${name}=.*)`, "g"));
  if (!matches || !matches.length) return null;
  const value = matches[0].replace('"', "").split("=")[1];
  return value || null;
}

function applyStepLog(stdout) {
  const fileFormat = logValue(stdout, "fileFormat");
  store.commit("addInputInfo", {
    fileFormat: fileFormat || store.state.data.fileFormat,
    readType: store.state.data.readType,
    output_fasta: logValue(stdout, "output_fasta"),
    output_feature_table: logValue(stdout, "output_feature_table"),
  });
  const workingDir = logValue(stdout, "workingDir");
  if (workingDir) store.commit("addWorkingDir", workingDir);
}

async function connectEngine() {
  for (const name of ["docker", "podman"]) {
    const ensure = name === "podman" ? ensurePodmanRuntime : ensureDockerRuntime;
    const runtime = await ensure(getKnownRuntime(name)).catch(() => null);
    if (runtime?.options) {
      setCachedRuntime(runtime);
      return runtime;
    }
  }
  throw new Error("No container engine is running. Start Docker or Podman and run this again.");
}

async function clearContainerConflicts(name) {
  const container = getDocker().getContainer(name);
  const info = await container.inspect().catch((error) => {
    if (error?.statusCode === 404) return null;
    throw error;
  });
  if (!info) return;
  if (info.State?.Running && info.Config?.Labels?.[APP_LABEL] !== "1") {
    throw new Error(`A running container named "${name}" was not started by PipeCraft. Stop or rename it, then start again.`);
  }
  await container.remove({ v: true, force: true }).catch((error) => {
    if (error?.statusCode !== 404) throw error;
  });
}

function tail(result) {
  return `${result.stderr || ""}\n${result.stdout || ""}`.trim().split(/\r?\n/).slice(-40).join("\n");
}

async function runSpec(spec, userMode, resources) {
  await ensureImage(getDocker(), spec.imageName, { platform: AMD64 });
  await clearContainerConflicts(spec.containerName);
  const result = await launchContainer(
    getDocker(),
    {
      ...spec,
      env: [
        `fileFormat=${store.state.data.fileFormat}`,
        `readType=${store.state.data.readType}`,
        `cores=${resources.NCPU}`,
        `memoryBytes=${resources.MemTotal}`,
        `HOST_OS=${hostInfo.os}`,
        `HOST_ARCH=${hostInfo.arch}`,
        ...spec.env,
      ],
      hostConfig: { Memory: resources.MemTotal, NanoCpus: Math.round(Number(resources.NCPU) * 1e9) },
    },
    { userMode, handleStreams: (stdout, stderr) => collectStreams(stdout, stderr) }
  );
  if (result.StatusCode !== 0) {
    throw new Error(`${spec.containerName} exited ${result.StatusCode}\n${tail(result)}`);
  }
  return result;
}

function prepareRun({ workflow, outDir, readType, fileFormat }) {
  store.commit("addWorkingDir", "/input");
  store.commit("addInputDir", outDir);
  store.commit("addInputInfo", {
    fileFormat,
    readType,
    output_fasta: "",
    output_feature_table: "",
  });
  store.state.data.pipeline = workflow;
  store.state.data.debugger = false;
}

function copyInputs(dataDir, outDir, requireFiles) {
  const missing = requireFiles.filter((name) => !fs.existsSync(path.join(dataDir, name)));
  if (missing.length) {
    throw new Error(`Missing input files in ${dataDir}:\n  - ${missing.join("\n  - ")}`);
  }
  fs.cpSync(dataDir, outDir, { recursive: true });
}

function nextItsSpec(outDir) {
  const step = _.cloneDeep(store.state.NextITS[0]);
  step.scriptName = "NextITS_Pipeline.sh";
  step.Inputs = step.Inputs.concat(store.state.NextITS[1].Inputs);
  step.extraInputs = step.extraInputs.concat(store.state.NextITS[1].extraInputs);
  store.state.data.service = "Step_1";
  const { env, nextFlowParams } = stepEnv(step, "NextITS");
  const configPath = path.join(outDir, "NextFlowConfig.json");
  fs.writeFileSync(configPath, JSON.stringify(applyNextItsChimeraParams(nextFlowParams)));
  const binds = bindsFor(step, outDir).map((bind) => bind.replace(/:\/input(:|$)/, ":/Input$1"));
  binds.unshift(`${slash(configPath)}:/workflow_configs/NextFlowConfig.json:ro`);
  return {
    imageName: IMAGES.nextits,
    containerName: "Step_1",
    command: ["bash", "-c", "bash /scripts/NextITS_Pipeline.sh"],
    workingDir: "/",
    env,
    binds,
  };
}

function premadeSpec(step, workflow, outDir) {
  const scriptName = resolveScript(step);
  store.state.data.service = String(step.serviceName).replace(/ /g, "_");
  const launched = { ...step, scriptName };
  return {
    imageName: step.imageName,
    containerName: step.serviceName.replaceAll(" ", "_"),
    command: ["bash", "-c", `bash /scripts/${scriptName}`],
    workingDir: store.state.workingDir,
    env: stepEnv(launched, workflow).env,
    binds: bindsFor(launched, outDir),
  };
}

export async function runPremade({ workflow, dataDir, outDir, readType, fileFormat, requireFiles }) {
  copyInputs(dataDir, outDir, requireFiles);
  prepareRun({ workflow, outDir, readType, fileFormat });
  const runtime = await connectEngine();
  const info = await getDocker().info();
  store.commit("setEngineCapacity", { NCPU: info.NCPU, MemTotal: info.MemTotal });
  const resources = store.getters.containerResources;
  const userMode = await ensureContainerUser({ docker: getDocker(runtime), runtime });
  if (userMode.blocked) throw new Error(userMode.error);
  console.log(
    `${workflow}: ${runtime.engine}, ${resources.NCPU} CPU, ${resources.MemTotal} bytes, user ${userMode.user}, ${readType} ${fileFormat}`
  );

  if (workflow === "NextITS") {
    const spec = nextItsSpec(outDir);
    console.log(`step Step_1 (${spec.imageName})`);
    await runSpec(spec, userMode, resources);
    return;
  }

  const steps = selectedSteps(workflow);
  for (let i = 0; i < steps.length; i++) {
    const step = steps[i];
    const spec = premadeSpec(step, workflow, outDir);
    console.log(`step ${i + 1}/${steps.length} ${step.serviceName} (${spec.command[2]})`);
    const result = await runSpec(spec, userMode, resources);
    applyStepLog(result.stdout);
  }
}
