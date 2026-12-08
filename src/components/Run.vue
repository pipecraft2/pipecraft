<template>
  <v-tooltip right :disabled="isTooltipDisabled">
    <template v-slot:activator="{ on }">
      <div v-on="on">
        <v-btn
          block
          :disabled="isButtonDisabled"
          :class="buttonClasses"
          @click="handleStartClick"
        >
          Start
        </v-btn>
      </div>
    </template>

    <!-- Tooltip Content -->
    <div v-if="showOptimOTUWarning">
      Missing outgroup database for protax classification
    </div>
    <div v-if="isDockerStopped">
      {{ engineNotFoundMessage }}
    </div>
    <div v-if="isNoFilesSelected">
      No files selected!
    </div>
    <div v-if="showMissingServicesWarning">
      Missing selected services or mandatory inputs
    </div>
    <div v-if="showMissingInputsWarning">
      Missing mandatory inputs
    </div>
  </v-tooltip>
</template>

<script>
import path from 'path';
import fs from 'fs';
import slash from 'slash';
import Swal from 'sweetalert2';
import JSONfn from 'json-fn';
import { mapState, mapGetters } from "vuex";
import { stringify } from "envfile";
import cloneDeep from 'lodash/cloneDeep';
import { getServiceScriptsPath, getWorkflowConfigPath, applyNextItsChimeraParams } from "../utils/scriptsPath";
import { buildFileBinds, containerPathsByInput } from "../utils/fileMounts";
import { prepareDbCacheBind } from "../utils/dbCache";
import { prepareBindMounts, applyEngineHostConfig } from "../utils/containerRuntime";
import { createUserLock } from "../utils/containerUser";
import { launchContainer, classifyRunEnd } from "../utils/containerLaunch";
import { OPTIMOTU_IMAGE } from "../utils/images";

function stoppedError() {
  const error = new Error("Workflow stopped");
  error.stopped = true;
  return error;
}

export default {
  name: "Run",
  computed: {
    ...mapState({
      selectedSteps: (state) => state.selectedSteps,
    }),
    ...mapGetters(['isDockerActive', 'engineNotFoundMessage']),
    isButtonDisabled() {
      return this.isDockerStopped ||
             this.isNoFilesSelected ||
             this.workflowInProgress ||
             this.isWorkflowNotReady;
    },

    isTooltipDisabled() {
      return !this.isButtonDisabled;
    },

    isDockerStopped() {
      return !this.isDockerActive;
    },

    // A run (or its Stop) has not fully unwound yet, e.g. still pulling.
    workflowInProgress() {
      return this.$store.state.workflowRunCount > 0;
    },

    isNoFilesSelected() {
      return this.$store.state.inputDir === '';
    },

    isWorkflowNotReady() {
      const { workflowName } = this.$route.params;

      if (!workflowName) {
        return !this.$store.getters.selectedStepsReady;
      }

      if (workflowName === 'OptimOTU') {
        return this.$store.state.OptimOTU[8].Inputs[1].value === 'undefined';
      }

      return !this.$store.getters.customWorkflowReady;
    },

    showOptimOTUWarning() {
      return this.$route.params.workflowName === 'OptimOTU' &&
             this.$store.state.OptimOTU[8].Inputs[1].value === 'undefined' ||
             this.$store.state.OptimOTU[8].Inputs[1].value === 'custom';
    },

    showMissingServicesWarning() {
      return !this.$store.getters.selectedStepsReady &&
             !this.$route.params.workflowName;
    },

    showMissingInputsWarning() {
      return 'workflowName' in this.$route.params &&
             !this.$store.getters.customWorkflowReady;
    },

    buttonClasses() {
      return {
        'error-border': this.isButtonDisabled,
        'success-border': !this.isButtonDisabled,
        'bg-dark': true
      };
    }
  },
  methods: {
    async confirmRun(name) {
      return Swal.fire({
        title: `Run ${name.replace(/_/g, " ")}?`,
        showCancelButton: true,
        confirmButtonColor: "#3085d6",
        cancelButtonColor: "#d33",
        confirmButtonText: "Continue",
        theme: "dark",
      });
    },
    async updateRunInfo(i, len, Hname, name) {
      this.$store.commit("addRunInfo", [true, name, i, len, Hname]);
    },

    handleStartClick() {
      if (this.workflowInProgress) {
        return;
      }
      const { workflowName } = this.$route.params;

      if (!workflowName) {
        return this.runWorkflow({
          name: "workflow",
          steps: this.buildQuickToolSteps(),
        });
      }

      if (workflowName.includes("NextITS")) {
        return this.runWorkflow({
          name: "NextITS",
          steps: this.buildNextITSSteps(),
        });
      }

      if (workflowName.includes("OptimOTU")) {
        return this.runWorkflow({
          name: "OptimOTU",
          steps: this.buildOptimOTUSteps(),
        });
      }

      if (workflowName.includes("FunBarONT")) {
        return this.runWorkflow({
          name: "FunBarONT",
          steps: this.buildFunBarONTSteps(),
          successTitle: "FunBarONT pipeline finished successfully",
          successText: "Results are in your sequences directory",
        });
      }

      return this.runWorkflow({
        name: workflowName,
        steps: this.buildPremadeSteps(workflowName),
      });
    },

    /**
     * One dockerode path for every workflow and every step (shared with
     * fastqcANDmultiqc.vue through utils/containerLaunch.js).
     * The container user comes from the per-engine probe, locked for the
     * whole run by `userLock`. Removes the container when it exits.
     * Does not reset workingDir.
     */
    async runContainer(spec) {
      const {
        imageName,
        containerName,
        command,
        env = [],
        binds,
        workingDir,
        log,
        sanitizeChunk,
        userLock,
      } = spec;

      await this.$store.dispatch("imageCheck", imageName);
      await this.$store.dispatch("clearContainerConflicts", containerName);
      const userMode = await userLock.get(imageName);
      // Stop pressed while the image was pulling or the probe ran: there is
      // no container yet, so do not create one.
      if (this.$store.state.stopRequested) {
        throw stoppedError();
      }

      const memory = this.$store.state.dockerInfo.MemTotal;
      const nanoCpus = Math.round(Number(this.$store.state.dockerInfo.NCPU) * 1e9);
      return launchContainer(
        this.$docker,
        {
          imageName,
          containerName,
          command,
          workingDir,
          env: [
            `fileFormat=${this.$store.state.data.fileFormat}`,
            `readType=${this.$store.state.data.readType}`,
            ...env,
          ],
          binds: prepareBindMounts(binds),
          hostConfig: applyEngineHostConfig({ Memory: memory, NanoCpus: nanoCpus }),
        },
        {
          userMode,
          shouldAbort: () => this.$store.state.stopRequested,
          handleStreams: (stdoutStream, stderrStream) =>
            this.handleDemuxedStreams(stdoutStream, stderrStream, log, sanitizeChunk),
        }
      );
    },

    /**
     * Shared orchestrator. Premade pipelines pass many steps; OptimOTU,
     * NextITS, FunBarONT, and Quick tools pass one.
     */
    async runWorkflow({ name, steps, successTitle, successText }) {
      let log = null;
      let started = false;
      const startTime = Date.now();
      // Counted from the confirmation dialog on, so a second click on Start
      // cannot open a second run (or reset this one's stop flag) meanwhile.
      if (this.workflowInProgress) {
        return;
      }
      this.$store.commit("addWorkflowRun");
      let runEnded = false;
      const endRun = () => {
        if (!runEnded) {
          runEnded = true;
          this.$store.commit("removeWorkflowRun");
        }
      };

      try {
        const confirmed = await this.confirmRun(name);
        if (!confirmed.isConfirmed) {
          return;
        }
        started = true;
        this.$store.commit("setStopRequested", false);

        // Every container of this run uses the same user. The first container
        // resolves it (probing with its own image if busybox is unavailable).
        const userLock = createUserLock((image) =>
          this.$store.dispatch("resolveContainerUser", { fallbackImage: image })
        );

        this.$store.commit("addWorkingDir", "/input");
        this.autoSaveConfig();
        this.$store.state.data.pipeline = name.replace(/ /g, "_");

        if (this.$store.state.data.debugger) {
          log = fs.createWriteStream(
            `${this.$store.state.inputDir}/Pipecraft_${name}_${new Date()
              .toJSON()
              .slice(0, 10)}.txt`
          );
        }

        for (let i = 0; i < steps.length; i++) {
          const step = steps[i];
          if (typeof step.beforeStart === "function") {
            try {
              await step.beforeStart();
            } catch (error) {
              console.error("Failed to generate pipeline configuration:", error);
              await Swal.fire({
                title: "Configuration Error",
                text:
                  error.code === "ENOENT" || error.code === "EACCES"
                    ? "Could not write configuration file. Check file permissions."
                    : error.message || "Failed to generate pipeline configuration.",
                confirmButtonText: "OK",
                theme: "dark",
              });
              return;
            }
          }

          if (step.serviceName) {
            this.$store.state.data.service = String(step.serviceName).replace(
              / /g,
              "_"
            );
          }

          const spec = typeof step.buildSpec === "function"
            ? await step.buildSpec()
            : step;
          const containerName = spec.containerName;
          this.$store.state.runInfo.active = true;
          this.$store.state.runInfo.containerID = containerName;
          this.updateRunInfo(i, steps.length, containerName, name);

          const runResult = await this.runContainer({
            ...spec,
            userLock,
            log,
            sanitizeChunk: spec.sanitizeChunk || step.sanitizeChunk,
          });

          const outcome = classifyRunEnd({
            stopRequested: this.$store.state.stopRequested,
            statusCode: runResult.StatusCode,
          });
          if (outcome === "stopped") {
            await this.handleDockerError(stoppedError(), log);
            return;
          }
          if (outcome === "success") {
            if (typeof step.afterStep === "function") {
              await step.afterStep(runResult);
            }
            if (i < steps.length - 1) {
              // Between steps keep the Stop button: the next step may spend
              // time pulling its image. finishRun resets it at the end.
              this.$store.state.runInfo.containerID = null;
            } else {
              this.$store.commit("resetRunInfo");
            }
            continue;
          }

          const message = step.errorFromLogs
            ? this.extractPipelineError(runResult.stdout, runResult.stderr)
            : (runResult.stderr || runResult.stdout || "Unknown error");
          await this.handleDockerError(
            { message, StatusCode: runResult.StatusCode },
            log
          );
          return;
        }

        await Swal.fire({
          title: successTitle || "Workflow finished",
          text: successText || undefined,
          theme: "dark",
        });
      } catch (error) {
        await this.handleDockerError(error, log);
      } finally {
        if (started) {
          this.finishRun(log, startTime);
        }
        endRun();
      }
    },

    finishRun(log, startTime) {
      if (log) {
        try { log.end(); } catch (err) { console.debug("log.end failed:", err && err.message); }
      }
      this.$store.commit("addWorkingDir", "/input");
      this.$store.commit("resetRunInfo");
      this.$store.commit("setStopRequested", false);
      if (startTime) {
        console.log(`Total execution time: ${this.toMinsAndSecs(Date.now() - startTime)}`);
      }
    },

    buildPremadeSteps(workflowName) {
      const workflow = this.$store.state[workflowName] || [];
      return workflow
        .filter((step) => step.selected === true || step.selected === "always")
        .map((step) => ({
          serviceName: step.serviceName,
          parseLog: true,
          afterStep: (runResult) => this.applyStepLog(runResult.stdout),
          buildSpec: async () => {
            const dockerProps = await this.getDockerProps(step, workflowName);
            let scriptName = step.scriptName;
            if (typeof scriptName === "object") {
              scriptName = scriptName[this.$store.state.data.dada2mode];
            }
            return {
              imageName: step.imageName,
              containerName: dockerProps.name,
              command: ["bash", "-c", `bash /scripts/${scriptName}`],
              env: dockerProps.Env,
              binds: dockerProps.HostConfig.Binds,
              workingDir: dockerProps.WorkingDir,
            };
          },
        }));
    },

    buildQuickToolSteps() {
      return this.selectedSteps.map((entry, i) => {
        const selectedStep = this.findSelectedService(i);
        return {
          serviceName: selectedStep.serviceName,
          buildSpec: async () => {
            const dockerProps = await this.getDockerProps(selectedStep);
            return {
              imageName: selectedStep.imageName,
              containerName: dockerProps.name,
              command: ["bash", "-c", `bash /scripts/${selectedStep.scriptName}`],
              env: dockerProps.Env,
              binds: dockerProps.HostConfig.Binds,
              workingDir: dockerProps.WorkingDir,
            };
          },
        };
      });
    },

    buildOptimOTUSteps() {
      return [
        {
          serviceName: "optimotu",
          beforeStart: async () => {
            await this.$store.dispatch("generateOptimOTUYamlConfig");
          },
          buildSpec: () => ({
            imageName: OPTIMOTU_IMAGE,
            containerName: "optimotu",
            command: ["bash", "/scripts/run_optimotu_dev.sh"],
            env: [
              "R_ENABLE_JIT=0",
              "R_COMPILE_PKGS=0",
              "R_DISABLE_BYTECODE=1",
              "R_KEEP_PKG_SOURCE=yes",
              "LANG=C.UTF-8",
              "LC_ALL=C.UTF-8",
              "LC_CTYPE=C.UTF-8",
              `HOST_OS=${this.$store.state.systemSpecs.os}`,
              `HOST_ARCH=${this.$store.state.systemSpecs.architecture}`,
              `rawFilesDir=${path.basename(this.$store.state.inputDir)}`,
              "R_CLI_NUM_COLORS=0",
              "R_CLI_NO_COLORS=true",
              "NO_COLOR=1",
            ],
            binds: this.getOptimOTUBinds(),
          }),
        },
      ];
    },

    buildFunBarONTSteps() {
      return [
        {
          serviceName: "funbaront",
          errorFromLogs: true,
          beforeStart: async () => {
            await this.$store.dispatch("generateFunBarONTConfig");
          },
          buildSpec: () => ({
            imageName: "pipecraft/funbaront:1-pc1.2.0",
            containerName: "funbaront",
            command: ["/bin/bash", "-c", "bash /scripts/submodules/FunBarONT_Pipeline.sh"],
            env: [
              `HOST_OS=${this.$store.state.systemSpecs.os}`,
              `HOST_ARCH=${this.$store.state.systemSpecs.architecture}`,
              `rawFilesDir=${path.basename(this.$store.state.inputDir)}`,
            ],
            binds: this.getFunBarONTBinds(),
          }),
        },
      ];
    },

    buildNextITSSteps() {
      return [
        {
          serviceName: "Step_1",
          errorFromLogs: true,
          sanitizeChunk: (chunk) => this.sanitizeNextITSLog(chunk),
          beforeStart: async () => {
            await this.$store.dispatch("clearContainerConflicts", "Step_2");
          },
          buildSpec: () => {
            const step = cloneDeep(this.$store.state.NextITS[0]);
            step.scriptName = "NextITS_Pipeline.sh";
            step.Inputs = step.Inputs.concat(this.$store.state.NextITS[1].Inputs);
            step.extraInputs = step.extraInputs.concat(
              this.$store.state.NextITS[1].extraInputs
            );
            const props = this.createParamsFile(step);
            return {
              imageName: "pipecraft/nextits:1.1.0-pc1.2.0",
              containerName: "Step_1",
              command: ["bash", "-c", "bash /scripts/NextITS_Pipeline.sh"],
              env: props.Env,
              binds: props.HostConfig.Binds,
              workingDir: props.WorkingDir,
            };
          },
        },
      ];
    },

    async getDockerProps(step, workflowName) {
      const Hostname = step.serviceName.replaceAll(" ", "_");
      const WorkingDir = this.$store.state.workingDir;
      const envVariables = this.createCustomVariableObj(
        step,
        workflowName || this.$route.params.workflowName
      );
      const Binds = this.getBinds_c(step, this.$store.state.inputDir);
      return {
        Tty: false,
        WorkingDir: WorkingDir,
        name: Hostname,
        platform: "linux/amd64",
        Volumes: {},
        HostConfig: applyEngineHostConfig({
          Binds: Binds,
          Memory: this.$store.state.dockerInfo.MemTotal,
          NanoCpus: Math.round(Number(this.$store.state.dockerInfo.NCPU) * 1e9)
        }),
        Env: [...envVariables],
      };
    },

    applyStepLog(stdout) {
      const newWorkingDir = this.getVariableFromLog(stdout, "workingDir");
      const newDataInfo = {
        fileFormat: this.getVariableFromLog(stdout, "fileFormat"),
        output_fasta: this.getVariableFromLog(stdout, "output_fasta"),
        output_feature_table: this.getVariableFromLog(
          stdout,
          "output_feature_table"
        ),
      };
      // Keep data.readType as the workdir choice. Merge/assemble logs
      // print readType=single_end; applying that mid-run would hide the
      // merge step and rewrite PE/SE script names for every workflow.
      this.$store.commit("addInputInfo", {
        fileFormat: newDataInfo.fileFormat || this.$store.state.data.fileFormat,
        readType: this.$store.state.data.readType,
        output_fasta: newDataInfo.output_fasta,
        output_feature_table: newDataInfo.output_feature_table,
      });
      if (newWorkingDir) {
        this.$store.commit("addWorkingDir", newWorkingDir);
      }
    },

    getVariableFromLog(log, varName) {
      try {
        var re = new RegExp(`(${varName}=.*)`, "g");
        const matches = log.match(re);

        if (!matches || matches.length === 0) {
          console.warn(`No match found for variable: ${varName}`);
          return null;
        }

        let value = matches[0].replace('"', "").split("=")[1];
        return value || null;
      } catch (error) {
        console.error(`Error parsing ${varName} from log:`, error);
        return null;
      }
    },
    createCustomVariableObj(element, workflowName) {
      let envVariables = [];
      let nextFlowParams = {};
      let inputs = element.Inputs.concat(element.extraInputs);
      const containerPaths = containerPathsByInput(
        inputs,
        this.$store.getters.check_depends_on
      );

      if (Array.isArray(element.extraEnvFromServices)) {
        const resolvedName =
          workflowName || this.$route.params.workflowName;
        const workflow = this.$store.state[resolvedName];
        if (Array.isArray(workflow)) {
          element.extraEnvFromServices.forEach((otherName) => {
            const other = workflow.find((s) => s.serviceName === otherName);
            if (other) {
              inputs = inputs.concat(
                other.Inputs || [],
                other.extraInputs || []
              );
            }
          });
        }
      }

      inputs.forEach((input) => {
        let varObj = {};
        const containerPath = containerPaths.get(input);
        if (containerPath) {
          nextFlowParams[input.name] = containerPath;
          varObj[input.name] = containerPath;
        } else if (input.type === "boolfile") {
          if (input.active === true && input.value != "undefined" && input.value != "") {
            if (Array.isArray(input.value)) {
              nextFlowParams[input.name] = input.value.join();
            } else if (input.name == "ITSx_evalue") {
              nextFlowParams[input.name] = parseFloat(input.value);
            } else {
              nextFlowParams[input.name] = input.value;
            }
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
        envVariables.push(stringify(varObj).replace(/(\r\n|\n|\r)/gm, ""));
      });
      let dataInfo = {
        cores: this.$store.state.dockerInfo.NCPU,
        memoryBytes: this.$store.state.dockerInfo.MemTotal,
        workingDir: this.$store.state.workingDir,
        fileFormat: this.$store.state.data.fileFormat,
        readType: this.$store.state.data.readType,
        debugger: this.$store.state.data.debugger,
        dada2mode: this.$store.state.data.dada2mode,
        pipeline: this.$store.state.data.pipeline,
        service: this.$store.state.data.service,
        output_fasta: this.$store.state.data.output_fasta,
        output_feature_table: this.$store.state.data.output_feature_table,
      };
      Object.entries(dataInfo).forEach(([key, value]) => {
        let varObj = {};
        varObj[key] = value;
        envVariables.push(stringify(varObj).replace(/(\r\n|\n|\r)/gm, ""));
      });
      if (element.serviceName == "Step_1") {
        const config = applyNextItsChimeraParams(nextFlowParams);
        fs.writeFileSync(getWorkflowConfigPath("NextFlowConfig.json"), JSON.stringify(config));
      }
      return envVariables;
    },
    getBinds_c(element, Input) {
      const scriptsPath = getServiceScriptsPath();
      const inputs = element.Inputs.concat(element.extraInputs);
      const isHidden = this.$store.getters.check_depends_on;
      const binds = [
        `${scriptsPath}:/scripts`,
        `${Input}:/input`,
        ...buildFileBinds(inputs, isHidden, element.scriptName),
      ];
      const dbCacheBind = prepareDbCacheBind(element, inputs, isHidden);
      if (dbCacheBind) {
        binds.push(dbCacheBind);
      }
      return binds;
    },
    getOptimOTUBinds() {
      const scriptsPath = getServiceScriptsPath();
      const runsDir = this.$store.state.inputDir;
      let binds = [
        `${slash(getWorkflowConfigPath("pipeline_options.yaml"))}:/workflow_configs/pipeline_options.yaml:ro`,
        `${scriptsPath}:/scripts`,
        `${runsDir}:/optimotu_targets/sequences`,
        `${runsDir}:/optimotu_targets/sequences/01_raw:rw`,
      ];

      this.$store.state.OptimOTU.forEach((service) => {
        const allInputs = [...(service.Inputs || []), ...(service.extraInputs || [])];
        allInputs.forEach((input) => {
          if (input.type === "boolfile" && input.active === true && input.value) {
            const correctedPath = path.dirname(slash(input.value));

            if (input.name === "custom_sample_table") {
              binds.push(`${correctedPath}:/optimotu_targets/custom_sample_tables`);
            }
            else if (input.name === "positive_control") {
              binds.push(`${correctedPath}:/optimotu_targets/positive_control`);
            }
            else if (input.name === "spike_in") {
              binds.push(`${correctedPath}:/optimotu_targets/spike_in`);
            }
          }
          if (input.name === "cluster_thresholds" &&
              input.value !== "Fungi_GSSP" &&
              input.value !== "Metazoa_MBRAVE") {

            const correctedPath = path.dirname(slash(input.value));
            binds.push(`${correctedPath}:/optimotu_targets/metadata/custom_thresholds`);
          }

          if (input.name === "model_file" &&
              input.value !== "ITS3_ITS4.cm" &&
              input.value !== "f/gITS7_ITS4.cm" &&
              input.value !== "COI.hmm") {

            const correctedPath = path.dirname(slash(input.value));
            binds.push(`${correctedPath}:/optimotu_targets/data/custom_models`);
          }

          if (input.name === "with_outgroup" &&
              input.value !== "UNITE_SHs") {

            const correctedPath = path.dirname(slash(input.value));
            binds.push(`${correctedPath}:/optimotu_targets/data/outgroup`);
          }

          if (input.name === "location" &&
              input.value !== "protaxFungi" &&
              input.value !== "protaxAnimal") {

            const correctedPath = path.dirname(slash(input.value));
            binds.push(`${correctedPath}:/optimotu_targets/protaxCustom`);
          }
        });
      });
      console.log("OptimOTU container binds:", binds);
      return binds;
    },
    getFunBarONTBinds() {
      const taxonomyConfig = this.$store.state.FunBarONT[2];
      const workDir = this.$store.state.inputDir || "";
      const databaseFile = taxonomyConfig?.Inputs?.find(i => i.name === 'database_file')?.value || "";

      if (!databaseFile) {
        throw new Error("No database file selected for FunBarONT (database_file).");
      }

      const scriptDir = getServiceScriptsPath();
      const configPath = slash(getWorkflowConfigPath("FunBarONTConfig.json"));

      return [
        `${workDir}:/Input:rw`,
        `${workDir}:/sequences:rw`,
        `${slash(databaseFile)}:/database/database.fasta:ro`,
        `${configPath}:/workflow_configs/FunBarONTConfig.json:ro`,
        `${scriptDir}:/scripts:ro`
      ];
    },
    findSelectedService(i) {
      let result;
      this.selectedSteps[i].services.forEach((input) => {
        if (input.selected === true || input.selected == "always") {
          result = input;
        }
      });
      return result;
    },
    toMinsAndSecs(millis) {
      var minutes = Math.floor(millis / 60000);
      var seconds = ((millis % 60000) / 1000).toFixed(0);
      return minutes + ":" + (seconds < 10 ? "0" : "") + seconds;
    },
    autoSaveConfig() {
      var conf = [];
      let confJson;
      if (this.$route.params.workflowName) {
        conf.push(this.$store.state[this.$route.params.workflowName]);
        conf.push(this.$route.params.workflowName);
        confJson = JSONfn.stringify(conf);
      } else {
        confJson = JSONfn.stringify(this.$store.state.selectedSteps);
      }
      fs.writeFileSync(
        `${this.$store.state.inputDir}/pipecraft2_last_run_configuration.json`,
        confJson
      );
    },
    createParamsFile(step) {
      let Hostname = step.serviceName.replaceAll(" ", "_");
      let WorkingDir = "/";
      let envVariables = this.createCustomVariableObj(step);
      let Binds = this.getBinds_c(step, this.$store.state.inputDir);
      Binds.unshift(
        `${slash(getWorkflowConfigPath("NextFlowConfig.json"))}:/workflow_configs/NextFlowConfig.json:ro`
      );
      Binds = prepareBindMounts(Binds.map(b => b.replace(/:\/input(:|$)/, ':/Input$1')));
      return {
        Tty: false,
        WorkingDir: WorkingDir,
        name: Hostname,
        platform: "linux/amd64",
        Volumes: {},
        HostConfig: applyEngineHostConfig({
          Binds: Binds,
          Memory: this.$store.state.dockerInfo.MemTotal,
          NanoCpus: Math.round(Number(this.$store.state.dockerInfo.NCPU) * 1e9)
        }),
        Env: [...envVariables],
      };
    },
    sanitizeNextITSLog(chunk) {
      const escChar = String.fromCharCode(27);
      const ansiEscapePattern = new RegExp(
        `${escChar}\\[[0-9;]*[A-Za-z]`,
        "g"
      );
      const stripControlChars = (text) => {
        let result = "";
        for (let i = 0; i < text.length; i += 1) {
          const code = text.charCodeAt(i);
          if (code === 9 || code === 10) {
            result += text[i];
          } else if (code >= 32 && code !== 127) {
            result += text[i];
          }
        }
        return result;
      };
      return stripControlChars(
        chunk
          .replace(ansiEscapePattern, "")
          .replace(/[\u2580-\u259F]/g, "")
          .replace(/\r/g, "")
      );
    },
    handleDemuxedStreams(stdoutStream, stderrStream, log, sanitizeChunk) {
      return new Promise((resolve) => {
        let stdout = '';
        let stderr = '';
        const clean = (text) => (sanitizeChunk ? sanitizeChunk(text) : text);

        const onStdout = (data) => {
          const text = clean(data.toString());
          console.log(text);
          stdout += text;
          if (log) log.write(text);
        };
        const onStderr = (data) => {
          const text = clean(data.toString());
          console.log(text);
          stderr += text;
          if (log) log.write(text);
        };

        stdoutStream.on('data', onStdout);
        stderrStream.on('data', onStderr);

        let endedStdout = false;
        let endedStderr = false;
        const tryResolve = () => {
          if (endedStdout && endedStderr) {
            resolve({ stdout, stderr });
          }
        };

        stdoutStream.on('end', () => { endedStdout = true; tryResolve(); });
        stderrStream.on('end', () => { endedStderr = true; tryResolve(); });
      });
    },

    extractPipelineError(stdout = '', stderr = '') {
      const combined = `${stdout || ''}\n${stderr || ''}`;
      const cleaned = combined
        .split(/\r?\n/)
        .filter((line) => !/Nextflow\s+\S+\s+is available - Please consider updating/i.test(line))
        .join('\n');

      const match = cleaned.match(/(ERROR ~[\s\S]*|[^\n]*input file name collision[\s\S]*|Caused by:[\s\S]*)/);
      const focused = (match ? match[0] : cleaned).trim();
      return focused || 'Unknown error';
    },

    async handleDockerError(error, log) {
      const statusCode = error?.StatusCode ?? null;

      // A user-requested stop is "stopped" whatever the exit code; see
      // classifyRunEnd. Exit codes alone no longer decide it.
      const isGracefulStop =
        classifyRunEnd({ stopRequested: this.$store.state.stopRequested, statusCode, error }) === "stopped" ||
        error?.stopped === true;

      const toReadable = (err) => {
        if (!err) return 'Unknown error';
        if (typeof err === 'string') return err;
        if (err.message && typeof err.message === 'string') return err.message;
        try { return JSON.stringify(err); } catch (_) { return String(err); }
      };

      let readable = toReadable(error);
      if (!isGracefulStop && statusCode === 137) {
        readable = `The container was killed (exit code 137), often because it ran out of memory.\n\n${readable}`;
      }

      if (isGracefulStop) {
        console.info('Docker stop detected:', readable);
      } else {
        console.error('Docker error:', readable);
      }
      if (log) {
        log.write(`Error: ${readable}\n`);
      }

      if (isGracefulStop) {
        await Swal.fire({
          title: "Workflow stopped",
          theme: "dark",
        });
        return;
      }

      let extra = '';
      try {
        const dataDir = path.dirname(this.$store.state.inputDir);
        const logPath = path.join(dataDir, 'optimotu_targets.log');
        const content = await fs.promises.readFile(logPath, 'utf8');
        const lines = content.split(/\r?\n/);
        extra = lines.slice(-50).join('\n').trim();
      } catch (_) {
        // ignore if log not available
      }

      const summary = extra && (!readable || readable === 'Unknown error')
        ? extra
        : (extra ? `${readable}\n\n--- Last log lines ---\n${extra}` : readable);

      const esc = (s) => s.replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;');

      await Swal.fire({
        title: "An error has occurred while processing your data",
        html: `<pre style="text-align:left;white-space:pre-wrap;max-height:50vh;overflow:auto">${esc(summary)}</pre>`,
        confirmButtonText: "OK",
        theme: "dark",
        width: 900
      });
    },
  },
};
</script>

<style scoped>
.v-btn {
  justify-content: center;
}

.swal-wide {
  width: 850px !important;
}

.swal2-popup {
  width: auto;
}

.bg-dark {
  background-color: #212121 !important;
}

.error-border {
  border: thin solid #E57373 !important;
  border-top: thin solid white !important;
  border-right: thin solid white !important;
  border-left: thin solid white !important;
}

.success-border {
  border-bottom: thin solid #1DE9B6 !important;
  border-top: thin solid white !important;
  border-left: thin solid white !important;
  border-right: thin solid white !important;
}
</style>
