<template>
  <v-card
    class="mx-auto"
    max-width="90%"
    style="margin-top: 200px; background-color: grey; color: white"
  >
    <div class="row" style="padding-left: 25px; padding-top: 25px">
      <div class="column">
        <v-img class="white--text align-end" src="../assets/MultiQC_logo.png">
        </v-img>
      </div>
      <div class="column">
        <v-img class="white--text align-end" src="../assets/fastqc_logo.png">
        </v-img>
      </div>
    </div>

    <v-card-title>FastQC and MultiQC</v-card-title>
    <v-card-subtitle style="color: white" class="pb-0">
      Check out their documentation for more info
    </v-card-subtitle>
    <v-divider class="mt-1"></v-divider>

    <v-card-text class="text--primary">
      <div>
        <a style="color: white" :href="'https://multiqc.info/'" target="_blank"
          >multiqc.info</a
        >
      </div>
      <div>
        <a
          style="color: white"
          :href="'https://www.bioinformatics.babraham.ac.uk/projects/fastqc/'"
          target="_blank"
          >bioinformatics.babraham.ac.uk/projects/fastqc</a
        >
      </div>
    </v-card-text>
    <v-divider class="mt-1"></v-divider>
    <v-card-actions>
      <v-btn
        :disabled="reportLoading"
        @click="folderSelect()"
        color="primary"
        text
      >
        Select Folder
      </v-btn>
      <v-tooltip bottom :disabled="isDockerActive && folderPath != ''">
        <template v-slot:activator="{ on }">
          <div v-on="on">
            <v-btn
              :disabled="!isDockerActive || reportLoading || folderPath == ''"
              @click="fastQualityCheck()"
              color="primary"
              text
            >
              Create Report
            </v-btn>
          </div>
        </template>
        <div v-if="!isDockerActive">{{ engineNotFoundMessage }}</div>
        <div v-if="folderPath == ''">No folder selected</div>
      </v-tooltip>
      <v-tooltip right :disabled="reportReady">
        <template v-slot:activator="{ on }">
          <div v-on="on">
            <v-btn
              @click="openReport()"
              color="primary"
              text
              :disabled="!reportReady"
              :loading="reportLoading"
            >
              View Report
              <template v-slot:loader>
                <span>Loading...</span>
              </template>
            </v-btn>
          </div>
        </template>
        <div>No reports generated</div>
      </v-tooltip>
    </v-card-actions>
    <v-progress-linear
      :active="reportLoading"
      color="primary"
      indeterminate
      reverse
    ></v-progress-linear>
  </v-card>
</template>

<script>
import { mapGetters } from "vuex";
import Swal from "sweetalert2";
import { createUserLock } from "../utils/containerUser";
import { classifyRunEnd, errorText } from "../utils/containerLaunch";
import { IMAGES } from "../utils/images";

import { shell } from "@/utils/electronBridge";

export default {
  name: "fastqcANDmultiqc",
  computed: {
    ...mapGetters(["isDockerActive", "engineNotFoundMessage"]),
  },
  data() {
    return this.$store.state.Qcheck;
  },
  methods: {
    async folderSelect() {
      await this.$store.dispatch("setWorkingDir", "fastqcANDmultiqc");
    },

    async fastQualityCheck() {
      // Counts as a run: Start elsewhere is disabled and Stop reaches it.
      if (this.$store.state.workflowRunCount > 0) {
        return;
      }
      this.$store.commit("addWorkflowRun");
      this.$store.commit("setStopRequested", false);
      this.$store.state.Qcheck.reportReady = false;
      this.$store.state.Qcheck.reportLoading = true;

      const folder = this.$store.state.Qcheck.folderPath;
      const format = this.$store.state.Qcheck.fileExtension;
      // FastQC and MultiQC run as the same, probed container user.
      const userLock = createUserLock(() => this.$store.dispatch("resolveContainerUser"));
      const steps = [
        {
          title: "FastQC failed",
          imageName: IMAGES.fastqc,
          containerName: "PipeCraft_FastQC",
          workingDir: "/input",
          command: [
            "sh",
            "-c",
            "mkdir -p quality_check && fastqc --outdir quality_check *$format",
          ],
          binds: [`${folder}:/input`],
          env: [`format=${format}`],
        },
        {
          title: "MultiQC failed",
          imageName: IMAGES.multiqc,
          containerName: "PipeCraft_MultiQC",
          workingDir: "/input",
          // Omit command so the image ENTRYPOINT/CMD run as usual.
          binds: [`${folder}/quality_check:/input`],
          env: [`format=${format}`],
        },
      ];

      try {
        for (const [i, { title, ...spec }] of steps.entries()) {
          this.$store.commit("addRunInfo", [true, "Quality check", i, steps.length, spec.containerName]);
          const result = await this.$store.dispatch("runContainer", { ...spec, userLock });
          const outcome = classifyRunEnd({
            stopRequested: this.$store.state.stopRequested,
            statusCode: result.StatusCode,
          });
          if (outcome === "stopped") {
            return;
          }
          if (outcome === "error") {
            await this.showRunError(title, result);
            return;
          }
        }
        this.$store.state.Qcheck.reportReady = true;
      } catch (error) {
        if (error?.stopped || this.$store.state.stopRequested) {
          return;
        }
        console.error("FastQC/MultiQC error:", error);
        await Swal.fire({
          title: "Quality check failed",
          text: errorText(error) || "Unknown error",
          confirmButtonText: "OK",
          theme: "dark",
        });
      } finally {
        this.$store.state.Qcheck.reportLoading = false;
        this.$store.commit("resetRunInfo");
        this.$store.commit("setStopRequested", false);
        this.$store.commit("removeWorkflowRun");
      }
    },

    async showRunError(title, result) {
      const detail =
        (result.stderr && result.stderr.trim()) ||
        (result.stdout && result.stdout.trim()) ||
        `Exit code ${result.StatusCode}`;
      await Swal.fire({
        title,
        text: detail,
        confirmButtonText: "OK",
        theme: "dark",
      });
    },

    openReport() {
      shell.openExternal(
        `file://${this.$store.state.Qcheck.folderPath}/quality_check/multiqc_report.html`
      );
    },
  },
};
</script>

<style scoped>
.image-loader-container {
  display: flex;
  justify-content: center;
  align-items: center;
  height: 100%;
}

.loading-text {
  font-size: 14px;
  text-align: center;
  color: white;
  line-height: 1.2;
}

.row {
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  position: relative;
  width: 100%;
}

.column {
  flex: 0 0 auto;
  padding: 0 10px;
}

.spacer {
  flex-grow: 1;
}

.loader-column {
  padding-right: 30px; /* Add some space from the right edge */
}
</style>
