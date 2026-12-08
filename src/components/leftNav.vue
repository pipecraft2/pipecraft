<template>
  <v-list dense rounded>
    <v-list-item>
      <v-list-item-content>
        <v-tooltip right>
          <template v-slot:activator="{ on }">
            <div v-on="on">
              <v-btn
                v-if="$store.state.runInfo.active != true"
                style="background-color: #212121"
                block
                :style="
                  $store.state.inputDir != ''
                    ? {
                        borderBottom: 'thin #1DE9B6 solid',
                        borderTop: 'thin white solid',
                        borderLeft: 'thin white solid',
                        borderRight: 'thin white solid',
                      }
                    : {
                        borderBottom: 'thin #E57373 solid',
                        borderTop: 'thin white solid',
                        borderRight: 'thin white solid',
                        borderLeft: 'thin white solid',
                      }
                "
                @click="$store.dispatch('setWorkingDir')"
              >
                Select workDir
              </v-btn>
              <v-btn
                v-if="$store.state.runInfo.active == true"
                style="background-color: #212121"
                block
              >
                Processing...
              </v-btn>
              <v-progress-linear
                v-if="$store.state.runInfo.active == true"
                indeterminate
                color="#1DE9B6"
              ></v-progress-linear>
            </div>
          </template>
          <div v-if="this.$store.state.inputDir == ''">No files selected!</div>
          <div v-else>
            <div>{{ $store.state.inputDir }}</div>
            <div>
              {{ $store.state.data.readType }},
              {{ $store.state.data.fileFormat }}
            </div>
          </div>
        </v-tooltip>
      </v-list-item-content>
    </v-list-item>
    <v-list-item ripple>
      <v-menu tile dark left>
        <template v-slot:activator="{ on, attrs }">
          <v-list-item-content v-on="on" v-bind="attrs">
            <v-btn
              :style="
                $route.path.includes('premade')
                  ? {
                      borderBottom: 'thin #1DE9B6 solid',
                      borderTop: 'thin white solid',
                      borderLeft: 'thin white solid',
                      borderRight: 'thin white solid',
                    }
                  : {
                      borderBottom: 'thin #E57373 solid',
                      borderTop: 'thin white solid',
                      borderRight: 'thin white solid',
                      borderLeft: 'thin white solid',
                    }
              "
              block
            >
              Select pipeline
            </v-btn>
          </v-list-item-content>
        </template>
        <v-list style="padding: 0">
          <v-subheader style="height: 40px">SELECT PIPELINE</v-subheader>
          <v-divider></v-divider>
          <v-list-item
            ripple
            link
            v-for="(item, index) in $store.state.customWorkflowInfo"
            :key="index"
            @click="
              clearSelectedSteps();
              push2premade(index);
            "
          >
            <v-list-item-title>{{ index.replace("_", " ") }}</v-list-item-title>
          </v-list-item>
        </v-list>
      </v-menu>
    </v-list-item>
    <v-list-item>
      <v-list-item-content v-if="$store.state.runInfo.active == true">
        <v-btn
          block
          style="
            background-color: #212121;
            border: thin #e57373 solid;
            color: red;
          "
          :disabled="$store.state.stopRequested"
          :loading="$store.state.stopRequested"
          @click="stopWorkflow"
        >
          {{ $store.state.stopRequested ? "Stopping…" : "Stop" }}
        </v-btn>
      </v-list-item-content>
      <v-list-item-content v-else>
        <Run />
      </v-list-item-content>
    </v-list-item>
    <v-divider></v-divider>
    <SelectedRoutes />
  </v-list>
</template>

<script>
const Swal = require("sweetalert2");
const slash = require("slash");
const { dialog } = require("@electron/remote");

import Run from "./Run";
import SelectedRoutes from "./SelectedRoutes";
import { stopAndRemoveContainer } from "../utils/containerLaunch";


export default {
  name: "leftNav",
  components: { Run, SelectedRoutes },
  data() {
    return {
      loader: null,
      loading: false,
    };
  },
  watch: {
    loader() {
      const l = this.loader;
      this[l] = !this[l];

      setTimeout(() => (this[l] = false), 9000);

      this.loader = null;
    },
  },
  methods: {
    push2premade(name) {
      if (this.$route.path != `/premade/${name}`) {
        this.$router.push(`/premade/${name}`);
      }
    },
    clearSelectedSteps() {
      this.$store.state.selectedSteps = [];
    },
    async stopWorkflow() {
      if (this.$store.state.stopRequested) {
        return;
      }
      // The run loop sees this flag: whatever exit follows is "stopped" and no
      // further steps start. Cleared when the run finishes.
      this.$store.commit("setStopRequested", true);
      const containerID = this.$store.state.runInfo.containerID;
      if (!containerID) {
        return; // between steps: nothing to stop, the run loop ends the run
      }
      const container = this.$docker.getContainer(containerID);
      // SIGTERM is forwarded by the container's init; SIGKILL follows after
      // the timeout; then remove. The run's own wait() returns and its cleanup
      // handles an already-removed container. runInfo and stopRequested are
      // left for the run's finishRun: if the container is not created yet
      // (image pull, probe), the Stop button stays "Stopping…" until the run
      // has unwound, so Start cannot appear and start a second run.
      await stopAndRemoveContainer(container);
    },
    folderSelect() {
      Swal.mixin({
        input: "select",
        confirmButtonText: "Next &rarr;",
        showCancelButton: true,
        progressSteps: ["1", "2"],
      })
        .queue([
          {
            title: "Sequence files extension",
            inputOptions: {
              Uncompressed: {
                fastq: "*.fastq",
                fasta: "*.fasta",
                fq: "*.fq",
                fa: "*.fa",
                txt: "*.txt",
              },
              Compressed: {
                fastq_gz: "*.fastq.gz",
                fasta_gz: "*.fasta.gz",
                fq_gz: "*.fq.gz",
                fa_gz: "*.fa.gz",
                txt_gz: "*.txt.gz",
              },
            },
          },
          {
            title: "Sequencing read types",
            inputOptions: {
              paired_end: "paired-end",
              single_end: "single-end",
            },
          },
        ])
        .then(async (result) => {
          if (result.value) {
            this.$store.commit("addInputInfo", {
              readType: result.value[1],
              fileFormat: result.value[0].replace("_", "."),
            });
            if (result.value[1] == "single_end") {
              this.$store.commit("setDADAmode", "SINGLE_END");
            } else {
              this.$store.commit("setDADAmode", "FORWARD");
            }
            this.$store.commit("toggle_PE_SE_scripts", result.value[1]);
            dialog
              .showOpenDialog({
                title: "Select the folder containing your sequnece files",
                properties: ["openDirectory", "showHiddenFiles"],
              })
              .then((result) => {
                if (typeof result.filePaths[0] !== "undefined") {
                  var correctedPath = slash(result.filePaths[0]);
                  this.$store.commit("addInputDir", correctedPath);
                }
              })
              .catch((err) => {
                console.log(err);
              });
          }
        });
    },
  },
};
</script>

<style scoped>
.v-btn {
  justify-content: center;
}
.custom-loader {
  animation: loader 1s infinite;
  display: flex;
}
@-moz-keyframes loader {
  from {
    transform: rotate(0);
  }
  to {
    transform: rotate(360deg);
  }
}
@-webkit-keyframes loader {
  from {
    transform: rotate(0);
  }
  to {
    transform: rotate(360deg);
  }
}
@-o-keyframes loader {
  from {
    transform: rotate(0);
  }
  to {
    transform: rotate(360deg);
  }
}
@keyframes loader {
  from {
    transform: rotate(0);
  }
  to {
    transform: rotate(360deg);
  }
}
</style>
