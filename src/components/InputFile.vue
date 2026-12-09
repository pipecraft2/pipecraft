<template>
  <v-card
    light
    elevation="2"
    :disabled="
      Object.values(inputData).includes(input.disabled) ||
      $store.state.runInfo.active == true ||
      $store.getters.check_depends_on(input)
    "
  >
    <v-tooltip top>
      <template v-slot:activator="{ on }">
        <v-card-title
          v-if="$store.getters.linkify(input.tooltip) !== null"
          v-on="on"
          style="justify-content: center; padding: 10px 0px"
        >
          <a :href="$store.getters.linkify(input.tooltip)" target="_blank">{{
            displayName
          }}</a></v-card-title
        >
        <v-card-title
          v-else
          v-on="on"
          style="justify-content: center; padding: 10px 0px"
          >{{ displayName }}</v-card-title
        >
      </template>
      <span class="tooltip-text">{{ input.tooltip }}</span>
    </v-tooltip>
    <v-card-actions style="justify-content: center">
      <v-row
        ><v-col style="padding: 0" cols="8" offset="2">
          <v-tooltip right>
            <template v-slot:activator="{ on }">
              <div v-on="on">
                <v-text-field
                  disabled
                  style="
                    border-bottom-right-radius: 0;
                    border-bottom-left-radius: 0;
                  "
                  hide-details="true"
                  v-model="fileName"
                  class="centered-input"
                  background-color="transparent"
                  solo
                ></v-text-field>
              </div>
              <v-btn
                @click="fileSelect()"
                style="
                  justify-content: center;
                  max-width: 100px;
                  border-top-right-radius: 0;
                  border-top-left-radius: 0;
                "
                block
                >{{ input.btnName }}</v-btn
              >
            </template>
            <span>{{ fileName }}</span>
          </v-tooltip>
        </v-col>
      </v-row>
    </v-card-actions>
  </v-card>
</template>

<script>
import slash from "slash";
import path from "path";
import { dialog } from "@/utils/electronBridge";

export default {
  computed: {
    input() {
      if (this.$route.params.workflowName) {
        return this.$store.state[this.$route.params.workflowName][
          this.$attrs.serviceIndex
        ][this.$attrs.list][this.$attrs.inputIndex];
      } else {
        return this.$store.state.selectedSteps[this.$route.params.order]
          .services[this.$attrs.serviceIndex][this.$attrs.list][
          this.$attrs.inputIndex
        ];
      }
    },
    inputData() {
      return this.$store.state.data;
    },
    fileName() {
      var filename = path.parse(this.input.value).base;
      return filename;
    },
    displayName() {
      const name = this.input.displayName || this.input.name;
      return name.replace(/_/g, " ");
    },
  },
  methods: {
    inputUpdate(value) {
      if (this.$route.params.workflowName) {
        this.$store.commit("premadeInputUpdate", {
          workflowName: this.$route.params.workflowName,
          serviceIndex: this.$attrs.serviceIndex,
          inputIndex: this.$attrs.inputIndex,
          listName: this.$attrs.list,
          value: value,
        });
      } else {
        this.$store.commit("inputUpdate", {
          stepIndex: this.$route.params.order,
          serviceIndex: this.$attrs.serviceIndex,
          inputIndex: this.$attrs.inputIndex,
          listName: this.$attrs.list,
          value: value,
        });
      }
    },
    fileSelect() {
      dialog
        .showOpenDialog({
          title: "Select input files",
          properties: ["openFile", "multiSelections", "showHiddenFiles"],
        })
        .then((result) => {
          console.log(result);
          if (typeof result.filePaths[0] !== "undefined") {
            let correctedPath = slash(result.filePaths[0]);
            this.inputUpdate(correctedPath);
          }
        })
        .catch((err) => {
          console.log(err);
        });
    },
  },
};
</script>

<style lang="scss" scoped>
.tooltip-text {
  white-space: pre-line;
}
.v-text-field {
  ::v-deep input {
    text-align: center !important;
  }
}
.v-text-field input {
  text-align: center;
}
</style>
