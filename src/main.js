import "./utils/configureVue";
import Vue from "vue";
import App from "./App.vue";
import router from "./router";
import store from "./store";
import './assets/swal.scss';
import vuetify from "./plugins/vuetify";
import os from 'os'
import '@mdi/font/css/materialdesignicons.css';
import Docker from "dockerode";
// Fresh dockerode client each access so Docker↔Podman switches take effect.
import { getResolvedDockerodeOptions } from "./utils/containerRuntime";

Object.defineProperty(Vue.prototype, '$docker', {
  get() {
    return new Docker(getResolvedDockerodeOptions());
  }
});

// The store reads the current route params (workflowName) in getters.
router.afterEach((to) => store.commit("setRouteParams", to.params));

new Vue({
  router,
  store,
  vuetify,
  render: (h) => h(App),
  created() {
    // Gather system specs first, then start Docker/Podman monitoring.
    // fetchDockerInfo is dispatched by the monitor when the engine becomes
    // "running" (and again when opening Resource Manager), so we don't
    // race engine boot with an eager info fetch here.
    this.$store.dispatch('gatherSystemSpecs')
      .then(specs => {
        console.log('System specs gathered:', specs);
      })
      .catch(error => {
        console.error('Failed to gather system specs:', error);
      })
      .then(() => this.$store.dispatch('bootstrapContainerRuntime'))
      .catch(error => {
        if (error?.code === "DOCKER_BLOCKED_BY_PODMAN") {
          return;
        }
        console.error('Failed to start container engine:', error);
      })
      .finally(() => {
        this.$store.dispatch('startDockerStatusMonitoring');
      });
    this.$store.commit('setOsType', os.type());
    // Prevent blank screen in Electron builds
    if (this.$route.path != "/home") {
      this.$router.push("/home");
    }
  },
}).$mount("#app");
