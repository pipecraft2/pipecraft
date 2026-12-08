import Vue from "vue";
import App from "./App.vue";
import router from "./router";
import store from "./store";
import './assets/swal.scss';
import vuetify from "./plugins/vuetify";
import { sync } from "vuex-router-sync";
import os from 'os'
import '@mdi/font/css/materialdesignicons.css';
// Fresh dockerode client each access so Docker↔Podman switches take effect.
const { getDocker } = require("./utils/containerRuntime");

Object.defineProperty(Vue.prototype, '$docker', {
  get() {
    return getDocker();
  }
});

sync(store, router);
Vue.config.productionTip = false;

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
