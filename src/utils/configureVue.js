import Vue from "vue";

// Vue prints its devtools and development-mode tips on the next tick after
// this module loads. Set the flags here, before the rest of the app imports,
// so a later import error cannot skip them.
Vue.config.productionTip = false;
if (typeof window !== "undefined" && !window.__VUE_DEVTOOLS_GLOBAL_HOOK__) {
  Vue.config.devtools = false;
}
