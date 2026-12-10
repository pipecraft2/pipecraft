import Vue from "vue";
// vuetify-loader (webpack-only) used to register components on demand.
// Under Vite, register everything from the ESM build so only one Vue
// instance is used (the UMD dist build pulls in a second CommonJS Vue).
import Vuetify from "vuetify/lib/framework";
import * as components from "vuetify/lib/components";
import * as directives from "vuetify/lib/directives";

Vue.use(Vuetify, { components, directives });

export default new Vuetify({
  theme: {
    dark: true,
    icons: { iconfont: 'mdi' },
    themes: {
      dark: {
        primary: '#1DE9B6', // Your desired primary color
      }
    }
  }
});
