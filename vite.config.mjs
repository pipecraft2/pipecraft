// Vite build for PipeCraft2: Vue 2.7 renderer + Electron main process.
// Replaces vue-cli-plugin-electron-builder (webpack 4, unmaintained since 2022).
import { defineConfig } from "vite";
import { fileURLToPath, URL } from "node:url";
import vue from "@vitejs/plugin-vue2";
import electron from "vite-plugin-electron/simple";
import pkg from "./package.json" with { type: "json" };

// Loaded with Node's require() at runtime instead of being bundled:
// native addons and packages that open sockets or spawn processes.
const runtimeDeps = Object.keys(pkg.dependencies);
const isRuntimeDep = (id) =>
  runtimeDeps.some((dep) => id === dep || id.startsWith(`${dep}/`));

// Renderer shim for node:crypto. Must not read crypto.fips (deprecated).
// Use the Electron renderer’s global require. createRequire(import.meta.url)
// fails in dev: Vite’s URL is http://localhost:8080/..., not a file path.
function cryptoRendererShim() {
  return [
    "const crypto = require(\"crypto\");",
    "export default crypto;",
    "export const createHash = crypto.createHash;",
    "export const createHmac = crypto.createHmac;",
    "export const randomBytes = crypto.randomBytes;",
    "export const randomUUID = crypto.randomUUID;",
    "",
  ].join("\n");
}

export default defineConfig({
  base: "./",
  resolve: {
    alias: { "@": fileURLToPath(new URL("./src", import.meta.url)) },
    // vue-cli resolved extensionless .vue imports; keep that working.
    extensions: [".mjs", ".js", ".json", ".vue"],
  },
  build: {
    outDir: "bundle/renderer",
    emptyOutDir: true,
    chunkSizeWarningLimit: 4000,
  },
  css: {
    preprocessorOptions: {
      // Vuetify 2's Sass predates Dart Sass 2.x; silence its deprecation noise.
      scss: { quietDeps: true, silenceDeprecations: ["import", "global-builtin", "legacy-js-api", "slash-div", "color-functions", "function-units", "if-function"] },
      sass: { quietDeps: true, silenceDeprecations: ["import", "global-builtin", "legacy-js-api", "slash-div", "color-functions", "function-units", "if-function"] },
    },
  },
  plugins: [
    vue({
      template: {
        // vuetify-loader used to rewrite <v-img src="../assets/x.png"> to an import.
        transformAssetUrls: {
          img: ["src"],
          image: ["xlink:href", "href"],
          video: ["src", "poster"],
          source: ["src"],
          "v-img": ["src", "lazy-src"],
          "v-avatar": ["image"],
        },
      },
    }),
    electron({
      main: {
        entry: "src/background.js",
        vite: {
          build: {
            outDir: "bundle/main",
            rollupOptions: { external: isRuntimeDep },
          },
        },
      },
      preload: {
        input: "src/preload/index.js",
        vite: {
          build: {
            outDir: "bundle/preload",
            rollupOptions: { output: { entryFileNames: "index.js" } },
          },
        },
      },
      // The renderer still runs with nodeIntegration (fs, child_process, dockerode).
      // This plugin turns `import fs from "fs"` etc. into runtime require() calls.
      renderer: {
        resolve: {
          dockerode: { type: "cjs" },
          // The default builtin shim reads every export, including crypto.fips,
          // which Node warns about (DEP0093). Export the module without touching
          // that getter. node:crypto is also applied to the "crypto" import.
          "node:crypto": {
            build: () => cryptoRendererShim(),
          },
        },
      },
    }),
  ],
  server: { port: 8080, strictPort: true },
});
