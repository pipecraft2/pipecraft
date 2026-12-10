/**
 * electron-builder configuration (moved out of vue.config.js when
 * vue-cli-plugin-electron-builder was replaced by Vite).
 * Output goes to electron-out/.
 */
module.exports = {
  // Explicit GitHub target so CI publishes without relying on git remote metadata.
  publish: [
    {
      provider: "github",
      owner: "pipecraft2",
      repo: "pipecraft",
      // Must match GitHub: if a published release already exists for the tag,
      // electron-builder cannot publish as draft (see GH "existing type not compatible").
      releaseType: "release",
    },
  ],
  // Windows: NSIS enables electron-updater; portable builds do not support auto-update.
  win: {
    icon: "build/icon.ico",
    target: [
      {
        target: "nsis",
        arch: ["x64"],
      },
    ],
  },
  linux: {
    target: ["AppImage"],
    icon: "build/icons",
    category: "Science",
    maintainer: "PipeCraft2 Team: martin.metsoja@ut.ee, sten.anslan@ut.ee",
    vendor: "PipeCraft2",
    synopsis:
      "Bioinformatics application that implements various popular tools for metabarcoding data analyses.",
    description: "PipeCraft is a desktop application for metabarcoding data analysis.",
    // Desktop file Exec=… --no-sandbox (CLI AppImage uses afterPack wrapper)
    executableArgs: ["--no-sandbox"],
    // electron-builder 26: [Desktop Entry] keys go under desktop.entry.
    desktop: {
      entry: {
        Name: "PipeCraft2",
        Comment: "Software for metabarcoding data analysis",
        Categories: "Science;Biology;Bioinformatics",
        Terminal: false,
        Type: "Application",
        StartupNotify: true,
        StartupWMClass: "pipecraft",
      },
    },
  },
  appImage: {
    artifactName: "${productName}-${version}-linux-${arch}.AppImage",
  },
  // Remove chrome-sandbox + wrap binary so CLI AppImage starts on Ubuntu 24.04+
  afterPack: "build/afterPack.js",
  mac: {
    // Electron 38+ no longer runs on macOS 11 or older, and Electron 45 needs
    // macOS 13 (Ventura). Without this, macOS 10.x-12 users who auto-update
    // would get an app that silently fails to start; now the OS refuses cleanly.
    minimumSystemVersion: "13.0",
    // Universal build: files that are byte-identical in the x64 and arm64 apps
    // (single-arch Mach-O files, because native modules are not rebuilt per arch)
    // must be listed here, or @electron/universal refuses to merge them.
    // node-pty ships prebuilt pty.node and spawn-helper for darwin-x64 and
    // darwin-arm64. The x64 copies are matched; arm64 ones are taken from the arm64 app.
    x64ArchFiles: "**/node_modules/@homebridge/node-pty-prebuilt-multiarch/prebuilds/darwin-*/**",
    target: [
      {
        target: "dmg",
        // One universal binary + single DMG: Intel (x64) and Apple Silicon (arm64)
        // without building two separate DMGs in one job (avoids intermittent
        // GitHub runner hdiutil "Resource busy" when producing arm64 + x64 images).
        arch: ["universal"],
      },
      {
        // Required by electron-updater for macOS auto-updates: it cannot
        // update from a .dmg, only from a zipped .app bundle.
        target: "zip",
        arch: ["universal"],
      },
    ],
    icon: "build/icon.icns", 
    hardenedRuntime: true,      // Required for macOS 10.15+ (Catalina)
    gatekeeperAssess: false,    // Skip Gatekeeper assessment
    entitlements: "build/entitlements.mac.plist",        // Path to entitlements
    entitlementsInherit: "build/entitlements.mac.plist", // Child process entitlements
  },
  afterSign: "build/notarize.js",
  appx: {
    applicationId: "pipecraft",
  },
  appId: "pipecraft",
  productName: "pipecraft",
  extraResources: [
    "src/pipecraft-core/**/*",
    "!src/pipecraft-core/**/.git/**",
    "!src/pipecraft-core/**/.gitignore",
    "!src/pipecraft-core/**/.gitattributes"
  ],
  files: [
    "bundle/**/*",
    "package.json",
    "!**/node_modules/*/{CHANGELOG.md,README.md,README,readme.md,readme}",
    "!**/node_modules/*/{test,__tests__,tests,powered-test,example,examples}",
    "!**/node_modules/*.d.ts",
    "!**/node_modules/.bin",
    // node-pty ships N-API prebuilds for every platform; never package a
    // locally compiled build/ (it would be the wrong OS when cross-building).
    "!**/node_modules/@homebridge/node-pty-prebuilt-multiarch/build/**",
    // cpu-features (optional dependency of ssh2) is compiled on the build machine
    // for that machine's architecture only, so the x64 and arm64 halves of the
    // macOS universal build contain the same host-arch binary and
    // @electron/universal refuses to merge them. ssh2 loads it in a try/catch and
    // works without it (pure JS / Node crypto fallback).
    "!**/node_modules/cpu-features/**",
  ],
  // No native rebuild: all native deps are N-API prebuilds (node-pty) or
  // optional (ssh2/cpu-features). This also allows building Windows on Linux.
  npmRebuild: false,
  // Native addons must live outside app.asar to be loadable.
  asarUnpack: [
    "**/node_modules/@homebridge/node-pty-prebuilt-multiarch/**",
    "**/node_modules/ssh2/lib/protocol/crypto/build/**",
  ],
  directories: { output: "electron-out", buildResources: "build" },
      };
