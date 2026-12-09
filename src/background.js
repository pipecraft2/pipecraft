"use strict";

import path from "node:path";
import fs from "node:fs";
import os from "node:os";
import { execFileSync } from "node:child_process";
import { pathToFileURL } from "node:url";
import { app, protocol, BrowserWindow, dialog, ipcMain, net, session, shell } from "electron";
import log from "electron-log/main";
import { autoUpdater } from "electron-updater";
import { syncServiceScripts } from "./utils/scriptsPath";
import { registerIpcHandlers, killAllPtys } from "./main/ipc";

const isDevelopment = !app.isPackaged;
log.initialize();
autoUpdater.logger = log;
log.transports.file.level = "info";
autoUpdater.autoDownload = false;
var win;

// AppImage chrome-sandbox cannot be root+setuid on a FUSE mount, and Ubuntu
// 24.04+ often blocks the unprivileged userns fallback. Disable Chromium's
// sandbox on Linux so the app starts without ELECTRON_DISABLE_SANDBOX=1.
// Must run before app is ready.
if (process.platform === "linux") {
  app.commandLine.appendSwitch("no-sandbox");
}

const APPIMAGE_ICON_NAME = "pipecraft";

/**
 * Install XDG menu + Desktop launchers with a durable icon under ~/.local.
 * Re-runs on every AppImage start so relocating the file updates Exec=.
 * (Stock file managers still show a generic icon on the .AppImage itself.)
 */
function installAppImageDesktopIntegration() {
  if (process.platform !== "linux" || !process.env.APPIMAGE) {
    return;
  }

  const appImagePath = process.env.APPIMAGE;
  const home = os.homedir();
  const iconSrcCandidates = [
    path.join(process.resourcesPath, "src", "pipecraft-core", "icon32x32.png"),
    path.join(process.resourcesPath, "build", "icons", "icon.png"),
  ];
  const iconSrc = iconSrcCandidates.find((p) => fs.existsSync(p));
  if (!iconSrc) {
    log.warn("AppImage desktop integration: no icon found in resources");
    return;
  }

  const iconsDir = path.join(
    home,
    ".local",
    "share",
    "icons",
    "hicolor",
    "512x512",
    "apps"
  );
  const appsDir = path.join(home, ".local", "share", "applications");
  const desktopDir = path.join(home, "Desktop");
  const iconDest = path.join(iconsDir, `${APPIMAGE_ICON_NAME}.png`);

  fs.mkdirSync(iconsDir, { recursive: true });
  fs.mkdirSync(appsDir, { recursive: true });
  fs.copyFileSync(iconSrc, iconDest);

  const desktopEntry = [
    "[Desktop Entry]",
    "Type=Application",
    "Name=PipeCraft2",
    "Comment=Software for metabarcoding data analysis",
    `Exec="${appImagePath}" --no-sandbox %U`,
    `Icon=${APPIMAGE_ICON_NAME}`,
    "Terminal=false",
    "Categories=Science;Biology;Bioinformatics;",
    "StartupWMClass=pipecraft",
    "StartupNotify=true",
    "",
  ].join("\n");

  const writeLauncher = (filePath, markTrusted) => {
    fs.writeFileSync(filePath, desktopEntry, { mode: 0o755 });
    if (!markTrusted) {
      return;
    }
    try {
      execFileSync("gio", ["set", filePath, "metadata::trusted", "true"], {
        stdio: "ignore",
      });
    } catch (err) {
      log.debug("Could not mark desktop launcher trusted:", err && err.message);
    }
  };

  writeLauncher(path.join(appsDir, "pipecraft.desktop"), false);

  if (fs.existsSync(desktopDir)) {
    writeLauncher(path.join(desktopDir, "PipeCraft2.desktop"), true);
  }

  try {
    execFileSync(
      "gtk-update-icon-cache",
      ["-f", "-t", path.join(home, ".local", "share", "icons", "hicolor")],
      { stdio: "ignore" }
    );
  } catch {
    // Optional; missing cache tool is fine.
  }

  log.info("AppImage desktop integration installed (menu + Desktop shortcut)");
}

function sendToRenderer(channel, payload) {
  if (win && !win.isDestroyed()) {
    win.webContents.send(channel, payload);
  }
}

function checkForUpdates() {
  if (isDevelopment) {
    sendToRenderer("update-not-available");
    return Promise.resolve();
  }
  return autoUpdater.checkForUpdates();
}

log.info("App starting...");

autoUpdater.on("checking-for-update", () => {
  log.info("Checking for update...");
  sendToRenderer("update-checking");
});
autoUpdater.on("update-available", (info) => {
  log.info("Update available:", info && info.version);
  sendToRenderer("update-available", { version: info && info.version });
});
autoUpdater.on("update-not-available", () => {
  log.info("Update not available.");
  sendToRenderer("update-not-available");
});
autoUpdater.on("error", (err) => {
  const message = err && err.message ? err.message : String(err);
  log.error("Error in auto-updater:", message);
  sendToRenderer("update-error", message);
});
autoUpdater.on("download-progress", (progressObj) => {
  log.info("Downloading update:", progressObj.percent);
  sendToRenderer("download-progress", { percent: progressObj.percent });
});
autoUpdater.on("update-downloaded", (info) => {
  log.info("Update downloaded:", info && info.version);
  sendToRenderer("update-downloaded", { version: info && info.version });
});

// Scheme must be registered before the app is ready. Keeping app:// (instead
// of file://) keeps the renderer origin, so existing localStorage (engine
// default, skipped update version, saved UI state) survives the upgrade.
protocol.registerSchemesAsPrivileged([
  {
    scheme: "app",
    privileges: { secure: true, standard: true, supportFetchAPI: true, corsEnabled: true },
  },
]);

const RENDERER_DIR = path.join(__dirname, "..", "renderer");

/** Serves bundle/renderer over app://./ (replaces vue-cli createProtocol). */
function registerAppProtocol() {
  protocol.handle("app", (request) => {
    let rel;
    try {
      rel = decodeURIComponent(new URL(request.url).pathname).replace(/^\/+/, "") || "index.html";
    } catch {
      return new Response("Bad request", { status: 400 });
    }
    const target = path.normalize(path.join(RENDERER_DIR, rel));
    // Keep requests inside bundle/renderer. The separator stops a sibling such
    // as "renderer2" from passing a plain startsWith check.
    if (target !== RENDERER_DIR && !target.startsWith(RENDERER_DIR + path.sep)) {
      return new Response("Forbidden", { status: 403 });
    }
    return net
      .fetch(pathToFileURL(target).toString())
      .catch(() => new Response("Not found", { status: 404 }));
  });
}

async function createWindow() {
  // Create the browser window.
  win = new BrowserWindow({
    width: 1200,
    height: 700,
    minWidth: 1200,
    minHeight: 700,
    icon: `${process.resourcesPath}/src/pipecraft-core/icon32x32.png`,
    webPreferences: {
      preload: path.join(__dirname, "..", "preload", "index.js"),
      // Transitional: the renderer still uses fs/child_process/dockerode.
      // Electron 20+ sandboxes renderers by default; Node access needs sandbox off.
      nodeIntegration: true,
      contextIsolation: false,
      sandbox: false,
    },
  });
  win.removeMenu();
    // Add keyboard shortcut for DevTools
  win.webContents.on('before-input-event', (event, input) => {
    // Ctrl+Shift+I (Windows/Linux) or Cmd+Opt+I (Mac)
    if ((input.control || input.meta) && input.shift && input.key.toLowerCase() === 'i') {
      win.webContents.toggleDevTools();
    }
  })
  // "new-window" was removed in Electron 22.
  win.webContents.setWindowOpenHandler(({ url }) => {
    if (/^(https?|mailto):/i.test(url)) shell.openExternal(url);
    return { action: "deny" };
  });
  // Never navigate the app window away from the app itself.
  win.webContents.on("will-navigate", (event, url) => {
    const devUrl = process.env.VITE_DEV_SERVER_URL;
    if ((devUrl && url.startsWith(devUrl)) || url.startsWith("app://")) return;
    event.preventDefault();
    if (/^(https?|mailto):/i.test(url)) shell.openExternal(url);
  });

  if (process.env.VITE_DEV_SERVER_URL) {
    await win.loadURL(process.env.VITE_DEV_SERVER_URL);
    if (!process.env.IS_TEST) win.webContents.openDevTools();
  } else {
    win.loadURL("app://./index.html");
  }
}



// Quit when all windows are closed.
app.on("window-all-closed", () => {
  // On macOS it is common for applications and their menu bar
  // to stay active until the user quits explicitly with Cmd + Q
  if (process.platform !== "darwin") {
    app.quit();
  }
});

app.on("activate", () => {
  // On macOS it's common to re-create a window in the app when the
  // dock icon is clicked and there are no other windows open.
  if (BrowserWindow.getAllWindows().length === 0) createWindow();
});

// This method will be called when Electron has finished
// initialization and is ready to create browser windows.
// Some APIs can only be used after this event occurs.
registerIpcHandlers();

// Do not leave Expert mode shells running after the app is closed.
app.on("before-quit", killAllPtys);
app.on("will-quit", killAllPtys);

app.whenReady().then(() => {
  registerAppProtocol();
  try {
    syncServiceScripts(app.getVersion());
  } catch (error) {
    log.error("Failed to copy service scripts:", error);
    dialog.showErrorBox(
      "Script copy failed",
      "Failed to copy workflow scripts. Some workflows might not work correctly."
    );
  }
  createWindow();
  // devtools5 is a Manifest V2 Vue devtools build: Chromium 156 only partly
  // loads it (chrome.browserAction is gone), so it is opt-in now. For Vue 2
  // debugging use the standalone app: `npx @vue/devtools@6`.
  const devtoolsPath = path.join(app.getAppPath(), "devtools5");
  if (isDevelopment && process.env.PIPECRAFT_VUE_DEVTOOLS === "1" && fs.existsSync(devtoolsPath)) {
    session.defaultSession.extensions.loadExtension(devtoolsPath).catch((err) => {
      log.warn("Failed to load DevTools extension:", err);
    });
  }
  if (process.env.APPIMAGE && !process.env.VITE_DEV_SERVER_URL) {
    try {
      installAppImageDesktopIntegration();
    } catch (err) {
      log.warn("AppImage desktop integration failed:", err);
    }
  }
});

ipcMain.on("update-check", () => {
  checkForUpdates().catch((err) => {
    const message = err && err.message ? err.message : String(err);
    sendToRenderer("update-error", message);
  });
});

ipcMain.on("update-download", () => {
  autoUpdater.downloadUpdate().catch((err) => {
    const message = err && err.message ? err.message : String(err);
    sendToRenderer("update-error", message);
  });
});

ipcMain.on("update-install", () => {
  setImmediate(() => autoUpdater.quitAndInstall());
});

// Exit cleanly on request from parent process in development mode.
if (isDevelopment) {
  if (process.platform === "win32") {
    process.on("message", (data) => {
      if (data === "graceful-exit") {
        app.quit();
      }
    });
  } else {
    process.on("SIGTERM", () => {
      app.quit();
    });
  }
}
