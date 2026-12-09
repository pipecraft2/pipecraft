/**
 * IPC handlers that replace @electron/remote. Registered once from background.js.
 */
import { app, BrowserWindow, clipboard, dialog, ipcMain, shell } from "electron";
import log from "electron-log/main";

const ALLOWED_EXTERNAL = /^(https?|mailto):/i;

function senderWindow(event) {
  return BrowserWindow.fromWebContents(event.sender) || undefined;
}

export function registerIpcHandlers() {
  ipcMain.handle("dialog:open", (event, options) =>
    dialog.showOpenDialog(senderWindow(event), options || {})
  );
  ipcMain.handle("dialog:save", (event, options) =>
    dialog.showSaveDialog(senderWindow(event), options || {})
  );

  ipcMain.handle("shell:openExternal", (_event, url) => {
    if (typeof url !== "string" || !ALLOWED_EXTERNAL.test(url)) {
      log.warn("Blocked openExternal for", url);
      return false;
    }
    return shell.openExternal(url).then(() => true);
  });
  ipcMain.handle("shell:openPath", (_event, p) => shell.openPath(String(p)));

  ipcMain.on("app:getVersionSync", (event) => {
    event.returnValue = app.getVersion();
  });
  ipcMain.on("app:getPathSync", (event, name) => {
    try {
      event.returnValue = app.getPath(name);
    } catch (err) {
      log.error("app.getPath failed for", name, err);
      event.returnValue = null;
    }
  });
  ipcMain.on("app:isPackagedSync", (event) => {
    event.returnValue = app.isPackaged;
  });

  ipcMain.handle("clipboard:writeText", (_event, text) => {
    clipboard.writeText(String(text));
  });

  registerPtyHandlers();
}

// Every shell started for Expert mode; killed when the app quits.
const ptys = new Map();

/** Kill all Expert mode shells (called on before-quit / will-quit). */
export function killAllPtys() {
  for (const proc of ptys.values()) {
    try {
      proc.kill();
    } catch {
      // already gone
    }
  }
  ptys.clear();
}

/** Expert mode terminal: node-pty runs in the main process, xterm.js in the renderer. */
function registerPtyHandlers() {
  let nextId = 1;

  ipcMain.handle("pty:spawn", (event, opts = {}) => {
    // Loaded lazily so a missing/broken native addon only breaks Expert mode.
    const pty = require("@homebridge/node-pty-prebuilt-multiarch");
    const shellCmd = process.platform === "win32" ? "powershell.exe" : process.env.SHELL || "bash";
    const proc = pty.spawn(shellCmd, [], {
      name: "xterm-color",
      cols: opts.cols || 80,
      rows: opts.rows || 35,
      cwd: opts.cwd || app.getPath("home"),
      env: process.env,
    });
    const id = nextId++;
    ptys.set(id, proc);
    const wc = event.sender;
    proc.onData((data) => {
      if (!wc.isDestroyed()) wc.send(`pty:data:${id}`, data);
    });
    proc.onExit(({ exitCode }) => {
      ptys.delete(id);
      if (!wc.isDestroyed()) wc.send(`pty:exit:${id}`, exitCode);
    });
    wc.once("destroyed", () => {
      if (ptys.has(id)) {
        proc.kill();
        ptys.delete(id);
      }
    });
    return id;
  });
  ipcMain.on("pty:write", (_e, id, data) => ptys.get(id)?.write(data));
  ipcMain.on("pty:resize", (_e, id, cols, rows) => {
    const p = ptys.get(id);
    if (p) p.resize(Math.max(cols | 0, 1), Math.max(rows | 0, 1));
  });
  ipcMain.on("pty:kill", (_e, id) => {
    const p = ptys.get(id);
    if (p) {
      p.kill();
      ptys.delete(id);
    }
  });
}
