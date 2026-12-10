/**
 * Preload bridge for PipeCraft2.
 *
 * Replaces @electron/remote. Every main-process capability the renderer needs
 * (dialogs, shell, app paths, clipboard, auto-update, Expert mode terminal)
 * goes through this small, explicit IPC surface.
 *
 * Today the window still runs with contextIsolation: false (the renderer uses
 * fs/child_process/dockerode directly), so the API is set on window. Once that
 * Node code moves behind IPC too, switch to
 * contextBridge.exposeInMainWorld("pipecraft", api) and turn isolation on.
 */
const { contextBridge, ipcRenderer } = require("electron");

const on = (channel, listener) => {
  const wrapped = (_event, ...args) => listener(...args);
  ipcRenderer.on(channel, wrapped);
  return () => ipcRenderer.removeListener(channel, wrapped);
};

const api = {
  dialog: {
    showOpenDialog: (options) => ipcRenderer.invoke("dialog:open", options),
    showSaveDialog: (options) => ipcRenderer.invoke("dialog:save", options),
  },
  shell: {
    openExternal: (url) => ipcRenderer.invoke("shell:openExternal", url),
    openPath: (p) => ipcRenderer.invoke("shell:openPath", p),
  },
  app: {
    // Synchronous on purpose: scriptsPath/dbCache resolve paths synchronously.
    getVersion: () => ipcRenderer.sendSync("app:getVersionSync"),
    getPath: (name) => ipcRenderer.sendSync("app:getPathSync", name),
    // A plain boolean, like app.isPackaged in the main process.
    isPackaged: ipcRenderer.sendSync("app:isPackagedSync"),
  },
  clipboard: {
    writeText: (text) => ipcRenderer.invoke("clipboard:writeText", text),
  },
  updates: {
    check: () => ipcRenderer.send("update-check"),
    download: () => ipcRenderer.send("update-download"),
    install: () => ipcRenderer.send("update-install"),
    on,
  },
  pty: {
    spawn: (opts) => ipcRenderer.invoke("pty:spawn", opts),
    write: (id, data) => ipcRenderer.send("pty:write", id, data),
    resize: (id, cols, rows) => ipcRenderer.send("pty:resize", id, cols, rows),
    kill: (id) => ipcRenderer.send("pty:kill", id),
    onData: (id, listener) => on(`pty:data:${id}`, listener),
    onExit: (id, listener) => on(`pty:exit:${id}`, listener),
  },
};

if (process.contextIsolated) {
  contextBridge.exposeInMainWorld("pipecraft", api);
} else {
  window.pipecraft = api;
}
