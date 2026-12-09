/**
 * Renderer-side access to main-process features, via the preload bridge
 * (src/preload/index.js). Drop-in for the old `@electron/remote` objects:
 * same method names, all promise-based except app.getPath/getVersion.
 */
const bridge = typeof window !== "undefined" ? window.pipecraft : undefined;

function requireBridge() {
  if (!bridge) {
    throw new Error("PipeCraft2 preload bridge is not available");
  }
  return bridge;
}

export const dialog = {
  showOpenDialog: (options) => requireBridge().dialog.showOpenDialog(options),
  showSaveDialog: (options) => requireBridge().dialog.showSaveDialog(options),
};

export const shell = {
  openExternal: (url) => requireBridge().shell.openExternal(url),
  openPath: (p) => requireBridge().shell.openPath(p),
};

export const app = {
  getVersion: () => requireBridge().app.getVersion(),
  getPath: (name) => requireBridge().app.getPath(name),
  get isPackaged() {
    return requireBridge().app.isPackaged;
  },
};

export const clipboard = {
  writeText: (text) => requireBridge().clipboard.writeText(text),
};

export const updates = {
  check: () => requireBridge().updates.check(),
  download: () => requireBridge().updates.download(),
  install: () => requireBridge().updates.install(),
  on: (channel, listener) => requireBridge().updates.on(channel, listener),
};

export const pty = {
  spawn: (opts) => requireBridge().pty.spawn(opts),
  write: (id, data) => requireBridge().pty.write(id, data),
  resize: (id, cols, rows) => requireBridge().pty.resize(id, cols, rows),
  kill: (id) => requireBridge().pty.kill(id),
  onData: (id, cb) => requireBridge().pty.onData(id, cb),
  onExit: (id, cb) => requireBridge().pty.onExit(id, cb),
};
