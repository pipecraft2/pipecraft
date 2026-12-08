// Facts about the computer PipeCraft runs on, read once. Plain CommonJS.
const os = require("os");

const platform = process.platform;
const hostInfo = Object.freeze({
  platform, // "linux" | "darwin" | "win32"
  os: { win32: "windows", darwin: "mac", linux: "linux" }[platform] || "unknown", // HOST_OS for scripts
  arch: os.arch(),
  uid: typeof process.getuid === "function" ? process.getuid() : null,
  gid: typeof process.getgid === "function" ? process.getgid() : null,
  home: os.homedir(),
  cpus: os.cpus().length,
  memBytes: os.totalmem(),
});

module.exports = hostInfo;
