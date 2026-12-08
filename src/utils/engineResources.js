/**
 * Apply CPU/RAM to the VM an engine runs in (Windows/macOS; on Linux the
 * limits are set on each container and nothing needs restarting):
 *   Docker Desktop, macOS:   quit Docker, then settings-store.json
 *   Docker Desktop, Windows: stop Docker and shut down WSL, then ~/.wslconfig
 *   Podman machine:          `podman machine set`, or ~/.wslconfig on Windows
 * The engine is left stopped (Docker) or started (Podman); the caller then
 * activates it again, which starts Docker and waits until it answers.
 */
const fs = require("fs");
const os = require("os");
const path = require("path");
const {
  defaultMachineName,
  findExecutable,
  getCachedRuntime,
  parseMachineList,
  runCli,
} = require("./containerRuntime");

const CLI_MS = 8000;
const MACHINE_MS = 120000;
const sleep = (ms) => new Promise((resolve) => setTimeout(resolve, ms));
const ignore = () => {};

function podmanBinary() {
  const runtime = getCachedRuntime();
  return (runtime?.engine === "podman" && runtime.binaryPath) || findExecutable("podman");
}

// Win/mac Resource Manager: apply CPU/RAM then restart the machine.
// On Windows, Podman uses WSL — `podman machine set --cpus/--memory` is not
// supported there. Resources are global for all WSL2 distros via ~/.wslconfig.
async function applyPodmanMachineResources({ cpus, memoryMiB }) {
  const podmanBin = podmanBinary();
  if (!podmanBin) {
    throw new Error("Podman CLI is not installed or not available in PATH.");
  }

  const listRaw = await runCli(podmanBin, ["machine", "list", "--format", "json"], CLI_MS);
  const machineName = defaultMachineName(parseMachineList(listRaw));
  const nameArgs = machineName ? [machineName] : [];

  try {
    await runCli(podmanBin, ["machine", "stop", ...nameArgs], MACHINE_MS);
  } catch (error) {
    const message = String(error?.stderr || error?.message || "");
    if (!/not running|already stopped/i.test(message)) {
      throw error;
    }
  }

  if (process.platform === "win32") {
    writeWslResourceConfig({
      memoryGb: Math.max(1, Math.round(Number(memoryMiB) / 1024)),
      processors: Math.max(1, Number(cpus) || 1),
    });
    // WSL must fully shut down before .wslconfig is picked up.
    try {
      await runCli("wsl.exe", ["--shutdown"], CLI_MS);
    } catch (error) {
      const message = String(error?.stderr || error?.message || "");
      if (!/no running distributions|there are no distributions/i.test(message)) {
        throw error;
      }
    }
    await sleep(8000);
  } else {
    // QEMU-backed machines (typical on some Linux/mac setups) support per-VM limits.
    await runCli(
      podmanBin,
      ["machine", "set", "--cpus", String(cpus), "--memory", String(memoryMiB), ...nameArgs],
      CLI_MS
    );
  }

  await runCli(podmanBin, ["machine", "start", ...nameArgs], MACHINE_MS);
  return machineName || "default";
}

function writeWslResourceConfig({ memoryGb, processors }) {
  const wslConfigPath = path.join(os.homedir(), ".wslconfig");
  let content = "";
  if (fs.existsSync(wslConfigPath)) {
    content = fs.readFileSync(wslConfigPath, "utf8");
  }
  if (!/\[wsl2\]/i.test(content)) {
    content = content.trim().length ? `${content.trim()}\n\n[wsl2]\n` : "[wsl2]\n";
  }
  if (/^\s*memory\s*=/im.test(content)) {
    content = content.replace(/^\s*memory\s*=\s*[^\r\n]+/im, `memory=${memoryGb}GB`);
  } else {
    content = content.replace(/\[wsl2\]/i, `[wsl2]\nmemory=${memoryGb}GB`);
  }
  if (/^\s*processors\s*=/im.test(content)) {
    content = content.replace(/^\s*processors\s*=\s*[^\r\n]+/im, `processors=${processors}`);
  } else {
    content = content.replace(/\[wsl2\]/i, `[wsl2]\nprocessors=${processors}`);
  }
  fs.writeFileSync(wslConfigPath, content, "utf8");
}

// macOS Docker Desktop keeps CPU/RAM in its settings JSON (key names vary by version).
function writeDockerDesktopSettings(settingsPath, { cpus, memoryMiB }) {
  if (!settingsPath) {
    throw new Error("Docker Desktop settings file was not found.");
  }
  const settings = JSON.parse(fs.readFileSync(settingsPath, "utf8"));
  const present = (keys) => keys.filter((key) => Object.prototype.hasOwnProperty.call(settings, key));
  const cpuKeys = present(["Cpus", "cpus", "CpuCount", "cpuCount"]);
  const memKeys = present(["MemoryMiB", "memoryMiB"]);
  (cpuKeys.length ? cpuKeys : ["Cpus"]).forEach((key) => (settings[key] = cpus));
  (memKeys.length ? memKeys : ["MemoryMiB"]).forEach((key) => (settings[key] = memoryMiB));
  fs.writeFileSync(settingsPath, JSON.stringify(settings, null, 2), "utf8");
}

// Quit Docker Desktop and wait until it has exited, one step after another
// (the old quit/pkill/open ran in parallel and raced each other).
async function stopDockerDesktop() {
  if (process.platform === "darwin") {
    const running = () => runCli("pgrep", ["-f", "Docker.app/Contents"], CLI_MS).then(() => true, () => false);
    await runCli("osascript", ["-e", 'quit app "Docker"'], 30000).catch(ignore);
    for (let i = 0; i < 30 && (await running()); i++) await sleep(1000);
    await runCli("pkill", ["-f", "Docker.app/Contents"], CLI_MS).catch(ignore);
    return;
  }
  // Stop-Process exits 1 when a name is missing or access is denied; ignore it.
  await runCli(
    "powershell.exe",
    [
      "-NoProfile",
      "-NonInteractive",
      "-Command",
      "Get-Process | Where-Object { $_.ProcessName -match '^(Docker Desktop|com\\.docker\\.)' } | Stop-Process -Force -ErrorAction SilentlyContinue; exit 0",
    ],
    60000
  ).catch(ignore);
  await runCli("wsl.exe", ["--shutdown"], 60000).catch(ignore);
  await sleep(8000); // WSL must be fully stopped before it reads .wslconfig again
}

/** `{ engine, cpus, memoryMiB, dockerSettingsPath }`; returns a short summary. */
async function applyEngineResources({ engine, cpus, memoryMiB, dockerSettingsPath }) {
  if (engine === "podman") {
    const machine = await applyPodmanMachineResources({ cpus, memoryMiB });
    return `Podman machine ${machine}${process.platform === "win32" ? " (via ~/.wslconfig)" : ""}`;
  }
  if (process.platform !== "darwin" && process.platform !== "win32") {
    throw new Error("Engine resources are applied on Windows and macOS only.");
  }
  await stopDockerDesktop();
  // Written after the quit: Docker Desktop can save its own settings on exit.
  if (process.platform === "darwin") {
    writeDockerDesktopSettings(dockerSettingsPath, { cpus, memoryMiB });
  } else {
    writeWslResourceConfig({ memoryGb: Math.max(1, Math.round(memoryMiB / 1024)), processors: Math.max(1, cpus) });
  }
  return "Docker Desktop";
}

module.exports = { applyEngineResources };
