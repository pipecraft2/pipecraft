/**
 * Docker + Podman helpers for PipeCraft.
 *
 * dockerode talks to both engines over the same Docker-compatible API.
 * This module finds the right socket/pipe, remembers the choice, and
 * fixes Windows Podman bind mounts before a container starts.
 */
import { execFile, execFileSync, spawn } from "child_process";
import fs from "fs";
import net from "net";
import os from "os";
import path from "path";
import { promisify } from "util";
import Docker from "dockerode";

const execFileAsync = promisify(execFile);

// Saved in localStorage: "docker" | "podman" | unset (ask when both are installed).
const PREFERENCE_KEY = "pipecraft.containerRuntime";
const PREFERENCES = ["docker", "podman"];
const CLI_TIMEOUT_MS = 8000;
const MACHINE_TIMEOUT_MS = 120000;
const DOCKER_READY_TIMEOUT_MS = 90000;
const REDETECT_INTERVAL_MS = 60000;
const ENGINE_START_REDETECT_MS = 10000;

// Last engine we successfully connected to (socket options, engine name, etc.)
let cachedRuntime = null;
// Last address found per engine, kept while the engine is stopped so status
// checks can ping it without re-running CLI detection (which blocks the window).
const knownRuntimes = { docker: null, podman: null };
let lastDetectionAt = null;

// Milliseconds from a monotonic clock; unaffected by system clock changes.
function monotonicNow() {
  const [seconds, nanoseconds] = process.hrtime();
  return seconds * 1000 + nanoseconds / 1e6;
}

function isPermissionDenied(error) {
  return (
    error?.code === "EACCES" ||
    /EACCES|permission denied/i.test(String(error?.message || ""))
  );
}

// Linux Docker Engine: the socket is up but this user is not allowed to use it.
function dockerPermissionError(runtime) {
  const socket = runtime?.socketPath || "/var/run/docker.sock";
  const error = new Error(
    `PipeCraft does not have permission to use Docker (${socket}). ` +
      'Add your user to the docker group with "sudo usermod -aG docker $USER", ' +
      "then log out and back in (or restart the computer)."
  );
  error.code = "DOCKER_PERMISSION_DENIED";
  return error;
}

function isLinuxDockerPermissionError(engine, error) {
  return engine === "docker" && process.platform === "linux" && isPermissionDenied(error);
}
// Background `podman system service` process, if we had to start one ourselves.
let podmanServiceChild = null;

function readRuntimePreference() {
  try {
    if (typeof localStorage !== "undefined") {
      const stored = localStorage.getItem(PREFERENCE_KEY);
      // Legacy "auto" meant "pick whatever is up" — treat as unset.
      if (stored === "auto" || stored === "" || stored == null) {
        return "";
      }
      if (PREFERENCES.includes(stored)) {
        return stored;
      }
    }
  } catch {
    // localStorage is unavailable in the Electron main process.
  }
  return "";
}

function persistRuntimePreference(preference) {
  if (preference == null || preference === "" || preference === "auto") {
    try {
      if (typeof localStorage !== "undefined") {
        localStorage.removeItem(PREFERENCE_KEY);
      }
    } catch {
      // Ignore persistence failures; in-memory preference still applies.
    }
    return "";
  }
  if (!PREFERENCES.includes(preference)) {
    throw new Error(`Unsupported container runtime preference: ${preference}`);
  }
  try {
    if (typeof localStorage !== "undefined") {
      localStorage.setItem(PREFERENCE_KEY, preference);
    }
  } catch {
    // Ignore persistence failures; in-memory preference still applies.
  }
  return preference;
}

function candidateForEngine(engine) {
  if (engine === "podman") {
    return tryResolvePodman();
  }
  if (engine === "docker") {
    return tryResolveDocker();
  }
  return null;
}

async function pingRuntime(candidate, timeout = 5000) {
  if (!candidate?.options) {
    return null;
  }
  
  const docker = new Docker({ ...candidate.options, timeout });
  const version = await docker.version();
  const engine = identifyEngineFromVersion(version) || candidate.engine;
  return { ...candidate, engine };
}

// Polls until the engine answers. Pings the known address and re-detects only
// every ENGINE_START_REDETECT_MS, since some sockets appear only after start.
async function waitForEngineReady(engine, timeoutMs, known = null) {
  const started = monotonicNow();
  let candidate = known;
  let lastDetect = known ? monotonicNow() : 0;
  let lastError = null;
  while (monotonicNow() - started < timeoutMs) {
    if (!candidate || monotonicNow() - lastDetect >= ENGINE_START_REDETECT_MS) {
      candidate = detectEngine(engine) || candidate;
      lastDetect = monotonicNow();
    }
    if (candidate) {
      try {
        return await pingRuntime(candidate);
      } catch (error) {
        if (isLinuxDockerPermissionError(engine, error)) {
          throw dockerPermissionError(candidate);
        }
        lastError = error;
      }
    }
    await sleep(1500);
  }
  const name = engineDisplayName(engine);
  const detail = lastError?.message ? ` ${lastError.message}` : "";
  throw new Error(`${name} did not become ready.${detail}`);
}

// Extra folders to search when PATH does not include Docker/Podman.
function extraBinDirs() {
  const home = os.homedir();
  const programFiles = process.env.ProgramFiles || "C:\\Program Files";
  const localAppData = process.env.LOCALAPPDATA || path.join(home, "AppData", "Local");

  if (process.platform === "win32") {
    return [
      path.join(programFiles, "Docker", "Docker", "resources", "bin"),
      path.join(programFiles, "RedHat", "Podman"),
      path.join(programFiles, "Podman"),
      path.join(localAppData, "Programs", "Podman"),
      path.join(localAppData, "podman"),
      path.join(programFiles, "Podman Desktop", "resources", "podman"),
      path.join(localAppData, "Programs", "podman-desktop", "resources", "podman"),
    ];
  }

  if (process.platform === "darwin") {
    return [
      "/opt/homebrew/bin",
      "/usr/local/bin",
      "/opt/podman/bin",
      "/usr/local/podman/bin",
      path.join(home, ".local", "bin"),
      "/Applications/Docker.app/Contents/Resources/bin",
      "/Applications/Podman Desktop.app/Contents/Resources/podman",
    ];
  }

  return ["/usr/bin", "/usr/local/bin", "/opt/podman/bin", path.join(home, ".local", "bin")];
}

// `where`/`which` blocks the window, so lookups are remembered until the next
// full detection (clearExecutableCache), which picks up new installs.
const executableCache = new Map();

function clearExecutableCache() {
  executableCache.clear();
}

function findExecutable(commandName) {
  if (executableCache.has(commandName)) {
    const cached = executableCache.get(commandName);
    if (cached === null || fs.existsSync(cached)) {
      return cached;
    }
  }
  const found = locateExecutable(commandName);
  executableCache.set(commandName, found);
  return found;
}

// Find `docker` / `podman` on PATH, then fall back to known install folders.
function locateExecutable(commandName) {
  const exe =
    process.platform === "win32" && !commandName.endsWith(".exe")
      ? `${commandName}.exe`
      : commandName;
  const whichCmd = process.platform === "win32" ? "where" : "which";

  try {
    const result = execFileSync(whichCmd, [commandName], {
      encoding: "utf8",
      windowsHide: true,
      timeout: 3000,
      stdio: ["ignore", "pipe", "pipe"],
    })
      .trim()
      .split(/\r?\n/)[0]
      .trim();
    if (result && fs.existsSync(result)) {
      return result;
    }
  } catch {
    // Fall through to known install locations. Packaged Electron apps often
    // have a stripped PATH that does not include Docker/Podman.
  }

  for (const dir of extraBinDirs()) {
    const candidate = path.join(dir, exe);
    if (fs.existsSync(candidate)) {
      return candidate;
    }
  }

  return null;
}

function runCliSync(binaryPath, args, timeout = CLI_TIMEOUT_MS) {
  return execFileSync(binaryPath, args, {
    encoding: "utf8",
    windowsHide: true,
    timeout,
    stdio: ["ignore", "pipe", "pipe"],
  }).trim();
}

async function runCli(binaryPath, args, timeout = CLI_TIMEOUT_MS) {
  const { stdout } = await execFileAsync(binaryPath, args, {
    encoding: "utf8",
    windowsHide: true,
    timeout,
  });
  return String(stdout || "").trim();
}

// Turn DOCKER_HOST / CONTAINER_HOST style URLs into dockerode options.
function parseHostToOptions(dockerHost) {
  if (!dockerHost) {
    throw new Error("Container engine returned an empty endpoint.");
  }

  if (dockerHost.startsWith("unix://")) {
    return { socketPath: dockerHost.replace("unix://", "") };
  }

  if (dockerHost.startsWith("npipe://")) {
    // Docker/Podman CLIs report Windows named pipes as npipe://..., but Node
    // expects \\.\pipe\<name>.
    // Example: npipe:////./pipe/dockerDesktopLinuxEngine -> \\.\pipe\dockerDesktopLinuxEngine
    const pipeMarker = "/pipe/";
    const idx = dockerHost.indexOf(pipeMarker);
    if (idx === -1) {
      throw new Error(`Unsupported npipe endpoint: ${dockerHost}`);
    }
    const pipeName = dockerHost.slice(idx + pipeMarker.length);
    return { socketPath: `\\\\.\\pipe\\${pipeName}` };
  }

  if (dockerHost.startsWith("tcp://") || dockerHost.startsWith("http://")) {
    const endpoint = new URL(dockerHost);
    return {
      host: endpoint.hostname,
      port: Number(endpoint.port || 2375),
      protocol: "http",
    };
  }

  if (dockerHost.startsWith("https://")) {
    const endpoint = new URL(dockerHost);
    return {
      host: endpoint.hostname,
      port: Number(endpoint.port || 2376),
      protocol: "https",
    };
  }

  if (dockerHost.startsWith("ssh://")) {
    throw new Error("SSH container endpoints are not supported. Use a local socket or named pipe.");
  }

  if (dockerHost.startsWith("\\\\.\\pipe\\") || dockerHost.startsWith("//./pipe/")) {
    return { socketPath: dockerHost.replace("//./pipe/", "\\\\.\\pipe\\") };
  }

  if (dockerHost.startsWith("/") || dockerHost.endsWith(".sock")) {
    return { socketPath: dockerHost };
  }

  throw new Error(`Unsupported container endpoint: ${dockerHost}`);
}

function pathLooksUsable(candidate) {
  if (!candidate) {
    return false;
  }
  try {
    return fs.existsSync(candidate);
  } catch {
    return false;
  }
}

function currentUid() {
  try {
    if (typeof process.getuid === "function") {
      return process.getuid();
    }
  } catch {
    return null;
  }
  return null;
}

function isRootUser() {
  return currentUid() === 0;
}

// Rootless Podman socket for the current Linux user (not /run/podman/...).
function defaultRootlessPodmanSocket() {
  const xdg = process.env.XDG_RUNTIME_DIR;
  if (xdg) {
    return path.join(xdg, "podman", "podman.sock");
  }
  const uid = currentUid();
  if (uid != null) {
    return path.join("/run/user", String(uid), "podman", "podman.sock");
  }
  return null;
}

// System-wide Podman socket (only useful when running as root).
function defaultRootfulPodmanSocket() {
  return "/run/podman/podman.sock";
}

function preferredLocalPodmanSocket(rootless) {
  if (isRootUser() || rootless === false) {
    return defaultRootfulPodmanSocket();
  }
  return defaultRootlessPodmanSocket() || defaultRootfulPodmanSocket();
}

function sleep(ms) {
  return new Promise((resolve) => setTimeout(resolve, ms));
}

function isWindowsPipe(candidate) {
  return (
    process.platform === "win32" &&
    typeof candidate === "string" &&
    candidate.includes("\\pipe\\")
  );
}

// fs.existsSync cannot see Windows named pipes (it returns false even while
// a client can connect). Probe with a short-lived connection instead.
function probePipe(pipePath, timeoutMs = 1000) {
  return new Promise((resolve) => {
    const socket = net.connect(pipePath);
    let settled = false;
    let timer = null;
    const finish = (ok) => {
      if (settled) {
        return;
      }
      settled = true;
      clearTimeout(timer);
      socket.destroy();
      resolve(ok);
    };
    timer = setTimeout(() => finish(false), timeoutMs);
    socket.once("connect", () => finish(true));
    socket.once("error", () => finish(false));
  });
}

async function waitForPath(targetPath, timeoutMs) {
  if (!targetPath) {
    return false;
  }
  const started = Date.now();
  while (Date.now() - started < timeoutMs) {
    if (isWindowsPipe(targetPath)) {
      if (await probePipe(targetPath)) {
        return true;
      }
    } else if (pathLooksUsable(targetPath)) {
      return true;
    }
    await sleep(200);
  }
  if (isWindowsPipe(targetPath)) {
    return probePipe(targetPath);
  }
  return pathLooksUsable(targetPath);
}

function cliErrorText(error) {
  return String(error?.stderr || error?.message || error || "");
}

function isMachineRunning(machine) {
  return (
    machine?.Running === true ||
    machine?.Running === "true" ||
    String(machine?.LastUp || "").toLowerCase().includes("currently running")
  );
}

function isMachineStarting(machine) {
  return machine?.Starting === true || machine?.Starting === "true";
}

function windowsMachinePipe(machineName) {
  return `\\\\.\\pipe\\${machineName || "podman-machine-default"}`;
}

function collectSocketsUnder(dir, fileName = "podman.sock") {
  const found = [];
  if (!dir || !fs.existsSync(dir)) {
    return found;
  }

  try {
    const sockAtRoot = path.join(dir, fileName);
    if (fs.existsSync(sockAtRoot)) {
      found.push(sockAtRoot);
    }

    const entries = fs.readdirSync(dir, { withFileTypes: true });
    for (const entry of entries) {
      if (!entry.isDirectory()) {
        continue;
      }
      const nested = path.join(dir, entry.name, fileName);
      if (fs.existsSync(nested)) {
        found.push(nested);
      }
    }
  } catch {
    return found;
  }

  return found;
}

function uniquePaths(candidates) {
  return [...new Set(candidates.filter(Boolean))];
}

function firstUsablePath(candidates, fallback) {
  const existing = uniquePaths(candidates).find((candidate) => pathLooksUsable(candidate));
  return existing || fallback || null;
}

// Possible Docker sockets / Windows named pipes to try, in priority order.
function dockerSocketCandidates(preferredSocketPath) {
  const home = os.homedir();
  const candidates = [];

  if (preferredSocketPath) {
    candidates.push(preferredSocketPath);
  }

  candidates.push("/var/run/docker.sock");
  candidates.push("/run/docker.sock");
  candidates.push(path.join(home, ".docker", "run", "docker.sock"));
  candidates.push(path.join(home, ".docker", "desktop", "docker.sock"));
  candidates.push(path.join(home, ".colima", "default", "docker.sock"));
  candidates.push(path.join(home, ".colima", "docker.sock"));

  if (process.platform === "win32") {
    candidates.push("\\\\.\\pipe\\dockerDesktopLinuxEngine");
    candidates.push("\\\\.\\pipe\\docker_engine");
    candidates.push("\\\\.\\pipe\\docker_engine_linux");
  }

  return uniquePaths(candidates);
}

// Possible Podman sockets / pipes. Prefer rootless; only probe rootful as root.
function podmanSocketCandidates(preferredSocketPath) {
  const home = os.homedir();
  const candidates = [];

  if (preferredSocketPath) {
    candidates.push(preferredSocketPath);
  }

  const rootlessSocket = defaultRootlessPodmanSocket();
  if (rootlessSocket) {
    candidates.push(rootlessSocket);
  }

  // Rootful socket is not the default for a normal user session.
  if (isRootUser()) {
    candidates.push(defaultRootfulPodmanSocket());
    candidates.push("/var/run/podman/podman.sock");
  }

  candidates.push(path.join(home, ".local", "share", "containers", "podman", "machine", "podman.sock"));
  candidates.push(path.join(home, ".config", "containers", "podman", "machine", "podman.sock"));

  const machineRoots = [
    path.join(home, ".local", "share", "containers", "podman", "machine"),
    path.join(home, ".config", "containers", "podman", "machine"),
    path.join(home, "Library", "Application Support", "containers", "podman", "machine"),
  ];
  for (const root of machineRoots) {
    candidates.push(...collectSocketsUnder(root));
    candidates.push(...collectSocketsUnder(path.join(root, "qemu")));
    candidates.push(...collectSocketsUnder(path.join(root, "applehv")));
    candidates.push(...collectSocketsUnder(path.join(root, "libkrun")));
    candidates.push(...collectSocketsUnder(path.join(root, "wsl")));
    candidates.push(...collectSocketsUnder(path.join(root, "hyperv")));
  }

  if (process.platform === "win32") {
    candidates.push("\\\\.\\pipe\\podman-machine-default");
    candidates.push("\\\\.\\pipe\\podman");
  }

  return uniquePaths(candidates);
}

// Honor env overrides: Podman prefers CONTAINER_HOST, Docker uses DOCKER_HOST.
function optionsFromEnv(engine) {
  const envHost =
    engine === "podman"
      ? process.env.CONTAINER_HOST || process.env.DOCKER_HOST
      : process.env.DOCKER_HOST;
  if (!envHost) {
    return null;
  }
  try {
    return parseHostToOptions(envHost);
  } catch {
    return null;
  }
}

// Ask the Docker CLI which context/socket is currently active.
function resolveDockerOptionsFromCli(dockerBin) {
  const contextName = runCliSync(dockerBin, ["context", "show"]);
  if (!contextName) {
    throw new Error("No active Docker context found.");
  }

  const dockerHost = runCliSync(dockerBin, [
    "context",
    "inspect",
    contextName,
    "--format",
    '{{ (index .Endpoints "docker").Host }}',
  ]);

  return parseHostToOptions(dockerHost);
}

function parseJsonSafe(raw) {
  if (!raw) {
    return null;
  }
  try {
    return JSON.parse(raw);
  } catch {
    return null;
  }
}

function isRootlessFromPodmanInfo(info) {
  if (!info || typeof info !== "object") {
    return false;
  }
  if (info.host && typeof info.host.security === "object") {
    return Boolean(info.host.security.rootless);
  }
  return false;
}

function readPodmanInfo(podmanBin) {
  try {
    return parseJsonSafe(runCliSync(podmanBin, ["info", "--format", "json"]));
  } catch {
    return null;
  }
}

// Read the API socket path from `podman info` (most reliable source).
function remoteSocketFromInfo(info) {
  const remote = info?.host?.remoteSocket;
  if (!remote || !remote.path) {
    return { path: null, exists: false };
  }

  let socketPath = null;
  try {
    socketPath = parseHostToOptions(remote.path).socketPath || null;
  } catch {
    socketPath = remote.path.startsWith("/") ? remote.path : null;
  }

  if (!socketPath) {
    return { path: null, exists: false };
  }

  if (process.platform === "win32" && socketPath.includes("\\pipe\\")) {
    return { path: socketPath, exists: remote.exists !== false };
  }

  return {
    path: socketPath,
    exists: pathLooksUsable(socketPath),
  };
}

// Resolve Podman API endpoint: info → machine pipe/socket → system connection.
function resolvePodmanOptionsFromCli(podmanBin) {
  const info = readPodmanInfo(podmanBin);
  const remote = remoteSocketFromInfo(info);
  const rootless = isRootlessFromPodmanInfo(info) || !isRootUser();

  if (remote.path && remote.exists) {
    return {
      options: { socketPath: remote.path },
      rootless,
    };
  }

  // Windows/macOS: Podman runs inside a VM; the host talks over a pipe/socket.
  try {
    const machines = parseJsonSafe(runCliSync(podmanBin, ["machine", "inspect"]));
    const machine = Array.isArray(machines) ? machines[0] : machines;
    const pipePath = machine?.ConnectionInfo?.PodmanPipe?.Path;
    const socketPath = machine?.ConnectionInfo?.PodmanSocket?.Path;
    if (process.platform === "win32" && pipePath) {
      return { options: parseHostToOptions(pipePath), rootless: false, info };
    }
    if (socketPath && pathLooksUsable(socketPath.replace(/^unix:\/\//, ""))) {
      return { options: parseHostToOptions(socketPath), rootless: false, info };
    }
  } catch {
    // machine inspect is only available when a VM-backed install is present.
  }

  try {
    const connections = parseJsonSafe(
      runCliSync(podmanBin, ["system", "connection", "list", "--format", "json"])
    );
    const list = Array.isArray(connections) ? connections : [];
    const selected = list.find((item) => item.Default) || list[0];
    if (selected?.URI) {
      const options = parseHostToOptions(selected.URI);
      if (options.host || pathLooksUsable(options.socketPath)) {
        return { options, rootless, info };
      }
    }
  } catch {
    // Older Podman builds may not support system connection list.
  }

  return {
    options: null,
    rootless,
    intendedSocket: remote.path || preferredLocalPodmanSocket(rootless),
    socketMissing: true,
    info,
  };
}

// Normalize a found engine into one object the rest of the app can store/use.
function describeRuntime(engine, options, extra = {}) {
  const socketPath = options?.socketPath || "";
  const rootless =
    extra.rootless === true ||
    (engine === "podman" &&
      process.platform === "linux" &&
      (socketPath.includes(`${path.sep}run${path.sep}user${path.sep}`) ||
        socketPath.includes("/run/user/")));

  return {
    engine,
    options,
    socketPath,
    rootless,
    binaryPath: extra.binaryPath || null,
    detected: Boolean(options && (options.socketPath || options.host)),
  };
}

// Locate Docker without starting anything. Returns null if not found.
function tryResolveDocker() {
  const dockerBin = findExecutable("docker");
  const envOptions = optionsFromEnv("docker");

  let options = envOptions;
  if (!options && dockerBin) {
    try {
      options = resolveDockerOptionsFromCli(dockerBin);
    } catch (error) {
      if (error?.code !== "ENOENT") {
        // Context inspect can fail while Docker Desktop is still booting.
        options = null;
      }
    }
  }

  const preferred = options?.socketPath;
  const socketPath = firstUsablePath(dockerSocketCandidates(preferred), preferred);
  if (socketPath) {
    return describeRuntime("docker", { ...(options || {}), socketPath }, { binaryPath: dockerBin });
  }
  if (options?.host) {
    return describeRuntime("docker", options, { binaryPath: dockerBin });
  }
  if (dockerBin && process.platform === "win32") {
    return describeRuntime(
      "docker",
      { socketPath: "\\\\.\\pipe\\dockerDesktopLinuxEngine" },
      { binaryPath: dockerBin }
    );
  }
  if (dockerBin) {
    return describeRuntime("docker", { socketPath: "/var/run/docker.sock" }, { binaryPath: dockerBin });
  }
  return null;
}

// Locate Podman without starting the machine/socket. Returns null if not found.
function tryResolvePodman() {
  const podmanBin = findExecutable("podman");
  const envOptions = optionsFromEnv("podman");
  if (envOptions?.host) {
    return withPodmanMachineMeta(
      describeRuntime("podman", envOptions, { binaryPath: podmanBin, rootless: false }),
      podmanBin
    );
  }
  if (envOptions?.socketPath && pathLooksUsable(envOptions.socketPath)) {
    return withPodmanMachineMeta(
      describeRuntime("podman", envOptions, { binaryPath: podmanBin, rootless: !isRootUser() }),
      podmanBin
    );
  }

  let cliResult = { options: null, rootless: !isRootUser() };
  if (podmanBin) {
    try {
      cliResult = resolvePodmanOptionsFromCli(podmanBin);
    } catch {
      cliResult = { options: null, rootless: !isRootUser() };
    }
  }

  const preferred = cliResult.options?.socketPath;
  const socketPath = firstUsablePath(podmanSocketCandidates(preferred), null);
  if (socketPath) {
    return withPodmanMachineMeta(
      describeRuntime(
        "podman",
        { ...(cliResult.options || {}), socketPath },
        { binaryPath: podmanBin, rootless: cliResult.rootless }
      ),
      podmanBin
    );
  }
  if (cliResult.options?.host) {
    return withPodmanMachineMeta(
      describeRuntime("podman", cliResult.options, {
        binaryPath: podmanBin,
        rootless: cliResult.rootless,
      }),
      podmanBin
    );
  }
  if (
    cliResult.options?.socketPath &&
    process.platform === "win32" &&
    cliResult.options.socketPath.includes("\\pipe\\")
  ) {
    return withPodmanMachineMeta(
      describeRuntime("podman", cliResult.options, {
        binaryPath: podmanBin,
        rootless: false,
      }),
      podmanBin
    );
  }
  return null;
}

function findPodmanBinary() {
  return findExecutable("podman");
}

// Linux: start the podman.socket systemd unit so the API socket appears.
async function startPodmanSocketUnit(rootless) {
  const systemctl = findExecutable("systemctl");
  if (!systemctl) {
    return;
  }
  try {
    if (rootless && !isRootUser()) {
      await runCli(systemctl, ["--user", "start", "podman.socket"], 5000);
      return;
    }
    await runCli(systemctl, ["start", "podman.socket"], 5000);
  } catch {
    // Unit may not be installed (macOS, or distros without the socket unit).
  }
}

// Last resort: run Podman's own HTTP API server on the expected socket path.
function startPodmanSystemService(podmanBin, socketPath) {
  if (!podmanBin || !socketPath) {
    return;
  }
  if (podmanServiceChild && !podmanServiceChild.killed) {
    return;
  }
  try {
    fs.mkdirSync(path.dirname(socketPath), { recursive: true });
  } catch {
    // Directory may already exist or be created by podman itself.
  }
  const uri = socketPath.startsWith("unix://") ? socketPath : `unix://${socketPath}`;
  podmanServiceChild = spawn(podmanBin, ["system", "service", "--time=0", uri], {
    detached: true,
    stdio: "ignore",
    windowsHide: true,
  });
  podmanServiceChild.unref();
}

async function startPodmanMachine(podmanBin, nameArgs) {
  try {
    await runCli(podmanBin, ["machine", "start", ...nameArgs], MACHINE_TIMEOUT_MS);
    return "started";
  } catch (error) {
    if (/already running/i.test(cliErrorText(error))) {
      return "already-running";
    }
    throw error;
  }
}

async function stopPodmanMachine(podmanBin, nameArgs) {
  try {
    await runCli(podmanBin, ["machine", "stop", ...nameArgs], MACHINE_TIMEOUT_MS);
  } catch (error) {
    const message = cliErrorText(error);
    if (/not running|already stopped|does not exist/i.test(message)) {
      return;
    }
    if (process.platform !== "win32") {
      throw error;
    }
    const distro = nameArgs[0] || "podman-machine-default";
    await runCli("wsl.exe", ["--terminate", distro], CLI_TIMEOUT_MS);
  }
}

// WSL can stay "running" after win-sshproxy exits. `machine start` then
// no-ops ("already running") and Docker clients get connect ENOENT because
// the named pipe was never bound. Stop and start so API forwarding comes back.
async function ensureWindowsPodmanPipe(podmanBin, nameArgs, pipePath, machine) {
  const pipeUp = await probePipe(pipePath);
  if (pipeUp && isMachineRunning(machine) && !isMachineStarting(machine)) {
    return true;
  }

  const started = await startPodmanMachine(podmanBin, nameArgs);
  if (await waitForPath(pipePath, 15000)) {
    return true;
  }

  if (started === "already-running" || isMachineRunning(machine) || isMachineStarting(machine)) {
    await stopPodmanMachine(podmanBin, nameArgs);
    await startPodmanMachine(podmanBin, nameArgs);
  }
  return waitForPath(pipePath, 30000);
}

// Windows/macOS: start the Podman VM if it exists but is stopped.
async function ensurePodmanMachineRunning(podmanBin) {
  try {
    const listRaw = await runCli(podmanBin, ["machine", "list", "--format", "json"], CLI_TIMEOUT_MS);
    const machines = parseMachineList(listRaw);
    if (!machines.length) {
      return false;
    }
    const machineName = defaultMachineName(machines);
    const machine =
      machines.find((item) => item.Name === machineName) || machines[0];
    const nameArgs = machineName ? [machineName] : [];

    if (process.platform === "win32") {
      return ensureWindowsPodmanPipe(
        podmanBin,
        nameArgs,
        windowsMachinePipe(machineName),
        machine
      );
    }

    if (!isMachineRunning(machine) || isMachineStarting(machine)) {
      await startPodmanMachine(podmanBin, nameArgs);
    }
    const after = tryResolvePodman();
    if (after?.socketPath) {
      await waitForPath(after.socketPath, 20000);
    }
    return true;
  } catch (error) {
    console.warn("ensurePodmanMachineRunning failed:", error?.message || error);
    return false;
  }
}

function dockerDesktopWindowsExe() {
  const programFiles = process.env.ProgramFiles || "C:\\Program Files";
  const candidates = [
    path.join(programFiles, "Docker", "Docker", "Docker Desktop.exe"),
    "C:\\Program Files\\Docker\\Docker\\Docker Desktop.exe",
  ];
  return candidates.find((candidate) => pathLooksUsable(candidate)) || null;
}

function spawnDetached(command, args = []) {
  const child = spawn(command, args, {
    detached: true,
    stdio: "ignore",
    windowsHide: true,
  });
  child.unref();
}

const WINDOWS_DOCKER_ENGINE_PIPE = "\\\\.\\pipe\\docker_engine";

// Podman on Windows also listens on the Docker engine pipe. Docker Desktop
// 4.85 then panics in startDockerAPIProxy and shows "backend exited before
// becoming ready". https://github.com/docker/desktop-feedback/issues/578
async function podmanOwnsDockerEnginePipe() {
  if (process.platform !== "win32") {
    return false;
  }
  if (!(await probePipe(WINDOWS_DOCKER_ENGINE_PIPE, 800))) {
    return false;
  }
  try {
    const docker = new Docker({
      socketPath: WINDOWS_DOCKER_ENGINE_PIPE,
      timeout: 4000,
    });
    const version = await docker.version();
    return identifyEngineFromVersion(version) === "podman";
  } catch {
    return false;
  }
}

const DOCKER_BLOCKED_BY_PODMAN = "DOCKER_BLOCKED_BY_PODMAN";

function dockerBlockedByPodmanError() {
  const error = new Error(
    "Podman is still using \\\\.\\pipe\\docker_engine, so Docker Desktop was not started. " +
      'Stop the Podman machine with "podman machine stop", then retry Docker. ' +
      "Or choose Podman, which can keep running."
  );
  error.code = DOCKER_BLOCKED_BY_PODMAN;
  return error;
}

async function podmanMachineTarget() {
  const podmanBin = findPodmanBinary();
  if (!podmanBin) {
    return null;
  }
  try {
    const listRaw = await runCli(podmanBin, ["machine", "list", "--format", "json"], CLI_TIMEOUT_MS);
    const machineName = defaultMachineName(parseMachineList(listRaw));
    return { podmanBin, nameArgs: machineName ? [machineName] : [] };
  } catch {
    return { podmanBin, nameArgs: [] };
  }
}

// Docker Desktop 4.85 panics if it binds this pipe while Podman still holds it.
// Stop the machine, let the pipe go, start Docker, then start Podman again.
async function pausePodmanHoldingDockerPipe() {
  if (!(await podmanOwnsDockerEnginePipe())) {
    return null;
  }
  const target = await podmanMachineTarget();
  if (!target) {
    throw dockerBlockedByPodmanError();
  }
  await stopPodmanMachine(target.podmanBin, target.nameArgs);
  const started = monotonicNow();
  while (monotonicNow() - started < 20000) {
    if (!(await podmanOwnsDockerEnginePipe())) {
      return target;
    }
    await sleep(500);
  }
  if (await podmanOwnsDockerEnginePipe()) {
    throw dockerBlockedByPodmanError();
  }
  return target;
}

function resumePodmanMachine(target) {
  if (!target?.podmanBin) {
    return;
  }
  startPodmanMachine(target.podmanBin, target.nameArgs).catch((error) => {
    console.warn(
      "Docker Desktop is running, but Podman did not start again:",
      error?.message || error
    );
  });
}

// Start Docker Desktop (Win/mac) or the Docker unit (Linux). Does not wait for the API.
async function startDockerEngine() {
  if (process.platform === "win32") {
    const exe = dockerDesktopWindowsExe();
    if (!exe) {
      throw new Error(
        "Docker Desktop was not found. Install Docker Desktop or start the Docker engine, then retry."
      );
    }
    spawnDetached(exe);
    return;
  }

  if (process.platform === "darwin") {
    await runCli("open", ["--background", "-a", "Docker"], 15000);
    return;
  }

  const systemctl = findExecutable("systemctl");
  if (systemctl) {
    const attempts = [
      ["--user", "start", "docker-desktop"],
      ["--user", "start", "docker.socket"],
      ["start", "docker.socket"],
      ["start", "docker"],
    ];
    for (const args of attempts) {
      try {
        await runCli(systemctl, args, 8000);
        return;
      } catch {
        // Try the next unit name.
      }
    }
  }

  throw new Error(
    "Could not start Docker. Start the Docker engine or Docker Desktop, then retry."
  );
}

async function ensureDockerRuntime(known = null) {
  const already = known || detectEngine("docker");
  if (already) {
    try {
      return await pingRuntime(already);
    } catch (error) {
      // Permission denied means the engine is up; starting it again cannot help.
      if (isLinuxDockerPermissionError("docker", error)) {
        throw dockerPermissionError(already);
      }
      // Installed but not running — try to start it.
    }
  }

  const pausedPodman = await pausePodmanHoldingDockerPipe();
  try {
    await startDockerEngine();
    if (process.platform === "win32") {
      await waitForPath("\\\\.\\pipe\\dockerDesktopLinuxEngine", 30000);
    }
    const runtime = await waitForEngineReady("docker", DOCKER_READY_TIMEOUT_MS, already);
    if (pausedPodman) {
      resumePodmanMachine(pausedPodman);
    }
    return runtime;
  } catch (error) {
    if (pausedPodman) {
      resumePodmanMachine(pausedPodman);
    }
    throw error;
  }
}

// Make Podman usable: start machine (Win/mac) or socket/service (Linux) if needed.
async function ensurePodmanRuntime(known = null) {
  const podmanBin = known?.binaryPath || findPodmanBinary();
  if (!podmanBin) {
    return null;
  }

  const already = known || detectEngine("podman");
  if (already) {
    try {
      return await pingRuntime(already);
    } catch {
      // Stale TCP/pipe or stopped machine — start it below.
    }
  }

  if (process.platform === "darwin" || process.platform === "win32") {
    const started = await ensurePodmanMachineRunning(podmanBin);
    try {
      return await waitForEngineReady("podman", MACHINE_TIMEOUT_MS);
    } catch (error) {
      const detail = error?.message ? ` ${error.message}` : "";
      throw new Error(
        started
          ? `Podman machine started but the API is not ready.${detail}`
          : `Could not start the Podman machine. Start Podman Desktop or run "podman machine start", then retry.${detail}`
      );
    }
  }

  const info = readPodmanInfo(podmanBin);
  const remote = remoteSocketFromInfo(info);
  const rootless = isRootlessFromPodmanInfo(info) || !isRootUser();
  const rootfulSockets = new Set([defaultRootfulPodmanSocket(), "/var/run/podman/podman.sock"]);
  let socketPath = remote.path;
  if (rootless && rootfulSockets.has(socketPath)) {
    socketPath = preferredLocalPodmanSocket(true);
  }
  socketPath = socketPath || preferredLocalPodmanSocket(rootless);

  if (pathLooksUsable(socketPath)) {
    try {
      return await waitForEngineReady("podman", 15000);
    } catch {
      return withPodmanMachineMeta(
        describeRuntime("podman", { socketPath }, { binaryPath: podmanBin, rootless }),
        podmanBin
      );
    }
  }

  await startPodmanSocketUnit(rootless);
  if (await waitForPath(socketPath, 4000)) {
    try {
      return await waitForEngineReady("podman", 15000);
    } catch {
      return withPodmanMachineMeta(
        describeRuntime("podman", { socketPath }, { binaryPath: podmanBin, rootless }),
        podmanBin
      );
    }
  }

  startPodmanSystemService(podmanBin, socketPath);
  if (await waitForPath(socketPath, 8000)) {
    try {
      return await waitForEngineReady("podman", 15000);
    } catch {
      return withPodmanMachineMeta(
        describeRuntime("podman", { socketPath }, { binaryPath: podmanBin, rootless }),
        podmanBin
      );
    }
  }

  try {
    return await waitForEngineReady("podman", 15000);
  } catch {
    return tryResolvePodman();
  }
}

// Runs the CLI-based lookup for one engine. Blocks the window (~0.2–0.5 s).
function detectEngine(engine) {
  const runtime = candidateForEngine(engine);
  knownRuntimes[engine] = runtime;
  lastDetectionAt = monotonicNow();
  return runtime;
}

// Runs the lookup for both engines once and summarizes what is installed.
function detectRuntimes() {
  clearExecutableCache();
  const docker = detectEngine("docker");
  const podman = detectEngine("podman");
  return { docker, podman, available: summarizeRuntimes(docker, podman) };
}

function getKnownRuntime(engine) {
  return knownRuntimes[engine] || null;
}

function detectionIsStale() {
  return lastDetectionAt === null || monotonicNow() - lastDetectionAt >= REDETECT_INTERVAL_MS;
}

// "Is Docker / Podman installed?" summary for the UI, from detection results.
// tryResolveDocker() returns a result whenever the docker CLI exists, so a
// null docker result means Docker is not installed.
function summarizeRuntimes(docker, podman) {
  const podmanBin = podman?.binaryPath || findPodmanBinary();
  return {
    docker: {
      detected: Boolean(docker),
      socketPath: docker?.socketPath || "",
      binaryPath: docker?.binaryPath || null,
    },
    podman: {
      detected: Boolean(podmanBin),
      socketPath: podman?.socketPath || "",
      binaryPath: podmanBin,
      rootless: Boolean(podman?.rootless || (podmanBin && !isRootUser())),
    },
  };
}

// Candidates for a chosen engine. Unset preference returns none — do not guess.
function listRuntimeCandidates(preference = readRuntimePreference()) {
  if (preference === "docker") {
    const docker = tryResolveDocker();
    return docker ? [docker] : [];
  }
  if (preference === "podman") {
    const podman = tryResolvePodman();
    return podman ? [podman] : [];
  }
  return [];
}

// Sync pick of the preferred/available engine (used by $docker getter).
function resolveContainerRuntimeSync(forceRefresh = false) {
  if (!forceRefresh && cachedRuntime) {
    return cachedRuntime;
  }

  const preference = readRuntimePreference();
  const candidates = listRuntimeCandidates(preference);
  if (candidates.length === 0) {
    const wanted =
      preference === "podman" ? "Podman" : preference === "docker" ? "Docker" : "Docker or Podman";
    throw new Error(`${wanted} is not installed or its socket could not be located.`);
  }

  cachedRuntime = candidates[0];
  return cachedRuntime;
}

function setCachedRuntime(runtime) {
  cachedRuntime = runtime || null;
  if (runtime?.engine) {
    knownRuntimes[runtime.engine] = runtime;
  }
}

function clearRuntimeCache() {
  cachedRuntime = null;
}

function setRuntimePreference(preference) {
  persistRuntimePreference(preference);
  clearRuntimeCache();
  return preference;
}

function getCachedRuntime() {
  return cachedRuntime;
}

function getDockerodeOptionsFromContextSync() {
  return getResolvedDockerodeOptions();
}

// Options object for `new Docker(...)`. Only the engine we connected to —
// never dockerode's default socket, which is usually Docker even when the
// UI is waiting on a Podman choice.
function getResolvedDockerodeOptions() {
  if (cachedRuntime?.options) {
    return cachedRuntime.options;
  }
  throw new Error(
    "No container engine is connected. Choose Docker or Podman in Resource Manager."
  );
}

// Podman's /version response usually contains "podman"; Docker's does not.
function identifyEngineFromVersion(versionInfo) {
  const blob = JSON.stringify(versionInfo || {}).toLowerCase();
  if (blob.includes("podman")) {
    return "podman";
  }
  return "docker";
}

// True when the last ":..." part of a bind is options (ro/rw/Z), not a path.
function lastSegmentIsMountOptions(segment) {
  if (!segment) {
    return false;
  }
  if (segment.startsWith("/") || segment.startsWith("\\")) {
    return false;
  }
  // SELinux relabel flags are a single letter; must not be treated as a drive letter.
  if (/^[zZ]$/.test(segment)) {
    return true;
  }
  // Reject other single letters (e.g. stray Windows drive-letter fragments).
  if (/^[A-Za-z]$/.test(segment)) {
    return false;
  }
  return /^(ro|rw|z|Z)(,|$)/.test(segment) || segment.includes(",");
}

// Split "host:container[:opts]" safely — Windows drives use "C:" too.
function parseBindSpec(bind) {
  if (!bind || typeof bind !== "string") {
    return null;
  }
  const windowsHost = bind.match(/^([A-Za-z]:[\\/][^:]*):(.*)$/);
  let host;
  let remainder;
  if (windowsHost) {
    host = windowsHost[1];
    remainder = windowsHost[2];
  } else {
    const idx = bind.indexOf(":");
    if (idx === -1) {
      return null;
    }
    host = bind.slice(0, idx);
    remainder = bind.slice(idx + 1);
  }

  const optionSep = remainder.lastIndexOf(":");
  if (optionSep > 0 && lastSegmentIsMountOptions(remainder.slice(optionSep + 1))) {
    return {
      host,
      container: remainder.slice(0, optionSep),
      options: remainder.slice(optionSep + 1),
    };
  }
  return { host, container: remainder, options: "" };
}

function formatBindSpec({ host, container, options }) {
  if (!host || !container) {
    return null;
  }
  return options ? `${host}:${container}:${options}` : `${host}:${container}`;
}

// C:\Users\... → /mnt/c/Users/... (how Podman's Windows VM sees the host disk).
function windowsPathToWslMount(hostPath) {
  const normalized = String(hostPath || "").replace(/\\/g, "/");
  const match = normalized.match(/^([A-Za-z]):\/(.*)$/);
  if (!match) {
    return normalized;
  }
  return `/mnt/${match[1].toLowerCase()}/${match[2]}`;
}

// Rewrite Windows host paths for Podman: use machine mounts if known, else /mnt/<drive>/.
function rewriteHostPathForPodman(hostPath, runtime) {
  if (process.platform !== "win32") {
    return String(hostPath || "").replace(/\\/g, "/");
  }
  const normalized = String(hostPath || "").replace(/\\/g, "/");
  const mounts = Array.isArray(runtime?.machineMounts) ? runtime.machineMounts : [];
  for (const mount of mounts) {
    const source = String(mount.Source || mount.source || "").replace(/\\/g, "/");
    const destination = mount.Destination || mount.destination || mount.Target || mount.target;
    if (!source || !destination) {
      continue;
    }
    if (normalized.toLowerCase().startsWith(source.toLowerCase())) {
      const suffix = normalized.slice(source.length);
      return `${destination}${suffix}`.replace(/\\/g, "/");
    }
  }
  return windowsPathToWslMount(normalized);
}

// Read VM type + shared folders from `podman machine inspect` (Win/mac only).
function inspectPodmanMachine(podmanBin) {
  if (!podmanBin || (process.platform !== "win32" && process.platform !== "darwin")) {
    return { vmType: "", mounts: [] };
  }
  try {
    const machines = parseJsonSafe(runCliSync(podmanBin, ["machine", "inspect"]));
    const machine = Array.isArray(machines) ? machines[0] : machines;
    if (!machine) {
      return { vmType: "", mounts: [] };
    }
    return {
      vmType: String(machine.VMType || machine.Provider || "").toLowerCase(),
      mounts: Array.isArray(machine.Mounts) ? machine.Mounts : [],
    };
  } catch {
    return { vmType: "", mounts: [] };
  }
}

function withPodmanMachineMeta(runtime, podmanBin) {
  if (!runtime) {
    return runtime;
  }
  const meta = inspectPodmanMachine(podmanBin);
  return {
    ...runtime,
    vmType: meta.vmType || runtime.vmType || "",
    machineMounts: meta.mounts.length ? meta.mounts : runtime.machineMounts || [],
  };
}

// Append a mount option like :Z without duplicating it.
function appendBindOption(bind, option) {
  if (!bind) {
    return bind;
  }
  const optionPattern = new RegExp(`(^|,)${option}(,|$)`);
  const lastColon = bind.lastIndexOf(":");
  if (lastColon === -1) {
    return `${bind}:${option}`;
  }
  const lastPart = bind.slice(lastColon + 1);
  if (lastSegmentIsMountOptions(lastPart)) {
    if (optionPattern.test(lastPart) || /(^|,)z(,|$)/i.test(lastPart)) {
      return bind;
    }
    return `${bind},${option}`;
  }
  return `${bind}:${option}`;
}

/**
 * Final pass on HostConfig.Binds before create/run:
 * - Windows Podman: rewrite C:\... → /mnt/c/...
 * - Linux Podman: add :Z for SELinux
 */
function prepareBindMounts(binds) {
  if (!Array.isArray(binds)) {
    return binds;
  }
  const runtime = cachedRuntime || {};
  return binds.map((bind) => {
    const parsed = parseBindSpec(bind);
    if (!parsed) {
      return bind;
    }
    let { host, container, options } = parsed;
    if (runtime.engine === "podman" && process.platform === "win32") {
      host = rewriteHostPathForPodman(host, runtime);
    }
    let formatted = formatBindSpec({ host, container, options }) || bind;
    if (runtime.engine === "podman" && process.platform === "linux") {
      formatted = appendBindOption(formatted, "Z");
    }
    return formatted;
  });
}

// Podman 5/6 on WSL uses netavark+nftables. Very old WSL kernels (before
// 2.7.5) cannot apply that ruleset. Do not disable networking by default —
// taxonomy and some pipelines need outbound access. Opt in with
// PIPECRAFT_PODMAN_NETWORK_NONE=1 or localStorage pipecraft.podmanWindowsNetworkNone=1.
function applyEngineHostConfig(hostConfig = {}) {
  const runtime = cachedRuntime || {};
  if (
    runtime.engine === "podman" &&
    process.platform === "win32" &&
    !hostConfig.NetworkMode &&
    shouldDisableWindowsPodmanNetwork()
  ) {
    return { ...hostConfig, NetworkMode: "none" };
  }
  return hostConfig;
}

function shouldDisableWindowsPodmanNetwork() {
  if (process.env.PIPECRAFT_PODMAN_NETWORK_NONE === "1") {
    return true;
  }
  try {
    if (typeof localStorage !== "undefined") {
      const stored = localStorage.getItem("pipecraft.podmanWindowsNetworkNone");
      return stored === "1" || stored === "true";
    }
  } catch {
    // Renderer-only storage; ignore in Node/main.
  }
  return false;
}

/**
 * Which user the container process should run as.
 *
 * Podman must run as 0:0:
 * - rootless: container UID 0 maps to the host user, so bind-mount writes are
 *   owned by you. Using hostUid:hostGid (e.g. 1000:1000) maps through the
 *   subordinate range and locks files as 100xxx on the host.
 * - rootful / Win / mac: 0:0 is writable; scripts chown via HOST_UID when needed.
 *
 * Docker normally runs as hostUid:hostGid so bind-mount outputs are already
 * owned by the user. Pass { asRoot: true } for images that must write into
 * root-owned paths inside the image (e.g. OptimOTU → /optimotu_targets). Those
 * scripts must chown bind mounts via HOST_UID afterward.
 *
 * Also honor the saved preference when cachedRuntime is briefly unset so we
 * never fall through to hostUid:hostGid under Podman by accident.
 */
function getContainerUser(hostUid, hostGid, options = {}) {
  const runtime = cachedRuntime || null;
  const engine = runtime?.engine || readRuntimePreference();
  if (engine === "podman" || options.asRoot) {
    return "0:0";
  }
  if (hostUid == null || hostGid == null) {
    return undefined;
  }
  return `${hostUid}:${hostGid}`;
}

/**
 * After a rootless Podman run, reclaim bind-mount files that were written as a
 * subordinate UID (lock icon in the file manager). Inside `podman unshare`,
 * UID 0 is the host user — chown to 0:0 remaps ownership back to you.
 * No-op for Docker / rootful / non-Linux / missing paths.
 */
async function reclaimBindMountOwnership(hostPaths) {
  if (process.platform === "win32") {
    return;
  }

  let runtime = cachedRuntime;
  let engine = runtime?.engine || readRuntimePreference();
  if (!runtime && engine !== "docker") {
    runtime = tryResolvePodman();
    if (runtime) {
      engine = "podman";
    }
  }
  if (engine !== "podman") {
    return;
  }
  if (runtime && runtime.rootless === false) {
    return;
  }

  const paths = [...new Set((hostPaths || []).filter(Boolean))].filter((p) => {
    try {
      return fs.existsSync(p);
    } catch {
      return false;
    }
  });
  if (!paths.length) {
    return;
  }

  const podmanBin = runtime?.binaryPath || findExecutable("podman");
  if (!podmanBin) {
    return;
  }

  try {
    await runCli(podmanBin, ["unshare", "chown", "-R", "0:0", ...paths], CLI_TIMEOUT_MS * 4);
  } catch (error) {
    console.warn(
      "Could not reclaim bind-mount ownership via podman unshare:",
      error?.message || error
    );
  }
}

/** Host paths from dockerode-style "host:container[:opts]" bind specs. */
// Host paths of writable binds; read-only mounts cannot gain foreign-owned files.
function hostPathsFromBinds(binds) {
  if (!Array.isArray(binds)) {
    return [];
  }
  return binds
    .map((bind) => {
      const parsed = parseBindSpec(bind);
      if (!parsed || parsed.options.split(",").includes("ro")) {
        return null;
      }
      return parsed.host;
    })
    .filter(Boolean);
}

function engineDisplayName(engine) {
  if (engine === "podman") {
    return "Podman";
  }
  if (engine === "docker") {
    return "Docker";
  }
  return "container engine";
}

function parseMachineList(raw) {
  const parsed = parseJsonSafe(raw);
  if (Array.isArray(parsed)) {
    return parsed;
  }
  if (parsed && Array.isArray(parsed.list)) {
    return parsed.list;
  }
  return [];
}

function defaultMachineName(machines) {
  if (!machines.length) {
    return "";
  }
  const selected =
    machines.find((machine) => machine.Default || machine.Default === "true") ||
    machines.find((machine) => machine.Running || machine.Running === "true") ||
    machines[0];
  return selected?.Name || "";
}

async function getPodmanBinary() {
  const cached = cachedRuntime?.engine === "podman" ? cachedRuntime.binaryPath : null;
  return cached || findExecutable("podman");
}

// Win/mac Resource Manager: apply CPU/RAM then restart the machine.
// On Windows, Podman uses WSL — `podman machine set --cpus/--memory` is not
// supported there. Resources are global for all WSL2 distros via ~/.wslconfig.
async function applyPodmanMachineResources({ cpus, memoryMiB }) {
  const podmanBin = await getPodmanBinary();
  if (!podmanBin) {
    throw new Error("Podman CLI is not installed or not available in PATH.");
  }

  const listRaw = await runCli(podmanBin, ["machine", "list", "--format", "json"], CLI_TIMEOUT_MS);
  const machineName = defaultMachineName(parseMachineList(listRaw));
  const nameArgs = machineName ? [machineName] : [];

  try {
    await runCli(podmanBin, ["machine", "stop", ...nameArgs], MACHINE_TIMEOUT_MS);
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
      await runCli("wsl.exe", ["--shutdown"], CLI_TIMEOUT_MS);
    } catch (error) {
      const message = String(error?.stderr || error?.message || "");
      if (!/no running distributions|there are no distributions/i.test(message)) {
        throw error;
      }
    }
    await new Promise((resolve) => setTimeout(resolve, 8000));
  } else {
    // QEMU-backed machines (typical on some Linux/mac setups) support per-VM limits.
    await runCli(
      podmanBin,
      ["machine", "set", "--cpus", String(cpus), "--memory", String(memoryMiB), ...nameArgs],
      CLI_TIMEOUT_MS
    );
  }

  await runCli(podmanBin, ["machine", "start", ...nameArgs], MACHINE_TIMEOUT_MS);
  clearRuntimeCache();
  return {
    machineName: machineName || "default",
    appliedVia: process.platform === "win32" ? "wslconfig" : "podman-machine-set",
  };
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

export {
  PREFERENCES,
  appendBindOption,
  applyEngineHostConfig,
  applyPodmanMachineResources,
  clearRuntimeCache,
  detectEngine,
  detectionIsStale,
  detectRuntimes,
  DOCKER_BLOCKED_BY_PODMAN,
  engineDisplayName,
  ensureDockerRuntime,
  ensurePodmanRuntime,
  dockerDesktopWindowsExe,
  findExecutable,
  getCachedRuntime,
  getContainerUser,
  getDockerodeOptionsFromContextSync,
  getKnownRuntime,
  getResolvedDockerodeOptions,
  hostPathsFromBinds,
  identifyEngineFromVersion,
  listRuntimeCandidates,
  parseHostToOptions,
  pingRuntime,
  persistRuntimePreference,
  prepareBindMounts,
  readRuntimePreference,
  reclaimBindMountOwnership,
  resolveContainerRuntimeSync,
  setCachedRuntime,
  setRuntimePreference,
  writeWslResourceConfig,
};
