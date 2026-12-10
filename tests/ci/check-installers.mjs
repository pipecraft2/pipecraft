// Fail unless electron-out contains the release artifacts for this OS.
// Usage: node tests/ci/check-installers.mjs <windows|linux|mac>
import fs from "fs";

const osName = process.argv[2];
const version = JSON.parse(fs.readFileSync("package.json", "utf8")).version;
const files = fs.existsSync("electron-out") ? fs.readdirSync("electron-out") : [];

function fail(message) {
  console.error(message);
  console.error(files.length ? files.join("\n") : "(electron-out is empty or missing)");
  process.exit(1);
}

function one(label, predicate) {
  const hits = files.filter(predicate);
  if (hits.length !== 1) {
    fail(`Expected exactly one ${label}, found ${hits.length}: ${hits.join(", ") || "(none)"}`);
  }
  console.log(`OK ${hits[0]}`);
  return hits[0];
}

function has(name) {
  if (!files.includes(name)) fail(`Missing ${name}`);
  console.log(`OK ${name}`);
}

if (osName === "windows") {
  one(`NSIS x64 installer (pipecraft Setup ${version}.exe)`, (file) => file === `pipecraft Setup ${version}.exe`);
  has("latest.yml");
} else if (osName === "linux") {
  one("AppImage", (file) => file === `pipecraft-${version}-linux-x86_64.AppImage`);
  has("latest-linux.yml");
} else if (osName === "mac") {
  one("universal dmg", (file) => file.endsWith(".dmg") && file.includes(version) && file.includes("universal"));
  one("universal zip", (file) => file.endsWith(".zip") && file.includes(version) && file.includes("universal"));
  has("latest-mac.yml");
} else {
  fail("Usage: node tests/ci/check-installers.mjs <windows|linux|mac>");
}
