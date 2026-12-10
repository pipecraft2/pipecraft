// Fail if any image:tag referenced in src/ is missing on Docker Hub.
// Does not pull. Tags live in src/store/index.js and src/utils/images.js.
import fs from "fs";
import path from "path";

const root = path.resolve(import.meta.dirname, "../..");
const imageRef = /["']((?:[a-z0-9][a-z0-9._-]*\/)+[a-z0-9][a-z0-9._-]*:[A-Za-z0-9][A-Za-z0-9._-]*)["']/g;

function walk(dir, out = []) {
  for (const entry of fs.readdirSync(dir, { withFileTypes: true })) {
    if (entry.name === "node_modules" || entry.name === "pipecraft-core") continue;
    const full = path.join(dir, entry.name);
    if (entry.isDirectory()) walk(full, out);
    else if (/\.(js|vue|mjs)$/.test(entry.name)) out.push(full);
  }
  return out;
}

function codeLines(text) {
  return text.split(/\r?\n/).filter((line) => {
    const trimmed = line.trim();
    return trimmed && !trimmed.startsWith("//") && !trimmed.startsWith("*") && !trimmed.startsWith("/*");
  }).join("\n");
}

function splitRef(ref) {
  const body = ref.replace(/^docker\.io\//, "");
  const colon = body.lastIndexOf(":");
  const tag = body.slice(colon + 1);
  const name = body.slice(0, colon);
  const slash = name.lastIndexOf("/");
  const namespace = slash === -1 ? "library" : name.slice(0, slash);
  const repo = slash === -1 ? name : name.slice(slash + 1);
  return { namespace, repo, tag };
}

const refs = new Set();
for (const file of walk(path.join(root, "src"))) {
  const text = codeLines(fs.readFileSync(file, "utf8"));
  for (const match of text.matchAll(imageRef)) refs.add(match[1]);
}

if (!refs.size) {
  console.error("No image:tag references found under src/.");
  process.exit(1);
}

async function tagExists(ref) {
  const { namespace, repo, tag } = splitRef(ref);
  const url = `https://hub.docker.com/v2/repositories/${namespace}/${repo}/tags/${encodeURIComponent(tag)}`;
  for (let attempt = 1; attempt <= 3; attempt++) {
    const response = await fetch(url);
    if (response.status === 200) return true;
    if (response.status === 404) return false;
    if (attempt === 3) {
      throw new Error(`${ref}: Hub responded ${response.status}`);
    }
    await new Promise((r) => setTimeout(r, 1000 * attempt));
  }
  return false;
}

const missing = [];
for (const ref of [...refs].sort()) {
  const ok = await tagExists(ref);
  console.log(`${ok ? "OK" : "MISSING"} ${ref}`);
  if (!ok) missing.push(ref);
}

if (missing.length) {
  console.error(`\n${missing.length} image tag(s) are not on Docker Hub.`);
  process.exit(1);
}
console.log(`\n${refs.size} image tag(s) exist on Docker Hub.`);
