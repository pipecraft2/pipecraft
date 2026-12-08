// Image tags referenced from code (store steps keep their own imageName).
// Bump together with image_mapping.json when a new image is published.
const IMAGES = {
  optimotu: "pipecraft/optimotu:5.1.1",
  nextits: "pipecraft/nextits:1.1.0-pc1.2.0",
  funbaront: "pipecraft/funbaront:1-pc1.2.0",
  fastqc: "staphb/fastqc:0.11.9",
  multiqc: "ewels/multiqc:1.10",
};
const OPTIMOTU_IMAGE = IMAGES.optimotu;
// PipeCraft images are amd64-only; arm64 hosts (Apple Silicon) run them emulated.
const AMD64 = "linux/amd64";

// Full reference ("pipecraft/x" -> "docker.io/pipecraft/x:latest"). Podman
// needs it: short names depend on registries.conf and fail without a TTY.
function qualify(ref) {
  let name = String(ref);
  const first = name.split("/")[0];
  if (!name.includes("/") || !(first.includes(".") || first.includes(":") || first === "localhost")) {
    name = `docker.io/${name.includes("/") ? name : `library/${name}`}`;
  }
  const last = name.split("/").pop();
  return last.includes(":") || last.includes("@") ? name : `${name}:latest`;
}

/**
 * Pull `ref` unless the engine has it. `onProgress({ status, percent })` is
 * called while pulling. Resolves to true if it pulled.
 */
async function ensureImage(docker, ref, { platform = null, onProgress = null } = {}) {
  const name = qualify(ref);
  try {
    await docker.getImage(name).inspect();
    return false;
  } catch {
    // not present (or unreadable): pull it
  }
  const layers = new Map();
  const progress = (event) => {
    const { current, total } = event.progressDetail || {};
    if (event.status === "Downloading" && current && total) layers.set(event.id, { current, total });
    let done = 0;
    let size = 0;
    layers.forEach((layer) => { done += layer.current; size += layer.total; });
    if (onProgress) onProgress({ status: event.status, percent: size ? Math.round((done / size) * 100) : 0 });
  };
  progress({ status: "Pulling" });
  await new Promise((resolve, reject) => {
    const done = (err, stream) => {
      if (err || !stream) return reject(err || new Error(`Image '${name}' could not be pulled`));
      docker.modem.followProgress(stream, (e) => (e ? reject(e) : resolve()), progress);
    };
    docker.pull(...(platform ? [name, { platform }, done] : [name, done]));
  });
  return true;
}

module.exports = { AMD64, IMAGES, OPTIMOTU_IMAGE, ensureImage, qualify };
