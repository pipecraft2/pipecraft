// Download the full Palmer BioMockStds pair (SRR7109326) from ENA.
// A file is kept only when its size and md5 match the ENA record.
// A short download is deleted. The next attempt starts over.
import crypto from "crypto";
import fs from "fs";
import path from "path";
import { Readable } from "stream";
import { pipeline } from "stream/promises";

const destDir = path.join(import.meta.dirname, "data", "its2-illumina");

const files = [
  {
    name: "BioMockStds_R1.fastq.gz",
    url: "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR710/006/SRR7109326/SRR7109326_1.fastq.gz",
    bytes: 104789936,
    md5: "d0712e4aea83301b074b2dbc39cc63ed",
  },
  {
    name: "BioMockStds_R2.fastq.gz",
    url: "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR710/006/SRR7109326/SRR7109326_2.fastq.gz",
    bytes: 123327235,
    md5: "923bf66c9c51699e5a7ec8faa3fb6318",
  },
];

function md5File(file) {
  return new Promise((resolve, reject) => {
    const hash = crypto.createHash("md5");
    fs.createReadStream(file)
      .on("error", reject)
      .on("data", (chunk) => hash.update(chunk))
      .on("end", () => resolve(hash.digest("hex")));
  });
}

async function matches(file, spec) {
  if (!fs.existsSync(file) || fs.statSync(file).size !== spec.bytes) return false;
  return (await md5File(file)) === spec.md5;
}

async function downloadOnce(spec, part) {
  const response = await fetch(spec.url, { headers: { "User-Agent": "pipecraft-pipelines/1.0" } });
  if (!response.ok) {
    throw new Error(`${spec.name}: ENA responded ${response.status}`);
  }
  const hash = crypto.createHash("md5");
  let size = 0;
  const counter = new TransformStream({
    transform(chunk, controller) {
      hash.update(chunk);
      size += chunk.length;
      controller.enqueue(chunk);
    },
  });
  await pipeline(Readable.fromWeb(response.body.pipeThrough(counter)), fs.createWriteStream(part));
  if (size !== spec.bytes) {
    throw new Error(`${spec.name}: size ${size}, expected ${spec.bytes}`);
  }
  const digest = hash.digest("hex");
  if (digest !== spec.md5) {
    throw new Error(`${spec.name}: md5 ${digest}, expected ${spec.md5}`);
  }
}

export async function fetchBioMockStds() {
  fs.mkdirSync(destDir, { recursive: true });
  for (const spec of files) {
    const dest = path.join(destDir, spec.name);
    if (await matches(dest, spec)) {
      console.log(`already complete ${spec.name}`);
      continue;
    }
    fs.rmSync(dest, { force: true });
    const part = `${dest}.part`;
    let lastError = null;
    for (let attempt = 1; attempt <= 3; attempt++) {
      fs.rmSync(part, { force: true });
      console.log(`downloading ${spec.name} from ENA, attempt ${attempt}`);
      try {
        await downloadOnce(spec, part);
        fs.renameSync(part, dest);
        lastError = null;
        break;
      } catch (error) {
        lastError = error;
        fs.rmSync(part, { force: true });
        console.error(error.message);
      }
    }
    if (lastError) throw lastError;
    console.log(`OK ${spec.name}`);
  }
}

if (process.argv[1] && path.resolve(process.argv[1]) === path.resolve(import.meta.filename)) {
  fetchBioMockStds().catch((error) => {
    console.error(error.message);
    process.exit(1);
  });
}
