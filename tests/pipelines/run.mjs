// Run premade pipelines with the store's default settings.
// A pass is the containers exiting 0. Sequence counts are not compared yet.
//
//   yarn test:pipelines
//   PIPELINES=P-1,P-4 yarn test:pipelines
//   PIPELINE_WHERE=github yarn test:pipelines
//
// P-1, P-2, and P-3 download the BioMockStds pair from ENA into
// tests/pipelines/data/its2-illumina/. P-4 reads the PacBio file in the repo.
// P-5 and P-6 are listed for local runs and are skipped until they have a runner.
import fs from "fs";
import path from "path";
import { pathToFileURL } from "url";
import { fetchBioMockStds } from "./fetch-biomock.mjs";

const root = import.meta.dirname;
const where = process.env.PIPELINE_WHERE || "local";
const only = (process.env.PIPELINES || "")
  .split(",")
  .map((id) => id.trim())
  .filter(Boolean);

const { cases } = JSON.parse(fs.readFileSync(path.join(root, "cases.json"), "utf8"));

const selected = cases.filter((item) => {
  if (!item.runsOn.includes(where)) return false;
  return !only.length || only.includes(item.id);
});

if (!selected.length) {
  console.error(`No pipeline cases for PIPELINE_WHERE=${where}${only.length ? ` PIPELINES=${only.join(",")}` : ""}.`);
  process.exit(1);
}

const ready = [];
const skipped = [];
let failed = 0;

for (const item of selected) {
  const runnerPath = path.join(root, "runners", `${item.id}.mjs`);
  if (!fs.existsSync(runnerPath)) {
    const line = `${item.id} ${item.name}: no runner at tests/pipelines/runners/${item.id}.mjs`;
    if (only.length) {
      failed += 1;
      console.log(`FAIL ${line}`);
    } else {
      skipped.push(line);
    }
    continue;
  }
  ready.push({ ...item, runnerPath });
}

if (ready.some((item) => item.dataDir === "its2-illumina")) {
  await fetchBioMockStds();
}

let ran = 0;
for (const item of ready) {
  const dataDir = path.join(root, "data", item.dataDir);
  if (!fs.existsSync(dataDir)) {
    failed += 1;
    console.log(`FAIL ${item.id} missing data directory tests/pipelines/data/${item.dataDir}`);
    continue;
  }
  const outDir = path.join(root, "out", item.id);
  fs.rmSync(outDir, { recursive: true, force: true });
  fs.mkdirSync(outDir, { recursive: true });
  const runner = await import(pathToFileURL(item.runnerPath).href);
  try {
    await runner.run({ dataDir, outDir });
    ran += 1;
    console.log(`PASS ${item.id} ${item.name}`);
  } catch (error) {
    failed += 1;
    console.log(`FAIL ${item.id} ${item.name}\n${error.stack || error.message}`);
  }
}

if (skipped.length) {
  console.log("\nSkipped until a runner exists:");
  console.log(skipped.join("\n"));
}
console.log(failed ? `\n${failed} pipeline(s) failed` : `\n${ran} pipeline(s) passed`);
process.exit(failed ? 1 : 0);
