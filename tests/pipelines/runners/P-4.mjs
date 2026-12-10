import { runPremade } from "../premade.mjs";

export function run({ dataDir, outDir }) {
  return runPremade({
    workflow: "NextITS",
    dataDir,
    outDir,
    readType: "single_end",
    fileFormat: "fastq.gz",
    requireFiles: ["MOCK/PACBvs__MOCK.fastq.gz"],
  });
}
