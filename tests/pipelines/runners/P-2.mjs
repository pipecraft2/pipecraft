import { runPremade } from "../premade.mjs";

export function run({ dataDir, outDir }) {
  return runPremade({
    workflow: "UNOISE_ASVs",
    dataDir,
    outDir,
    readType: "paired_end",
    fileFormat: "fastq.gz",
    requireFiles: ["BioMockStds_R1.fastq.gz", "BioMockStds_R2.fastq.gz"],
  });
}
