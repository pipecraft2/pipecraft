import Vue from "vue";
import Vuex from "vuex";
import yaml from 'js-yaml';
import os from "os";
import fs from "fs";
import path from "path";
import { imageExists } from "dockerode-utils";
import {
  applyEngineHostConfig,
  detectEngine,
  detectionIsStale,
  detectRuntimes,
  engineDisplayName,
  engineId,
  ensureDockerRuntime,
  ensurePodmanRuntime,
  getCachedRuntime,
  getKnownRuntime,
  getDocker,
  pingRuntime,
  persistRuntimePreference,
  prepareBindMounts,
  readRuntimePreference,
  setCachedRuntime,
} from "../utils/containerRuntime";
import { getWorkflowConfigPath } from "../utils/scriptsPath";
import { ensureContainerUser } from "../utils/containerUser";
import { collectStreams, launchContainer } from "../utils/containerLaunch";
import { OPTIMOTU_IMAGE } from "../utils/images";
var _ = require("lodash");
const Swal = require("sweetalert2");
const slash = require("slash");
const { dialog } = require("@electron/remote");

// Bumped whenever an engine is activated, so a status check that started earlier
// does not overwrite the newer result when its slow ping finally returns.
let engineActivationCount = 0;
// Failed status pings in a row; one miss (a busy engine) does not drop it.
let missedPings = 0;

// Engine the session should use: explicit choice, saved default, or the only one installed.
function chosenEngine(state) {
  const { sessionEngine, preference, available } = state.containerRuntime;
  if (sessionEngine || preference) {
    return sessionEngine || preference;
  }
  if (available.docker && !available.podman) {
    return "docker";
  }
  if (available.podman && !available.docker) {
    return "podman";
  }
  return "";
}

/** Match longest supported suffix first (e.g. .fastq.gz before .fastq). */
function matchSupportedExtension(fileName, supportedExtensions) {
  const lower = fileName.toLowerCase();
  const byLongestFirst = [...supportedExtensions].sort((a, b) => b.length - a.length);
  return byLongestFirst.find((ext) => lower.endsWith(ext)) ?? null;
}

Vue.use(Vuex);

export default new Vuex.Store({
  state: {
    systemSpecs: {
      os: null,
      architecture: null,
      userId: null,
      groupId: null,
      homeDir: null,
      dockerSettings: null,
      CPU: null,
      memory: null,
    },
    SUPPORTED_EXTENSIONS: [
      '.fastq', '.fasta', '.fq', '.fa', '.txt',
      '.fastq.gz', '.fasta.gz', '.fq.gz', '.fa.gz', '.txt.gz'
    ],
    // dockerInfo: CPU/RAM chosen for workflow containers (Resource Manager);
    // follows engineCapacity (the engine's /info) until the user changes it.
    dockerInfo: { NCPU: 1, MemTotal: 1073741824 },
    engineCapacity: { NCPU: 0, MemTotal: 0 },
    resourcesChosen: false,
    dockerStatus: "",
    // Default engine (docker/podman/unset) vs what this session connected to.
    containerRuntime: {
      preference: readRuntimePreference(),
      active: "",
      sessionEngine: "",
      starting: false,
      startError: "",
      // User closed the error dialog; startError stays for status tooltips.
      startErrorDismissed: false,
      needChooser: false,
      needInstallWarning: false,
      socketPath: "",
      rootless: false,
      // Measured container user for the active engine, e.g. "1000:1000" or
      // "0:0" (see utils/containerUser.js). Informational; runs lock their own.
      containerUser: "",
      available: {
        docker: false,
        podman: false,
      },
      running: {
        docker: false,
        podman: false,
      },
    },
    OStype: "",
    Qcheck: {
      fileExtension: "",
      folderPath: "",
      reportReady: false,
      reportLoading: false,
    },
    // Set by the Stop button; the running workflow treats whatever exit
    // follows as "stopped" and starts no further steps.
    stopRequested: false,
    // Number of workflow runs that have started but not fully ended.
    workflowRunCount: 0,
    runInfo: {
      active: false,
      type: null,
      step: null,
      nrOfSteps: null,
      containerID: null,
    },
    pullLoader: {
      active: false,
    },
    workingDir: "/input",
    inputDir: "",
    data: {
      readType: "",
      fileFormat: "",
      dada2mode: "FORWARD",
      debugger: false,
      pipeline: "",
      service: "",
      output_fasta: "",
      output_feature_table: "",
    },
    selectedSteps: [],
    steps: [
      {
        stepName: "demultiplex",
        disabled: "never",
        services: [
          {
            tooltip:
              "demultiplex data to per-sample files based on specified index file. Note that for read1 and read2 will get .R1 and .R2 identifiers when demultiplexing paired-end data",
            scriptName: "demux_paired_end_data.sh",
            imageName: "pipecraft/cutadapt:5.2-pc1.2.0",
            serviceName: "demultiplex",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "no_indels",
                value: true,
                disabled: "never",
                tooltip:
                  "do not allow insertions or deletions in the index sequence",
                type: "bool",
              },
              {
                name: "min_length",
                value: 30,
                disabled: "never",
                tooltip:
                  "minimum length of the output sequence",
                type: "slide",
                min: 30,
                max: 2000,
                step: 10,
              },
            ],
            Inputs: [
              {
                name: "index_file",
                value: "undefined",
                btnName: "select fasta",
                disabled: "never",
                tooltip:
                  "select your fasta formatted indexes file for demultiplexing, where fasta headers are sample names, and sequences are sample specific index or index combination",
                type: "file",
              },
              {
                name: "index_file_example",
                value:
                  "https://pipecraft2-manual.readthedocs.io/en/latest/quicktools.html#indexes-file-example-fasta-formatted",
                disabled: "never",
                type: "link",
                tooltip: "link to PipeCraft2 manual page, index file examples",
              },
              {
                name: "index_mismatch",
                value: 0,
                disabled: "never",
                tooltip: "allowed mismatches during the index search",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "overlap",
                value: 8,
                disabled: "never",
                tooltip:
                  "number of overlap bases with the index. Recommended overlap is the max length of the index for confident sequence assignments to samples in the indexes file",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "search_window",
                value: 35,
                disabled: "never",
                tooltip:
                  "the index search window size. The default 35 means that the forward index is searched among the first 35 bp and the reverse index among the last 35 bp. This search restriction prevents random index matches in the middle of the sequence",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
            ],
          },
        ],
      },
      {
        stepName: "cut primers",
        disabled: "never",
        services: [
          {
            tooltip: "remove primers sequences from the reads",
            scriptName: "cut_primers_paired_end_reads.sh",
            imageName: "pipecraft/cutadapt:5.2-pc1.2.0",
            serviceName: "cutadapt",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "no_indels",
                value: true,
                disabled: "never",
                tooltip:
                  "do not allow insertions or deletions is primer search. Mismatches are the only type of errors accounted in the error rate parameter. ",
                type: "bool",
              },
            ],
            Inputs: [
              {
                name: "forward_primers",
                value: [],
                disabled: "never",
                tooltip: "specify forward primer (5'-3'); add up to 13 primers",
                type: "chip",
                iupac: true,
                rules: [(v) => v.length <= 13 || "TOO MANY PRIMERS"],
              },
              {
                name: "reverse_primers",
                value: [],
                disabled: "never",
                tooltip: "specify reverse primer (3'-5'); add up to 13 primers",
                type: "chip",
                iupac: true,
                rules: [(v) => v.length <= 13 || "TOO MANY PRIMERS"],
              },
              {
                name: "mismatches",
                value: 1,
                disabled: "never",
                tooltip: "allowed mismatches in the primer search",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "min_overlap",
                value: 21,
                disabled: "never",
                tooltip:
                  "number of overlap bases with the primer sequence. Partial matches are allowed, but short matches may occur by chance, leading to erroneously clipped bases. Specifying higher overlap than the length of primer sequnce will still clip the primer (e.g. primer length is 22 bp, but overlap is specified as 25 - this does not affect the identification and clipping of the primer as long as the match is in the specified mismatch error range)",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "seqs_to_keep",
                items: ["keep_all", "keep_only_linked"],
                value: "keep_all",
                disabled: "never",
                tooltip:
                  "'keep_all' keeps the sequences where at least one primer was found (fwd or rev); recommended when cutting primers from paired-end data (unassembled), where individual R1 or R2 read lenghts are shorther than the expected amplicon length. 'keep_only_linked' = keep sequences if primers are found in both ends (fwd…rev); discards the read if both primers were not found in this read; maybe useful for single-end data",
                type: "select",
              },
              {
                name: "pair_filter",
                items: ["both", "any"],
                value: "both",
                disabled: "single_end",
                tooltip:
                  "applies only for paired-end data. Option 'both' discards a read-pair when both reads do not contain a primer sequence. Option 'any' discards the read-pair when one of the reads does not contain a primer sequence",
                type: "select",
              },
            ],
          },
        ],
      },
      {
        stepName: "quality filtering",
        disabled: "never",
        services: [
          {
            tooltip: "quality filtering with vsearch",
            scriptName: "quality_filtering_paired_end_vsearch.sh",
            imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
            serviceName: "vsearch",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "max_length",
                value: null,
                disabled: "never",
                tooltip:
                  "discard sequences with more than the specified number of bases (0 or empty field = no action taken). Note that if 'trunc length' setting is specified, then 'max length' SHOULD NOT be lower than 'trunc length' (otherwise all reads are discared)",
                type: "numeric",
                rules: [
                  (v) =>
                    (v >= 0) | (v == "") ||
                    "ERROR: specify values >= 0",
                ],
              },
              {
                name: "qmin",
                value: 0,
                disabled: "never",
                tooltip:
                  "the minimum quality score accepted for FASTQ files. The default is 0, which is usual for recent Sanger/Illumina 1.8+ files. Older formats may use scores between -5 and 2",
                type: "numeric",
                rules: [(v) => v >= -5 || "ERROR: specify values >= -5"],
              },
              {
                name: "maxee_rate",
                value: null,
                disabled: "never",
                tooltip:
                  "discard sequences with more than the specified number of expected errors per base (0 or empty field = no action taken)",
                type: "numeric",
                rules: [
                  (v) =>
                    (v >= 0) | (v == "") ||
                    "ERROR: specify values >=0.001",
                ],
              },
              {
                name: "truncqual",
                value: null,
                disabled: "never",
                tooltip:
                  "tuncate sequences starting from the first base with the specified base quality score value or lower (0 or empty field = no action taken)",
                type: "numeric",
                rules: [
                  (v) =>
                    (v >= 0) | (v == "") ||
                    "ERROR: specify values >=0",
                ],
              },
              {
                name: "truncee",
                value: null,
                disabled: "never",
                tooltip:
                  "truncate sequences so that their total expected error is not higher than the specified value (0 or empty field = no action taken)",
                type: "numeric",
                rules: [
                  (v) =>
                    (v >= 0) | (v == "") ||
                    "ERROR: specify values >=0.001",
                ],
              },
              {
                name: "strip_left",
                value: 0,
                disabled: "never",
                tooltip:
                  "Default 0. The number of base pairs to remove from the start of each read",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "strip_right",
                value: 0,
                disabled: "never",
                tooltip:
                  "Default 0. The number of nucleotides to remove from the end of each read",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
            ],
            Inputs: [
              {
                name: "maxee",
                value: 1,
                disabled: "never",
                tooltip:
                  "maximum number of expected errors per sequence. Sequences with higher error rates will be discarded",
                type: "numeric",
                rules: [(v) => v >= 0.001 || "ERROR: specify values >=0.001"],
              },
              {
                name: "maxNs",
                value: 0,
                disabled: "never",
                tooltip:
                  "discard sequences with more than the specified number of Ns",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "min_length",
                value: 32,
                disabled: "never",
                tooltip:
                  "minimum length of the filtered output sequence. Note that if 'trunc length' setting is specified, then 'min length' SHOULD BE lower than 'trunc length' (otherwise all reads are discared)",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "trunc_length",
                value: null,
                disabled: "never",
                tooltip:
                  "truncate sequences to the specified length (0 or empty field = no action taken). Shorter sequences are discarded; thus if specified, check that 'min length' setting is lower than 'trunc length' ('min length' therefore has basically no effect)",
                type: "numeric",
                rules: [
                  (v) =>
                    (v >= 0) | (v == "") ||
                    "ERROR: specify values >= 0",
                ],
              },
              {
                name: "qmax",
                value: 41,
                disabled: "never",
                tooltip:
                  "specify the maximum quality score accepted when reading FASTQ files. The default is 41, which is usual for recent Sanger/Illumina 1.8+ files. For PacBio data use 93 or see what is the maximum quality score in your data via QualityCheck module",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
            ],
          },
          {
            tooltip: "quality filtering with trimmomatic",
            scriptName: "quality_filtering_paired_end_trimmomatic.sh",
            imageName: "pipecraft/trimmomatic:0.40-pc1.2.0",
            serviceName: "trimmomatic",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "leading_qual_threshold",
                value: null,
                disabled: "never",
                tooltip:
                  "quality score threshold to remove low quality bases from the beginning of the read. As long as a base has a value below this threshold the base is removed and the next base will be investigated (empty field = no action taken)",
                type: "numeric",
                rules: [
                  (v) =>
                    (v >= 1) | (v == "") ||
                    "ERROR: specify values >= 1 or leave it empty (=no action taken)",
                ],
              },
              {
                name: "trailing_qual_threshold",
                value: null,
                disabled: "never",
                tooltip:
                  "quality score threshold to remove low quality bases from the end of the read. As long as a base has a value below this threshold the base is removed and the next base will be investigated (empty field = no action taken)",
                type: "numeric",
                rules: [
                  (v) =>
                    (v >= 1) | (v == "") ||
                    "ERROR: specify values >= 1 or leave it empty (=no action taken)",
                ],
              },
              {
                name: "phred",
                items: [33, 64],
                value: 33,
                disabled: "never",
                tooltip:
                  "phred quality scored encoding. Use phred64 if working with data from older Illumina (Solexa) machines",
                type: "select",
              },
            ],
            Inputs: [
              {
                name: "window_size",
                value: 5,
                disabled: "never",
                tooltip:
                  "the number of bases to average base qualities. Starts scanning at the 5'-end of a sequence and trimms the read once the average required quality (required_qual) within the window size falls below the threshold",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "required_quality",
                value: 27,
                disabled: "never",
                tooltip:
                  "the average quality required for selected window size",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "min_length",
                value: 32,
                disabled: "never",
                tooltip: "minimum length of the filtered output sequence",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
            ],
          },
          {
            tooltip: "quality filtering with fastp",
            scriptName: "quality_filtering_paired_end_fastp.sh",
            imageName: "pipecraft/fastp:0.23.2-pc1.2.0",
            serviceName: "fastp",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "trim_polyG",
                value: 12,
                disabled: "never",
                tooltip:
                  "specify the minimum length for polyG tail trimming. Useful for Illumina NextSeq/NovaSeq data, where read tails contain multiple Gs, which means no signal in the Illumina two-color systems (empty field = disable_trim_poly_g)",
                type: "numeric",
                rules: [
                  (v) =>
                    (v >= 1) | (v == "") ||
                    "ERROR: specify values >= 1 or leave it empty (=> --disable_trim_poly_g)",
                ],
              },
              {
                name: "trim_polyX",
                value: null,
                disabled: "never",
                tooltip:
                  "specify the minimum length to trim polyX (i.e. multiple A, T or Cs) in the read tail (empty field = no action taken)",
                type: "numeric",
                rules: [
                  (v) =>
                    (v >= 1) | (v == "") ||
                    "ERROR: specify values >= 1 or leave it empty (= no action)",
                ],
              },
              {
                name: "max_length",
                value: 0,
                disabled: "never",
                tooltip:
                  "reads longer than 'max length' will be discarded, default 0 means no limitation",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "trunc_length",
                value: 0,
                disabled: "never",
                tooltip:
                  "truncate sequences to specified length. Shorter sequences are discarded; thus check that 'min length' setting is lower than 'trunc length'",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "aver_qual",
                value: 0,
                disabled: "never",
                tooltip:
                  "if one read's average quality score <'aver_qual', then this read/pair is discarded. Default 0 means no requirement",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "low_complexity_filter",
                value: null,
                disabled: "never",
                tooltip:
                  "enable low complexity filter and specify the threshold for low complexity filter. The complexity is defined as the percentage of base that is different from its next base (base[i] != base[i+1]). E.g. vaule 30 means then 30% complexity is required. Not specified = filter not applied",
                type: "numeric",
                rules: [
                  (v) =>
                    (v >= 1) | (v == "") ||
                    "ERROR: specify values >= 1 or leave it empty (=no action taken)",
                ],
              },
            ],
            Inputs: [
              {
                name: "window_size",
                value: 4,
                disabled: "never",
                tooltip: "the window size for calculating mean quality",
                type: "numeric",
                rules: [
                  (v) =>
                    (v >= 1) | (v <= 1000) ||
                    "ERROR: specify values in range 1-1000",
                ],
              },
              {
                name: "required_qual",
                value: 27,
                disabled: "never",
                tooltip:
                  "the mean quality requirement per sliding window (window_size)",
                type: "numeric",
                rules: [
                  (v) =>
                    (v >= 1) | (v <= 36) ||
                    "ERROR: specify values in range 1-36",
                ],
              },
              {
                name: "min_qual",
                value: 15,
                disabled: "never",
                tooltip:
                  "the quality value that a base is qualified. Default 15 means phred quality >=Q15 is qualified",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "min_qual_thresh",
                value: 40,
                disabled: "never",
                tooltip:
                  "how many percents of bases are allowed to be unqualified (0-100)",
                type: "numeric",
                rules: [
                  (v) =>
                    (v >= 0) | (v <= 100) ||
                    "ERROR: specify values in range 0-100",
                ],
              },
              {
                name: "maxNs",
                value: 0,
                disabled: "never",
                tooltip:
                  "discard sequences with more than the specified number of Ns",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "min_length",
                value: 32,
                disabled: "never",
                tooltip:
                  "minimum length of the filtered output sequence. Shorter sequences are discarded",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
            ],
          },
          {
            tooltip: "quality filtering with DADA2 'filterAndTrim' function",
            scriptName: "quality_filtering_paired_end_dada2.sh",
            imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
            serviceName: "DADA2",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "trimLeft",
                value: 0,
                disabled: "never",
                tooltip:
                  "Default 0. The number of base pairs to remove from the start of each read",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "trimRight",
                value: 0,
                disabled: "never",
                tooltip:
                  "Default 0. The number of nucleotides to remove from the end of each read",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "truncQ",
                value: 2,
                disabled: "never",
                tooltip:
                  "truncate reads at the first instance of a quality score less than or equal to truncQ (0 = no truncation)",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "truncLen",
                value: 0,
                disabled: "never",
                tooltip:
                  "truncate reads after truncLen bases (applies to R1 reads when working with paired-end data; 0 = no truncation). Reads shorter than this are discarded. Explore quality profiles (with QualityCheck module) and see whether poor quality ends needs to be truncated",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "truncLen_R2",
                value: 0,
                disabled: "single_end",
                tooltip:
                  "applies only for paired-end data. Truncate R2 reads after truncLen bases (0 = no truncation). Reads shorter than this are discarded. Explore quality profiles (with QualityCheck module) and see whether poor quality ends needs to be truncated",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "maxLen",
                value: 9999,
                disabled: "never",
                tooltip:
                  "remove reads with length greater than maxLen. maxLen is enforced on the raw reads. In dada2, the default = Inf, but here set as 9999",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "minQ",
                value: 0,
                disabled: "never",
                tooltip:
                  "after truncation, reads contain a quality score below minQ will be discarded",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "matchIDs",
                value: true,
                disabled: "single_end",
                tooltip:
                  "applies only for paired-end data. If TRUE, then double-checking (with seqkit pair) that only paired reads that share ids are outputted",
                type: "bool",
              },
            ],
            Inputs: [
              {
                name: "maxEE",
                value: 2,
                disabled: "never",
                tooltip:
                  "discard sequences with more than the specified number of expected errors",
                type: "numeric",
                rules: [(v) => v >= 0.001 || "ERROR: specify values >=0.001"],
              },
              {
                name: "maxN",
                value: 0,
                disabled: "never",
                tooltip:
                 "discard sequences with more than the specified number of N's (ambiguous bases). This should be set to 0 if denoising is performed with DADA2",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "minLen",
                value: 20,
                disabled: "never",
                tooltip:
                  "remove reads with length less than minLen. minLen is enforced after all other trimming and truncation",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
            ],
          },
        ],
      },
      {
        stepName: "assemble paired-end",
        disabled: "single_end",
        services: [
          {
            tooltip: "assemble paired-end reads with vsearch",
            scriptName: "assemble_paired_end_data_vsearch.sh",
            imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
            serviceName: "vsearch",
            disabled: "single_end",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "max_diffs",
                value: 20,
                disabled: "never",
                tooltip:
                  "the maximum number of non-matching nucleotides allowed in the overlap region",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "max_Ns",
                value: 0,
                disabled: "never",
                tooltip:
                  "discard sequences with more than the specified number of N's",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "max_length",
                value: 999,
                disabled: "never",
                tooltip: "maximum length of the merged sequence",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "keep_disjointed",
                value: false,
                disabled: "never",
                tooltip:
                  "output reads that were not merged into separate FASTQ files",
                type: "bool",
              },
              {
                name: "fastq_qmax",
                value: 41,
                disabled: "never",
                tooltip:
                  "maximum quality score accepted when reading FASTQ files. The default is 41, which is usual for recent Sanger/Illumina 1.8+ files",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
            ],
            Inputs: [
              {
                name: "min_overlap",
                value: 12,
                disabled: "never",
                tooltip: "minimum overlap between the merged reads",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "min_length",
                value: 32,
                disabled: "never",
                tooltip: "minimum length of the merged sequence",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "allow_merge_stagger",
                value: true,
                disabled: "never",
                tooltip:
                  "allow to merge staggered read pairs. Staggered pairs are pairs where the 3' end of the reverse read has an overhang to the left of the 5' end of the forward read. This situation can occur when a very short fragment is sequenced",
                type: "bool",
              },
              {
                name: "include_only_R1",
                value: false,
                disabled: "never",
                tooltip:
                  "Include unassembled R1 reads to the set of assembled reads per sample. This may be relevant when working with e.g. ITS2 sequences, because the ITS2 region in some taxa is too long for assembly, therefore discarded completely after assembly process. Thus, including also unassembled R1 reads, partial ITS2 sequences for these taxa will be represented in the final output",
                type: "bool",
              },
            ],
          },
          {
            tooltip:
              "denoise and assemble paired-end reads with DADA2 'mergePairs' and 'dada' functions. Note that only FASTA is outputted!",
            scriptName: "assemble_paired_end_data_dada2.sh",
            imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
            serviceName: "DADA2_denoise_and_merge",
            selected: false,
            disabled: "single_end",
            showExtra: false,
            extraInputs: [
              {
                name: "errorEstFun",
                items: ["PacBioErrfun", "loessErrfun"],
                value: "loessErrfun",
                disabled: "never",
                tooltip:
                  "denoising setting. DADA2 errorEstimationFunction: 'loessErrfun' for Illumina data; 'PacBioErrfun' for PacBio data",
                type: "select",
              },
              {
                name: "nbases",
                value: (100000000).toExponential(),
                disabled: "never",
                tooltip:
                  "denoising setting. The minimum number of bases to use for error rate estimation. Default is 1e+8 (100 million bases)",
                type: "numeric",
                rules: [(v) => v >= 100000000 || "WARNING: default is 1e+8, use default if you have enough reads"],
              },
              {
                name: "randomize",
                value: true,
                disabled: "never",
                tooltip:
                  "denoising setting. Default = TRUE. If TRUE, samples are picked at random from those provided. If FALSE, samples are picked in the order they are provided until enough reads are obtained.",
                type: "bool",
              },
              {
                name: "pool",
                items: ["FALSE", "TRUE", "pseudo"],
                value: "FALSE",
                disabled: "never",
                tooltip:
                  "denoising setting. If pool = TRUE (default = FALSE), the algorithm will pool together all samples prior to sample inference. Pooling improves the detection of rare variants, but is computationally more expensive. If pool = 'pseudo', the algorithm will perform pseudo-pooling between individually processed samples. This argument has no effect if only 1 sample is provided, and pool does not affect error rates, which are always estimated from pooled observations across samples",
                type: "select",
              },
              {
                name: "qualityType",
                items: ["Auto", "FastqQuality"],
                value: "Auto",
                disabled: "never",
                tooltip:
                  "denoising setting. Auto means to attempt to auto-detect the fastq quality encoding. This may fail for PacBio files with uniformly high quality scores, in which case use 'FastqQuality'",
                type: "select",
              },
              {
                name: "BAND_SIZE",
                value: 16,
                disabled: "never",
                tooltip:
                  "denoising setting. Banding for Needleman-Wunsch alignments. Default is 16",
                type: "numeric",
                rules: [(v) => v >= -1 || "ERROR: specify values >= -1"],
              },
              {
                name: "OMEGA_A",
                value:
                  (0.0000000000000000000000000000000000000001).toExponential(),
                disabled: "never",
                tooltip:
                  "denoising setting. Default = 1e-40. See DADA2 'setDadaOpt()' for details. Default value  is a conservative setting to avoid making false positive inferences, but comes at the cost of reducing the ability to identify some rare variants",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "OMEGA_P",
                value: (0.0001).toExponential(),
                disabled: "never",
                tooltip:
                  "denoising setting. Default = 1e-4 (0.0001). See DADA2 'setDadaOpt()' for details",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "OMEGA_C",
                value:
                  (0.0000000000000000000000000000000000000001).toExponential(),
                disabled: "never",
                tooltip:
                  "denoising setting. Default = 0. See DADA2 'setDadaOpt()' for details",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "DETECT_SINGLETONS",
                disabled: "never",
                value: false,
                tooltip:
                  "denoising setting. Default = FALSE. See DADA2 'setDadaOpt()' for details. If set to TRUE, this removes the requirement for at least two reads with the same sequences to exist in order for a new ASV to be detected",
                type: "bool",
              },
            ],
            Inputs: [
              {
                name: "minOverlap",
                value: 12,
                disabled: "never",
                tooltip:
                  "the minimum length of the overlap required for merging the forward and reverse reads. Default is 12",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "maxMismatch",
                value: 0,
                disabled: "never",
                tooltip: "the maximum mismatches allowed in the overlap region. Default is 0",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "trimOverhang",
                value: false,
                disabled: "never",
                tooltip:
                  "if TRUE (default = FALSE), overhangs in the alignment between the forwards and reverse read are trimmed off. Overhangs are when the reverse read extends past the start of the forward read, and vice-versa, as can happen when reads are longer than the amplicon and read into the other-direction primer region",
                type: "bool",
              },
              {
                name: "justConcatenate",
                value: false,
                disabled: "never",
                tooltip:
                  "if TRUE (default = FALSE), the forward and reverse-complemented reverse read are concatenated rather than merged, with a NNNNNNNNNN (10 Ns) spacer inserted between them",
                type: "bool",
              },
            ],
          },
        ],
      },
      {
        stepName: "chimera filtering",
        disabled: "never",
        services: [
          {
            tooltip:
              "tick the checkbox to filter chimeras with vsearch --uchime_denovo",
            scriptName: "chimera_filtering_vsearch.sh",
            imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
            serviceName: "uchime_denovo",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "abundance_skew",
                value: 2,
                disabled: "never",
                tooltip:
                  "The abundance skew is used to distinguish in a threeway alignment which sequence is the chimera and which are the parents. The assumption is that chimeras appear later in the PCR amplification process and are therefore less abundant than their parents. The default value is 2.0, which means that the parents should be at least 2 times more abundant than their chimera. Any positive value equal or greater than 1.0 can be used",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "min_h",
                value: 0.28,
                disabled: "never",
                tooltip:
                  "Minimum score (h). Default is 0.28. Increasing this value tends to reduce the number of false positives and to decrease sensitivity. Values ranging from 0.0 to 1.0 included are accepted",
                max: 1,
                min: 0,
                step: 0.01,
                type: "slide",
              },
            ],
            Inputs: [
              {
                name: "pre_cluster",
                value: 0.98,
                disabled: "never",
                tooltip:
                  "Identity percentage when performing 'pre-clustering' with --cluster_size for denovo chimera filtering with --uchime_denovo",
                max: 1,
                min: 0,
                step: 0.01,
                type: "slide",
              },
              {
                name: "min_unique_size",
                value: 1,
                disabled: "never",
                tooltip:
                  "Minimum amount of a unique sequences in a fasta file. If value = 1, then no sequences are discarded after dereplication; if value = 2, then sequences, which are represented only once in a given file are discarded; and so on",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "denovo",
                value: true,
                disabled: "never",
                tooltip:
                  "Perform denovo chimera filtering with --uchime_denovo",
                type: "bool",
              },
              {
                name: "reference_based",
                active: false,
                btnName: "select file",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "Perform reference database based chimera filtering with --uchime_ref. If denovo = TRUE, then reference based chimera filtering will be performed after denovo",
                type: "boolfile",
              },
            ],
          },
          {
            tooltip:
              "tick the checkbox to filter chimeras with vsearch --uchime3_denovo [for denoised sequences]",
            scriptName: "chimera_filtering_vsearch_uchime3.sh",
            imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
            serviceName: "uchime3_denovo",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "abundance_skew",
                value: 16,
                disabled: "never",
                tooltip:
                  "The abundance skew is used to distinguish in a threeway alignment which sequence is the chimera and which are the parents. The assumption is that chimeras appear later in the PCR amplification process and are therefore less abundant than their parents",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
            ],
            Inputs: [
              {
                name: "pre_cluster",
                value: 0.98,
                disabled: "never",
                tooltip:
                  "Identity percentage when performing 'pre-clustering' with --cluster_size for denovo chimera filtering with --uchime_denovo",
                max: 1,
                min: 0,
                step: 0.01,
                type: "slide",
              },
              {
                name: "min_unique_size",
                value: 1,
                disabled: "never",
                tooltip:
                  "Minimum amount of a unique sequences in a fasta file. If value = 1, then no sequences are discarded after dereplication; if value = 2, then sequences, which are represented only once in a given file are discarded; and so on",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "denovo",
                value: true,
                disabled: "never",
                tooltip:
                  "Perform denovo chimera filtering with --uchime_denovo",
                type: "bool",
              },
              {
                name: "reference_based",
                active: false,
                btnName: "select file",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "Perform reference database based chimera filtering with --uchime_ref. If denovo = TRUE, then reference based chimera filtering will be performed after denovo",
                type: "boolfile",
              },
            ],
          },
        ],
      },
      {
        stepName: "ITS Extractor",
        disabled: "never",
        services: [
          {
            tooltip:
              "if data set consists of ITS sequences; identify and extract the ITS regions using ITSx",
            scriptName: "ITS_extractor.sh",
            imageName: "pipecraft/itsx:1.1.3-pc1.2.0",
            serviceName: "itsx",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "e_value",
                value: (0.01).toExponential(),
                disabled: "never",
                tooltip:
                  "domain E-value cutoff a sequence must obtain in the HMMER-based step to be included in the output. Here, the defaul 1e-2 = 0.01 (more relaxed compared with the default ITSx [1e-5])",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify only values > 0"],
              },
              {
                name: "scores",
                value: 0,
                disabled: "never",
                tooltip:
                  "domain score cutoff that a sequence must obtain in the HMMER-based step to be included in the output. Leave as default if unsure how to set",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify only values > 0"],
              },
              {
                name: "domains",
                value: 2,
                disabled: "never",
                tooltip:
                  "the minimum number of domains (different HMM gene profiles) that must match a sequence for it to be included in the output (detected as an ITS sequence). Setting the value lower than two will increase the number of false positives, while increasing it above two will decrease ITSx detection abilities on fragmentary data",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "complement",
                value: true,
                disabled: "never",
                tooltip:
                  "if TRUE, then ITSx checks also reverse complementary strands for matches to HMM-profiles",
                type: "bool",
              },
              {
                name: "only_full",
                value: false,
                disabled: "never",
                tooltip:
                  "if TRUE, the output is limited to full-length ITS1 and ITS2 regions only",
                type: "bool",
              },
              {
                name: "truncate",
                value: true,
                disabled: "never",
                tooltip:
                  "if TRUE, ITSx removes ends of ITS sequences if they are outside of the ITS region. If off, the whole input sequence is saved when ITS region is detected",
                type: "bool",
              },
            ],
            Inputs: [
              {
                name: "organisms",
                items: [
                  "all",
                  "alveolata",
                  "bryophyta",
                  "bacillariophyta",
                  "amoebozoa",
                  "euglenozoa",
                  "fungi",
                  "chlorophyta",
                  "rhodophyta",
                  "phaeophyceae",
                  "marchantiophyta",
                  "metazoa",
                  "oomycota",
                  "haptophyceae",
                  "raphidophyceae",
                  "rhizaria",
                  "synurophyceae",
                  "tracheophyta",
                  "eustigmatophyceae",
                  "apusozoa",
                  "parabasalia",
                ],
                value: ["fungi"],
                disabled: "never",
                tooltip:
                  "set of profiles to use for the search. Can be used to restrict the search to only a few organism groups types to save time, if one or more of the origins are not relevant to the dataset under study",
                type: "combobox",
              },
              {
                name: "regions",
                items: ["all", "SSU", "ITS1", "5.8S", "ITS2", "LSU"],
                value: ["all"],
                disabled: "never",
                tooltip:
                  "ITS regions to output (note that 'all' will output also full ITS region [ITS1-5.8S-ITS2])",
                type: "combobox",
              },
              {
                name: "partial",
                value: 50,
                disabled: "never",
                tooltip:
                  "if larger than 0, ITSx will save additional FASTA-files for full and partial ITS sequences longer than the specified cutoff value. If his setting is left to 0 (zero), it means OFF",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify only values >= 0"],
              },
            ],
          },
        ],
      },
      {
        stepName: "clustering",
        disabled: "never",
        services: [
          {
            scriptName: "clustering_vsearch.sh",
            tooltip: "tick the checkbox to cluster reads with vsearch",
            imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
            serviceName: "vsearch",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "similarity_type",
                items: ["0", "1", "2", "3", "4"],
                value: "2",
                disabled: "never",
                tooltip: "pairwise sequence identity definition (--iddef)",
                type: "select",
              },
              {
                name: "sequence_sorting",
                items: ["size", "length", "no"],
                value: "size",
                disabled: "never",
                tooltip:
                  'size = sort the sequences by decreasing abundance; "length" = sort the sequences by decreasing length (--cluster_fast); "no" = do not sort sequences (--cluster_smallmem --usersort)',
                type: "select",
              },
              {
                name: "centroid_type",
                items: ["similarity", "abundance"],
                value: "similarity",
                disabled: "never",
                tooltip:
                  '"similarity" = assign representative sequence to the closest (most similar) centroid (distance-based greedy clustering); "abundance" = assign representative sequence to the most abundant centroid (abundance-based greedy clustering; --sizeorder), --maxaccepts should be > 1',
                type: "select",
              },
              {
                name: "maxaccepts",
                value: 1,
                disabled: "never",
                tooltip:
                  "maximum number of hits to accept before stopping the search (should be > 1 for abundance-based selection of centroids [centroid type])",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "mask",
                items: ["dust", "none"],
                value: "dust",
                disabled: "never",
                tooltip:
                  'mask regions in sequences using the "dust" method, or do not mask ("none").',
                type: "select",
              },
            ],
            Inputs: [
              {
                name: "OTU_type",
                items: ["centroid", "consout"],
                disabled: "never",
                tooltip:
                  '"centroid" = output centroid sequences; "consout" = output consensus sequences',
                value: "centroid",
                type: "select",
              },
              {
                name: "similarity_threshold",
                value: 0.97,
                disabled: "never",
                tooltip:
                  "define OTUs based on the sequence similarity threshold; 0.97 = 97% similarity threshold",
                max: 1,
                min: 0,
                step: 0.01,
                type: "slide",
              },
              {
                name: "strands",
                items: ["both", "plus"],
                disabled: "never",
                tooltip:
                  "when comparing sequences with the cluster seed, check both strands (forward and reverse complementary) or the plus strand only",
                value: "both",
                type: "select",
              },
              {
                name: "remove_singletons",
                value: false,
                disabled: "never",
                tooltip:
                  "remove singleton OTUs (e.g., if TRUE, then OTUs with only one sequence will be discarded)",
                type: "bool",
              },
            ],
          },
          {
            scriptName: "clustering_swarm.sh",
            tooltip: "tick the checkbox to cluster reads with SWARM",
            imageName: "pipecraft/swarm:3.1",
            serviceName: "swarm",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "swarm_boundary",
                displayName: "boundary",
                value: 3,
                disabled: "never",
                tooltip:
                  "Fastidious option (requires fastidious=true AND d=1): minimum mass of large swarms",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "swarm_ceiling",
                displayName: "ceiling",
                value: 1000,
                disabled: "never",
                tooltip:
                  "Fastidious option (requires fastidious=true AND d=1): max memory in MB for Bloom filter",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "swarm_bloom_bits",
                displayName: "bloom bits",
                value: 16,
                disabled: "never",
                tooltip:
                  "Fastidious option (requires fastidious=true AND d=1): number of bits for Bloom filter",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "swarm_match",
                displayName: "match",
                value: 5,
                disabled: "never",
                tooltip:
                  "Pairwise alignment (d>1 only): reward for nucleotide match",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "swarm_mismatch",
                displayName: "mismatch",
                value: 4,
                disabled: "never",
                tooltip:
                  "Pairwise alignment (d>1 only): penalty for nucleotide mismatch",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "swarm_gap_open",
                displayName: "gap opening",
                value: 12,
                disabled: "never",
                tooltip:
                  "Pairwise alignment (d>1 only): penalty for gap opening",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "swarm_gap_ext",
                displayName: "gap extension",
                value: 4,
                disabled: "never",
                tooltip:
                  "Pairwise alignment (d>1 only): penalty for gap extension",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
            ],
            Inputs: [
              {
                name: "swarm_d",
                displayName: "d",
                value: 1,
                disabled: "never",
                tooltip:
                  "Clustering resolution: maximum number of differences between sequences in a swarm",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "swarm_no_break",
                displayName: "no OTU breaking",
                value: true,
                disabled: "never",
                tooltip:
                  "Prevent OTU breaking: keep all amplicons in the same swarm",
                type: "bool",
              },
              {
                name: "swarm_fastidious",
                displayName: "fastidious",
                value: true,
                disabled: "never",
                tooltip:
                  "Fastidious mode (d=1 only): link nearby low-abundance swarms to large swarms",
                type: "bool",
              },
            ],
          },
          {
            scriptName: "clustering_unoise.sh",
            tooltip:
              "cluster reads with vsearch --cluster_unoise (and optionally remove chimeras with --uchime3_denovo)",
            imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
            serviceName: "unoise3",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "unoise_alpha",
                value: 2.0,
                disabled: "never",
                tooltip:
                  "default = 2.0. alpha parameter to the vsearch --cluster_unoise command",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "denoise_level",
                items: ["global", "individual"],
                value: "global",
                disabled: "never",
                tooltip:
                  "at which level to perform denoising; global = by pooling samples, individual = independently for each sample (if samples are denoised individually, reducing minsize to 4 may be more reasonable for higher sensitivity)",
                type: "select",
              },
              {
                name: "abskew",
                value: 16,
                disabled: "never",
                tooltip:
                  "the abundance skew of chimeric sequences in comparsion with parental sequences (by default, parents should be at least 16 times more abundant than their chimera)",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "similarity_type",
                items: ["0", "1", "2", "3", "4"],
                value: "2",
                disabled: "never",
                tooltip: "pairwise sequence identity definition (--iddef)",
                type: "select",
              },
              {
                name: "maxaccepts",
                value: 1,
                disabled: "never",
                tooltip:
                  "maximum number of hits to accept before stopping the search",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "maxrejects",
                value: 32,
                disabled: "never",
                tooltip:
                  "maximum number of non-matching target sequences to consider before stopping the search",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "mask",
                items: ["dust", "none"],
                value: "dust",
                disabled: "never",
                tooltip:
                  'mask regions in sequences using the "dust" method, or do not mask ("none").',
                type: "select",
              },
            ],
            Inputs: [
              // disabling zOTUs clustering to OTUs for v1.1.0. Number of sequences in OTU table does not match with the seqs in zOTU table (but they should match)
              // {
              //   name: "similarity_threshold",
              //   value: 1,
              //   disabled: "never",
              //   tooltip:
              //     "similarity threshold to further cluster zOTUs. If similarity_threshold = 1, no OTU clustering will be performed, and only zOTUs will be outputted",
              //   max: 1,
              //   min: 0.65,
              //   step: 0.01,
              //   type: "slide",
              // },
              {
                name: "strands",
                items: ["both", "plus"],
                disabled: "never",
                tooltip:
                  "when comparing sequences with the cluster seed, check both strands (forward and reverse complementary) or the plus strand only",
                value: "both",
                type: "select",
              },
              {
                name: "minsize",
                value: 8,
                disabled: "never",
                tooltip: "minimum abundance of sequences for denoising",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "remove_chimeras",
                value: true,
                disabled: "never",
                tooltip:
                  "perform chimera removal with UCHIME3 de novo algoritm",
                type: "bool",
              },
            ],
          },
        ],
      },
      {
        stepName: "postprocessing",
        disabled: "never",
        services: [
          {
            scriptName: "tag_jump_removal.sh",
            tooltip: "filter out putative tag-jumps in the ASVs table (using UNCROSS2)",
            imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
            serviceName: "filter_tag-jumps",
            selected: false,
            showExtra: false,
            extraInputs: [],
            Inputs: [
              {
                name: "table",
                active: true,
                btnName: "select file",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "select tab-delimited OTU/ASV table, where the 1st column is the OTU/ASV IDs and the following columns represent samples; 2nd column may be Sequence column, with the colName 'Sequence' [file must be in the SELECT WORKDIR directory]",
                type: "file",
              },
              {
                name: "fasta_file",
                active: true,
                btnName: "select file",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "select corresponding fasta file for OTU/ASV table [fasta file must be in the SELECT WORKDIR directory]",
                type: "file",
              },
              {
                name: "f_value",
                value: 0.03,
                max: 0.4,
                min: 0.01,
                step: 0.01,
                disabled: "never",
                tooltip: "f-parameter of UNCROSS2, which defines the expected tag-jumps rate. Default is 0.03 (equivalent to 3%). A higher value enforces stricter filtering",
                type: "slide",
             },
              {
                name: "p_value", 
                value: 1,
                disabled: "never",
                tooltip: "p-parameter, which controls the severity of tag-jump removal. It adjusts the exponent in the UNCROSS formula. Default is 1. Opt for 0.5 or 0.3 to steepen the curve",
                type: "numeric",
                rules: [(v) => v > 0 || "ERROR: specify values > 0"],
              },
            ],
          },
          {
            scriptName: "clustering_vsearch_ASVs2OTUs.sh",
            tooltip:
              "clustering ASVs to OTUs with vsearch; and making an OTU table",
            imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
            serviceName: "ASV_to_OTU",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "OTU_type",
                items: ["centroid", "consout"],
                disabled: "never",
                tooltip:
                  '"centroid" = output centroid sequences; "consout" = output consensus sequences',
                value: "centroid",
                type: "select",
              },
              {
                name: "strands",
                items: ["both", "plus"],
                disabled: "never",
                tooltip:
                  "when comparing sequences with the cluster seed, check both strands (forward and reverse complementary) or the plus strand only",
                value: "both",
                type: "select",
              },
              {
                name: "remove_singletons",
                value: false,
                disabled: "never",
                tooltip:
                  "remove singleton OTUs (e.g., if TRUE, then OTUs with only one sequence will be discarded)",
                type: "bool",
              },
              {
                name: "similarity_type",
                items: ["0", "1", "2", "3", "4"],
                value: "2",
                disabled: "never",
                tooltip: "pairwise sequence identity definition (--iddef)",
                type: "select",
              },
              {
                name: "sequence_sorting",
                items: ["size", "length", "no"],
                value: "size",
                disabled: "never",
                tooltip:
                  'size = sort the sequences by decreasing abundance; "length" = sort the sequences by decreasing length (--cluster_fast); "no" = do not sort sequences (--cluster_smallmem --usersort)',
                type: "select",
              },
              {
                name: "centroid_type",
                items: ["similarity", "abundance"],
                value: "similarity",
                disabled: "never",
                tooltip:
                  '"similarity" = assign representative sequence to the closest (most similar) centroid (distance-based greedy clustering); "abundance" = assign representative sequence to the most abundant centroid (abundance-based greedy clustering; --sizeorder), --maxaccepts should be > 1',
                type: "select",
              },
              {
                name: "maxaccepts",
                value: 1,
                disabled: "never",
                tooltip:
                  "maximum number of hits to accept before stopping the search (should be > 1 for abundance-based selection of centroids [centroid type])",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "mask",
                items: ["dust", "none"],
                value: "dust",
                disabled: "never",
                tooltip:
                  'mask regions in sequences using the "dust" method, or do not mask ("none").',
                type: "select",
              },
            ],
            Inputs: [
              {
                name: "ASV_fasta",
                active: false,
                btnName: "select file",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "select fasta formatted ASVs sequence file (ASV IDs must match with the ones in the ASVs table) [fasta file must be in the SELECT WORKDIR directory]",
                type: "file",
              },
              {
                name: "ASV_table",
                active: true,
                btnName: "select file",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "select ASVs_table file [1st col is ASVs ID, 2nd col MUST BE 'Sequences' (default PipeCraft's output)] [file must be in the SELECT WORKDIR directory]",
                type: "file",
              },
              {
                name: "similarity_threshold",
                value: 0.97,
                disabled: "never",
                tooltip:
                  "define OTUs based on the sequence similarity threshold; 0.97 = 97% similarity threshold",
                max: 1,
                min: 0,
                step: 0.01,
                type: "slide",
              },
            ],
          },
          
          {
            tooltip: "postclustering with LULU algorithm to collapse consistently co-occurring daughter-OTUs",
            scriptName: "lulu.sh",
            imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
            serviceName: "LULU_post-clustering",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "match_list_soft",
                items: ["vsearch", "BLAST"],
                value: "vsearch",
                disabled: "never",
                tooltip:
                  "use either 'blastn' or 'vsearch' to generate match list for LULU. Default is 'vsearch' (much faster)",
                type: "select",
              },
              {
                name: "vsearch_similarity_type",
                items: ["0", "1", "2", "3", "4"],
                value: "2",
                disabled: "never",
                tooltip:
                  "applies only when 'vsearch' is used as 'match_list_soft'. Pairwise sequence identity definition (--iddef)",
                type: "select",
              },
              {
                name: "perc_identity",
                value: 84,
                disabled: "never",
                tooltip:
                  "percent identity cutoff for match list. Excluding pairwise comparisons with lower sequence identity percentage than specified threshold",
                type: "numeric",
                rules: [
                  (v) => v >= 1 || "ERROR: specify values >= 1",
                  (v) => v <= 100 || "ERROR: specify values <= 100",
                ],
              },
              {
                name: "coverage_perc",
                value: 80,
                disabled: "never",
                tooltip:
                  "percent query coverage per hit. Excluding pairwise comparisons with lower sequence coverage than specified threshold",
                type: "numeric",
                rules: [
                  (v) => v >= 1 || "ERROR: specify values >= 1",
                  (v) => v <= 100 || "ERROR: specify values <= 100",
                ],
              },
              {
                name: "strands",
                items: ["plus", "both"],
                value: "both",
                disabled: "never",
                tooltip:
                  "query strand to search against database. Both = search also reverse complement",
                type: "select",
              },
            ],
            Inputs: [
              {
                name: "table",
                active: false,
                btnName: "select file",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "select tab-delimited OTU/ASV table, where the 1st column is the OTU/ASV IDs and the following columns represent samples; 2nd column may be Sequence column, with the colName 'Sequence' [file must be in the SELECT WORKDIR directory]",
                type: "file",
              },
              {
                name: "fasta_file",
                active: false,
                btnName: "select file",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "select corresponding fasta file for OTU/ASV table [fasta file must be in the SELECT WORKDIR directory]",
                type: "file",
              },
              {
                name: "min_ratio_type",
                items: ["min", "avg"],
                value: "min",
                disabled: "never",
                tooltip:
                  "sets whether a potential error must have lower abundance than the parent in all samples 'min' (default), or if an error just needs to have lower abundance on average 'avg'",
                type: "select",
              },
              {
                name: "min_ratio",
                value: 1,
                disabled: "never",
                tooltip:
                  "default = 1. Sets the minimim abundance ratio between a potential error and a potential parent to be identified as an error",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "min_match",
                value: 90,
                disabled: "never",
                tooltip:
                  "default = 90%. specify minimum threshold of sequence similarity for considering any OTU as an error of another",
                type: "numeric",
                rules: [
                  (v) => v >= 1 || "ERROR: specify values >= 1",
                  (v) => v <= 100 || "ERROR: specify values <= 100",
                ],
              },
              {
                name: "min_rel_cooccurence",
                value: 0.95,
                disabled: "never",
                tooltip:
                  "minimum co-occurrence rate. Default = 0.95 (meaning that 1 in 20 samples are allowed to have no parent presence)",
                max: 1,
                min: 0,
                step: 0.01,
                type: "slide",
              },
            ],
          },

          {
            tooltip:
              "applies to DADA2 output ASV table (rds). Collaplse identical ASVs or/and filter ASVs by length [SELECT WORKDIR (data format, extension and read types are irrelevant here)]",
            scriptName: "table_filtering_dada2.sh",
            imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
            serviceName: "DADA2 collapse ASVs",
            disabled: "never",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "minOverlap",
                value: 20,
                disabled: "never",
                tooltip:
                  "collapseNoMismatch setting. Default = 20. The minimum overlap of base pairs between ASV sequences required to collapse them together",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "vec",
                value: true,
                disabled: "never",
                tooltip:
                  "collapseNoMismatch setting. Default = TRUE. Use the vectorized aligner. Should be turned off if sequences exceed 2kb in length",
                type: "bool",
              },
            ],
            Inputs: [
              {
                name: "DADA2_table",
                value: "undefined",
                btnName: "select rds",
                disabled: "never",
                tooltip:
                  "select the RDS file (ASV table), output from DADA2 workflow; usually in ASVs_out.dada2/ASVs_table.denoised-merged.rds [file must be in the SELECT WORKDIR directory]",
                type: "file",
              },
              {
                name: "collapseNoMismatch",
                value: true,
                disabled: "never",
                tooltip:
                  "collapses ASVs in an ASV table that are identical up to shifts or length variation, i.e. that have no mismatches or internal indels (dada2 'collapseNoMismatch')",
                type: "bool",
              },
              {
                name: "by_length",
                value: 239,
                disabled: "never",
                tooltip:
                  "discard ASVs from the ASV table that are shorter than specified value (in base pairs). Value 0 means OFF; no filtering by length.",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
            ],
          },
          {
            tooltip:
              "metaMATE (metabarcoding Multiple Abundance Threshold Evaluator) analyses a set of amplicons derived through metabarcoding of a mitochondrial coding locus to determine putative NUMT and other erroneous sequences",
            scriptName: "metamate.sh",
            imageName: "pipecraft/metamate:0.5.6-pc1.2.0",
            serviceName: "metaMATE",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "bases_variation",
                value: 9,
                disabled: "never",
                tooltip:
                  "find/filter-adaptive setting; allowed variation in the expected amplicon length in base pairs (metaMATE setting --basesvariation)",
                type: "numeric",
                rules: [
                  (v) => v >= 0 || "ERROR: specify values >= 0",
                  (v) => v <= 9999 || "ERROR: specify values <= 999",
                ],
                depends_on:
                  'state.selectedSteps[0].services[4].Inputs[0].value == "find" || state.selectedSteps[0].services[4].Inputs[0].value == "global" || state.selectedSteps[0].services[4].Inputs[0].value == "per-sample"',
              },
              {
                name: "taxgroups",
                active: false,
                btnName: "select file",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "global filter setting (optional); if sequence binning is to be performed on a per-taxon basis (as in specifications file) \
                  then specify the taxon grouping file",
                type: "boolfile",
                depends_on:
                  'state.selectedSteps[0].services[4].Inputs[0].value == "global"',
              },
              {
                name: "percentile",
                value: 0.95,
                disabled: "never",
                tooltip:
                  "per-sample filter setting; percentile of verified non-authentic ASV abundances to filter out per sample (metaMATE --percentile).",
                min: 0,
                max: 1,
                step: 0.01,
                type: "slide",
                depends_on:
                  'state.selectedSteps[0].services[4].Inputs[0].value == "per-sample"',
              },
              {
                name: "criteria",
                items: ["verified_removed", "estimated_removed"],
                value: "verified_removed",
                disabled: "never",
                tooltip:
                  "filter-adaptive setting; how per-sample thresholds are calculated (metaMATE --criteria).",
                type: "select",
                depends_on:
                  'state.selectedSteps[0].services[4].Inputs[0].value == "per-sample"',
              },
              {
                name: "realign",
                value: false,
                disabled: "never",
                tooltip:
                  "if enabled, metaMATE will always run alignment on the supplied ASVs/OTUs, even if they appear already aligned (metaMATE --realign)." +  
                   "Ignored if a tree is supplied or when dumping from a resultcache.",
                type: "bool",
                depends_on:
                  'state.selectedSteps[0].services[4].Inputs[0].value == "find" || state.selectedSteps[0].services[4].Inputs[0].value == "global" || state.selectedSteps[0].services[4].Inputs[0].value == "per-sample"',
              },
              {
                name: "keeptemporaryfiles",
                value: false,
                disabled: "never",
                tooltip:
                  "if enabled, keep temporary BBmap result files used during reference matching (metaMATE --keeptemporaryfiles). " +
                  "They will be stored under a 'bbmap' directory inside the output folder.",
                type: "bool",
                depends_on:
                  'state.selectedSteps[0].services[4].Inputs[0].value == "find" || state.selectedSteps[0].services[4].Inputs[0].value == "global" || state.selectedSteps[0].services[4].Inputs[0].value == "per-sample"',
              },
            ],
            Inputs: [
              {
                name: "filter_mode",
                items: ["global", "per-sample"],
                value: "per-sample",
                disabled: "never",
                tooltip:
                  "find/dump/filter-adaptive functionality of metaMATE. Settings not relevant to either global filter or per-sample filter are disabled.\n " +
                  "If using 'global filter', then dump follows automatically the find function to filter ASVs/OTUs based" +
                  "on the allowed abundance threshold of non-validated (putative artefactual) OTUs/ASVs ['NA abund thresh' setting]",
                type: "select",
              },
              {
                name: "specifications",
                value: "/metamate/specifications.txt",
                active: false,
                btnName: "select file",
                disabled: "never",
                tooltip:
                  "global filter setting; \
                  select specifications file for metaMATE-find function. \
                  By default, using the 'default' metaMATE specifications file: https://github.com/tjcreedy/metamate/blob/main/specifications.txt",
                type: "boolfile",
                depends_on:
                  'state.selectedSteps[0].services[4].Inputs[0].value == "global"',
              },
              {
                name: "reference_seqs",
                value: "undefined",
                btnName: "select fasta",
                disabled: "never",
                tooltip:
                  "reference sequences file (fasta). \
                  Can be the same fasta formatted database file that was/would be used for the taxonomy assignment. \
                  This file is used for identifying verified authentic features in the dataset.",
                type: "file",
                depends_on:
                  'state.selectedSteps[0].services[4].Inputs[0].value == "find" || state.selectedSteps[0].services[4].Inputs[0].value == "global" || state.selectedSteps[0].services[4].Inputs[0].value == "per-sample"',
              },
              {
                name: "reference_seqs2",
                value: "undefined",
                active: false,
                btnName: "select fasta",
                disabled: "never",
                tooltip:
                  "you may provide additional reference sequences file (fasta).",
                type: "boolfile",
                depends_on:
                  'state.selectedSteps[0].services[4].Inputs[0].value == "find" || state.selectedSteps[0].services[4].Inputs[0].value == "global" || state.selectedSteps[0].services[4].Inputs[0].value == "per-sample"',
              },
              {
                name: "table",
                active: false,
                btnName: "select table",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "select feature (ASV/OTU) table; samples as COLUMNS [file must be in the SELECT WORKDIR directory]",
                type: "file",
              },
              {
                name: "rep_seqs",
                value: "undefined",
                btnName: "select fasta",
                disabled: "never",
                tooltip:
                  "fasta file corresponding to features in 'table' file [file must be in the SELECT WORKDIR directory]",
                type: "file",
              },
              {
                name: "otu_mode",
                value: false,
                disabled: "never",
                tooltip:
                  "Enable OTU mode to operate on OTUs rather than ASVs (needs additional files: uc, otu_fasta, otu_table). \
                  Authenticity of OTUs is determined based on the authenticity of ASVs within an OTU.",
                type: "bool",
              },
              {
                name: "uc",
                value: "undefined",
                btnName: "select uc",
                disabled: "never",
                tooltip:
                  "OTU mode setting; USEARCH/VSEARCH .uc cluster file mapping ASVs to OTUs (metaMATE --uc) [file must be in the SELECT WORKDIR directory].",
                type: "file",
                depends_on:
                  "state.selectedSteps[0].services[4].Inputs.find(i => i.name === 'otu_mode')?.value == true",
              },
              {
                name: "otu_fasta",
                value: "undefined",
                btnName: "select fasta",
                disabled: "never",
                tooltip:
                  "OTU mode setting; fasta file containing OTU representative sequences (metaMATE --otu_fasta) [file must be in the SELECT WORKDIR directory].",
                type: "file",
                depends_on:
                  "state.selectedSteps[0].services[4].Inputs.find(i => i.name === 'otu_mode')?.value == true",
              },
              {
                name: "otu_table",
                value: "undefined",
                btnName: "select table",
                disabled: "never",
                tooltip:
                  "OTU mode setting; OTU table (samples a COLUMNS) (metaMATE --otu_table) [file must be in the SELECT WORKDIR directory].",
                type: "file",
                depends_on:
                  "state.selectedSteps[0].services[4].Inputs.find(i => i.name === 'otu_mode')?.value == true",
              },
              {
                name: "genetic_code",
                value: 5,
                disabled: "never",
                tooltip:
                  "translation table used to translate input sequences when checking for stop codons. \
                  5 = invertebrate mitochondrial code; use 1 for rbcL/standard code. Values 1-33.",
                type: "numeric",
                rules: [
                  (v) => v >= 1 || "ERROR: specify values >= 1",
                  (v) => v <= 33 || "ERROR: specify values <= 33",
                ],
                depends_on:
                  'state.selectedSteps[0].services[4].Inputs[0].value == "find" || state.selectedSteps[0].services[4].Inputs[0].value == "global" || state.selectedSteps[0].services[4].Inputs[0].value == "per-sample"',
              },
              {
                name: "length",
                value: 418,
                disabled: "never",
                tooltip:
                  "the expected length of the target amplicon (metaMATE setting --expectedlength); allow variations with 'base_variation' setting",
                type: "numeric",
                rules: [
                  (v) => v >= 9 || "ERROR: specify values >= 9",
                  (v) => v <= 9999 || "ERROR: specify values <= 9999",
                ],
                depends_on:
                  'state.selectedSteps[0].services[4].Inputs[0].value == "find" || state.selectedSteps[0].services[4].Inputs[0].value == "global" || state.selectedSteps[0].services[4].Inputs[0].value == "per-sample"',
              },
              {
                name: "abundance_filt",
                value: true,
                disabled: "never",
                tooltip:
                  "global filter setting;if FALSE, then NA_abund_thresh is ineffective, and no filtering is done based on the ASV abundances, \
                  i.e., filter only based on length, basesvariation and genetic_code. \
                  If TRUE, then NA_abund_thresh will be applied.",
                type: "bool",
                depends_on:
                  'state.selectedSteps[0].services[4].Inputs[0].value == "global"',
              },
              {
                name: "NA_abund_thresh",
                value: 0.05,
                disabled: "never",
                tooltip:
                  "global filter setting; automatically filter the input sequences with \
                  the allowed abundance threshold of non-validated (putative artefactual) OTUs/ASVs. \
                  E.g. if NA_abund_thresh = 0.05, then for metaMATE-dump, select the result_index that corresponds to \
                  setting with the highest accuracy score (column 'accuracy_score' in the results.csv) among settings \
                  where the ratio of non-validated ASVs/OTUs is <5% \
                  (column 'nonauthentic_retained_estimate_p' in the results.csv)",
                max: 1,
                min: 0,
                step: 0.01,
                type: "slide",
                depends_on: "state.selectedSteps[0].services[4].Inputs[0].value === 'global'"
              },
            ],
          },
          {
            tooltip:
              "search open reading frames with ORFfinder and remove potential NUMTs and off-target sequences",
            scriptName: "ORFfinder.sh",
            imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
            serviceName: "ORF-finder",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "ignore_nested",
                value: true,
                disabled: "never",
                tooltip:
                  "ignore nested open reading frames (completely placed within another)",
                type: "bool",
              },
              {
                name: "strand",
                items: ["plus", "minus", "both"],
                value: "both",
                disabled: "never",
                tooltip:
                  "output open reading frames (ORFs) on specified strand only",
                type: "select",
              },
            ],
            Inputs: [
              {
                name: "fasta_file",
                active: false,
                btnName: "select file",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "select fasta formatted sequence file containing your OTU/ASV reads. Sequence IDs must NOT contain underlines '_' [fasta file must be in the SELECT WORKDIR directory]",
                type: "file",
              },
              {
                name: "table_file",
                active: false,
                btnName: "select file",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "select features table file that contains corresponding features (OTUs/ASVs) to the fasta file [file must be in the SELECT WORKDIR directory]",
                type: "file",
              },
              {
                name: "min_length",
                value: 304,
                disabled: "never",
                tooltip: "minimum length of an output sequence",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "max_length",
                value: 324,
                disabled: "never",
                tooltip: "maximum length of an output sequence",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "genetic_code",
                value: 5,
                disabled: "never",
                tooltip:
                "translation table used to translate input sequences when checking for stop codons. \
                  5 = invertebrate mitochondrial code; use 1 for rbcL/standard code. Values 1-33.",
                type: "numeric",
                rules: [
                  (v) => v >= 1 || "ERROR: specify values >= 1",
                  (v) => v <= 34 || "ERROR: specify values <= 34",
                ],
              },
              {
                name: "start_codon",
                value: 2,
                disabled: "never",
                tooltip:
                  "0 = ATG only; 1 = ATG and alternative initation codons; 2 = any sense codon",
                type: "numeric",
                rules: [
                  (v) => v >= 1 || "ERROR: specify values >= 1",
                  (v) => v <= 34 || "ERROR: specify values <= 34",
                ],
              },
            ],
          },
          {
            tooltip:
              "BlasCh: False positive chimera detection and recovery. This tool automatically detects .chimeras.fasta files and sample FASTA files in the selected working directory, creates self-databases, and performs chimera analysis.",
            scriptName: "blasch.sh",
            imageName: "pipecraft/blast:2.16-pc1.2.0",
            serviceName: "BlasCh",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "borderline_coverage",
                value: 89.0,
                disabled: "never", 
                tooltip:
                  "sequences with coverage % above this threshold but below 'coverage' threshold can be rescued but classified as 'borderline'.",
                type: "numeric",
                rules: [(v) => v >= 50 && v <= 100 || "ERROR: specify values between 50-100"],
              },
              {
                name: "borderline_identity",
                value: 80.0,
                disabled: "never",
                tooltip:
                  "sequences with identity % above this threshold but below identity threshold can be rescued but classified as 'borderline'.",
                type: "numeric", 
                rules: [(v) => v >= 50 && v <= 100 || "ERROR: specify values between 50-100"],
              },
            ],
            Inputs: [
              {
                name: "reference_db",
                value: "undefined",
                btnName: "select file",
                disabled: "never",
                tooltip:
                  "reference database for BLAST (FASTA or BLAST format). Sequences (putative chimeras) in the WORKDIR will be blasted against this database.",
                type: "file",
              },
              {
                name: "coverage",
                value: 95.0,
                disabled: "never",
                tooltip:
                  "sequence coverage threshold for classifying query sequence as non-chimeric. Sequences with coverage % above this threshold (and high identity) are classified as non-chimeric.",
                type: "numeric",
                rules: [(v) => v >= 50 && v <= 100 || "ERROR: specify values between 50-100"],
              },
              {
                name: "identity", 
                value: 95.0,
                disabled: "never",
                tooltip:
                  "sequence identity threshold for classifying query sequence as non-chimeric. Sequences with blast identity % above this threshold (and high coverage) are classified as non-chimeric.",
                type: "numeric",
                rules: [(v) => v >= 50 && v <= 100 || "ERROR: specify values between 50-100"],
              },
            ],
          },
          {
            tooltip:
              "DEICODE (Robust Aitchison PCA on sparse compositional metabarcoding data)",
            scriptName: "DEICODE.sh",
            imageName: "pipecraft/deicode:0.2.4-pc1.2.0",
            serviceName: "DEICODE",
            selected: false,
            showExtra: false,
            extraInputs: [],
            Inputs: [
              {
                name: "table",
                active: false,
                btnName: "select file",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "select tab-delimited OTU/ASV table [file must be in the SELECT WORKDIR directory]",
                type: "file",
              },
              {
                name: "subset_IDs",
                active: false,
                btnName: "select file",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "select list of OTU/ASV IDs for analysing a subset from the full table",
                type: "boolfile",
              },
              {
                name: "min_otu_reads",
                value: 10,
                disabled: "never",
                tooltip:
                  "cutoff for reads per OTU/ASV. OTUs/ASVs with lower reads then specified cutoff will be excluded from the analysis",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "min_sample_reads",
                value: 500,
                disabled: "never",
                tooltip:
                  "cutoff for reads per sample. Samples with lower reads then specified cutoff will be excluded from the analysis",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
            ],
          },
        ],
      },
      
      {
        stepName: "assign taxonomy",
        disabled: "never",
        services: [
          {
            tooltip:
              "assign taxonomy with BLAST",
            scriptName: "taxonomy_BLAST.sh",
            imageName: "pipecraft/blast:2.16-pc1.2.0",
            serviceName: "BLAST",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "e_value",
                value: 10,
                disabled: "never",
                tooltip:
                  "a parameter that describes the number of hits one can expect to see by chance when searching a database of a particular size. The lower the e-value the more 'significant' the match is",
                type: "numeric",
                default: 10,
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "word_size",
                value: 11,
                disabled: "never",
                tooltip:
                  "the size of the initial word that must be matched between the database and the query sequence",
                type: "numeric",
                rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
              },
              {
                name: "reward",
                value: 2,
                disabled: "never",
                tooltip: "reward for a match",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "penalty",
                value: -3,
                disabled: "never",
                tooltip: "penalty for a mismatch",
                type: "numeric",
                rules: [(v) => v <= 0 || "ERROR: specify values <= 0"],
              },
              {
                name: "gap_open",
                value: 5,
                disabled: "never",
                tooltip: "cost to open a gap",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "gap_extend",
                value: 2,
                disabled: "never",
                tooltip: "cost to extend a gap",
                type: "numeric",
                // rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
            ],
            Inputs: [
              {
                name: "database_file",
                btnName: "select file",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "database file (may be fasta formated - automatically will convert to BLAST database format)",
                type: "file",
              },
              {
                name: "fasta_file",
                btnName: "select fasta",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "Select a fasta file containing sequences that are subjected to BLAST [fasta file must be in the SELECT WORKDIR directory]",
                type: "file",
              },
              {
                name: "task",
                items: ["blastn", "megablast"],
                value: "blastn",
                disabled: "never",
                tooltip: "task (blastn or megablast)",
                type: "select",
              },
              {
                name: "strands",
                items: ["plus", "both"],
                value: "both",
                disabled: "never",
                tooltip:
                  "query strand to search against database. Both = search also reverse complement",
                type: "select",
              },
            ],
          },
          {
            tooltip:
              "assign taxonomy with RDP Classifier",
            scriptName: "taxonomy_RDP.sh",
            imageName: "pipecraft/metaworks:1.12.0-pc1.2.0",
            serviceName: "RDP_classifier",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "mem",
                value: 10,
                disabled: "never",
                tooltip:
                  "default is 10GB. The amount of memory to allocate to the RDP classifier",
                type: "numeric",
                rules: [
                  (v) => v >= 0 || "ERROR: specify values >0",
                  (v) => v <= 300 || "ERROR: specify values <= 300",
                ],
              },
            ],
            Inputs: [
              {
                name: "database",
                btnName: "select RDP db",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "RDP-trained reference database for the RDP classifier. Click on the header to download trained reference databases the RDP classifier, link MetaWorks user guide: https://terrimporter.github.io/MetaWorksSite/#classifier_table",
                type: "file",
              },
              {
                name: "fasta_file",
                btnName: "select fasta",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "select a fasta file containing sequences that are subjected to RDP [fasta file must be in the SELECT WORKDIR directory]",
                type: "file",
              },
              {
                name: "confidence",
                value: 0.8,
                disabled: "never",
                tooltip:
                  "assignment confidence cutoff used to determine the assignment count for each taxon. Default is 0.8. ",
                type: "slide",
                min: 0.05,
                max: 1,
                step: 0.05,
              },
            ],
          },
          {
            tooltip:
              "assign taxonomy with SINTAX classifier (in vsearch)",
            scriptName: "taxonomy_sintax.sh",
            imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
            serviceName: "sintax",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
                name: "wordlength",
                value: 8,
                disabled: "never",
                tooltip:
                  "length of words (i.e. k-mers) for database indexing. Defaut is 8.",
                type: "slide",
                min: 3,
                max: 15,
                step: 1,
              },
            ],
            Inputs: [
              {
                name: "database",
                btnName: "select db",
                value: "undefined",
                disabled: "never",
                tooltip:
                  `select database either in fasta format or already built .udb (udb must be built with vsearch (same version as in PipeCraft2) --makeudb_usearch). Needs to be SINTAX-formatted. 
                  Click on the header to see the example.`,
                type: "file",
              },
              {
                name: "fasta_file",
                btnName: "select fasta",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "select a fasta file containing sequences that are subjected to SINTAX [fasta file must be in the SELECT WORKDIR directory]",
                type: "file",
              },
              {
                name: "cutoff",
                value: 0.8,
                disabled: "never",
                tooltip:
                  "minimum level of bootstrap support for the taxonomic ranks to be reported. Default is 0.8. ",
                type: "slide",
                min: 0.05,
                max: 1,
                step: 0.05,
              },
              {
                name: "strand",
                items: ["both", "plus"],
                disabled: "never",
                tooltip:
                  "check both strands (forward and reverse complementary) or the plus (fwd) strand only",
                value: "both",
                type: "select",
              },
            ],
          },
          {
            tooltip:
              "assign taxonomy with DADA2 'assignTaxonomy' function (RDP naive Bayesian classifier)",
            scriptName: "taxonomy_dada2.sh",
            imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
            serviceName: "DADA2 classifier",
            disabled: "never",
            selected: false,
            showExtra: false,
            extraInputs: [],
            Inputs: [
              {
                name: "dada2_database",
                btnName: "select fasta",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "Select a reference database fasta(.gz) file for taxonomy annotation. Needs to be DADA2-formatted. Click on the header to download DADA2-formatted reference databases https://benjjneb.github.io/dada2/training.html",
                type: "file",
              },
              {
                name: "fasta_file",
                btnName: "select fasta",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "Select a fasta file containing sequences that are subjected to DADA2 classifier [fasta file must be in the SELECT WORKDIR directory]",
                type: "file",
              },
              {
                name: "minBoot",
                value: 80,
                disabled: "never",
                tooltip:
                  "the minimum bootstrap confidence for assigning a taxonomic level",
                type: "slide",
                min: 1,
                max: 100,
                step: 1,
              },
              {
                name: "tryRC",
                value: false,
                disabled: "never",
                tooltip:
                  "the reverse-complement of each sequences will be used for classification if it is a better match to the reference sequences than the forward sequence",
                type: "bool",
              },
            ],
          },
          {
            tooltip:
              "assign taxonomy with BOLDigger3 (query against BOLD Systems v5 online database)",
            scriptName: "taxonomy_boldigger3.sh",
            imageName: "pipecraft/boldigger3:3.0.3",
            serviceName: "BOLDigger3",
            selected: false,
            showExtra: false,
            extraInputs: [],
            Inputs: [
              {
                name: "fasta_file",
                btnName: "select fasta",
                value: "undefined",
                disabled: "never",
                tooltip:
                  "Select a fasta file containing sequences to query against BOLD Systems v5 [fasta file must be in the SELECT WORKDIR directory]",
                type: "file",
              },
              {
                name: "database",
                value: 1,
                disabled: "never",
                tooltip:
                  "BOLD v5 database number (1-8): 1 = ANIMAL LIBRARY (PUBLIC); 2 = ANIMAL SPECIES-LEVEL LIBRARY (PUBLIC + PRIVATE); 3 = ANIMAL LIBRARY (PUBLIC + PRIVATE); 4 = VALIDATED CANADIAN ARTHROPOD LIBRARY; 5 = PLANT LIBRARY (PUBLIC); 6 = FUNGI LIBRARY (PUBLIC); 7 = ANIMAL SECONDARY MARKERS (PUBLIC); 8 = VALIDATED ANIMAL RED LIST LIBRARY",
                type: "numeric",
                rules: [(v) => (v >= 1 && v <= 8) || "ERROR: specify a value between 1 and 8"],
              },
              {
                name: "mode",
                value: 1,
                disabled: "never",
                tooltip:
                  "Operating mode (1-3): 1 = Rapid Species Search (fastest, up to 1000 seqs/batch, ~10000 seqs/hour); 2 = Genus and Species Search (200 seqs/batch); 3 = Exhaustive Search (most thorough, 100 seqs/batch)",
                type: "numeric",
                rules: [(v) => (v >= 1 && v <= 3) || "ERROR: specify a value between 1 and 3"],
              },
              {
                name: "thresholds",
                value: "97 95 90 85",
                disabled: "never",
                tooltip:
                  "Similarity thresholds (space-separated) for taxonomic levels: Species Genus Family Order [Class]. Up to 5 values. Defaults: '97 95 90 85'. Example: '99 97' sets Species=99%, Genus=97%, Family/Order/Class use defaults.",
                type: "text",
              },
            ],
          },
        ],
      },
      {
        stepName: "utilities",
        disabled: "never",
        services: [
          {
            tooltip:
              "sequence file [fasta(.gz)/fastq(.gz)] statistics per file (number of seqs, min length, average length, max length)",
            scriptName: "seqkit_stats.sh",
            imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
            serviceName: "seqkit stats",
            selected: false,
            showExtra: false,
            extraInputs: [],
            Inputs: [
              {
                name: "seqkit_stats",
                value:
                  "seqkit stats",
                disabled: "never",
                type: "link",
                tooltip: "THIS BUTTON DOES NOT DO ANYTHING! Check the box above to run seqkit stats for a files in the folder [SELECT WORKDIR] with specified file extension and press START",
              },
            ],
          },
          {
            tooltip:
              "add sequences to feature table (2nd column) from corresponding fasta file (ASVs.fasta + ASVs_table.txt -> ASVs_table_wSeqs.txt)",
            scriptName: "add_sequences_to_table.sh",
            imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
            serviceName: "add sequences to table",
            selected: false,
            showExtra: false,
            extraInputs: [],
            Inputs: [
              {
                name: "table",
                value: "undefined",
                btnName: "select table",
                disabled: "never",
                tooltip: "select a feature table (wide format, tab-delimited, features in ROWs, samples in COLUMNS)" +
                " where you need to add sequences [table file must be in the SELECT WORKDIR directory]",
                type: "file",
              },
              {
                name: "fasta_file",
                value: "undefined",
                btnName: "select fasta",
                disabled: "never",
                tooltip: "select a corresponding fasta file containing sequences that are subjected to addition to the table [fasta file must be in the SELECT WORKDIR directory]",
                type: "file",
              },
            ],
          },
          {
            tooltip: "reorient reads based on specified primer sequences",
            scriptName: "reorient_paired_end_reads.sh",
            imageName: "pipecraft/reorient:1-pc1.2.0",
            serviceName: "reorient",
            selected: false,
            showExtra: false,
            extraInputs: [],
            Inputs: [
              {
                name: "mismatches",
                value: 1,
                disabled: "never",
                tooltip: "allowed mismatches in the primer search",
                type: "numeric",
                rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
              },
              {
                name: "forward_primers",
                value: [],
                disabled: "never",
                tooltip: "specify forward primer (5'-3'); add up to 13 primers",
                type: "chip",
                iupac: true,
                rules: [(v) => v.length <= 13 || "TOO MANY PRIMERS"],
              },
              {
                name: "reverse_primers",
                value: [],
                disabled: "never",
                tooltip: "specify reverse primer (3'-5'); add up to 13 primers",
                type: "chip",
                iupac: true,
                rules: [(v) => v.length <= 13 || "TOO MANY PRIMERS"],
              },
            ],
          },

          {
            tooltip:
              "compare sequences in a fasta file with themselves using vsearch (global alignment) or BLAST (local alignment)",
            scriptName: "self_comparison.sh",
            imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
            serviceName: "self-comparison",
            selected: false,
            showExtra: false,
            extraInputs: [
              {
              name: "strand",
              items: ["both", "plus"],
              disabled: "never",
              tooltip:
                "when comparing sequences check both strands (forward and reverse complementary) or the plus (fwd) strand only",
              value: "both",
              type: "select",
            },
            ],
            Inputs: [
              {
                name: "fasta_file",
                value: "undefined",
                btnName: "select fasta",
                disabled: "never",
                tooltip: `select a fasta file containing sequences that are subjected to comparison [fasta file must be in the SELECT WORKDIR directory]`,
                type: "file",
              },
              {
                name: "method",
                items: ["vsearch", "BLAST"],
                value: "vsearch",
                disabled: "never",
                tooltip:
                  "use either 'vsearch' (global alignment) or 'BLAST' (local alignment) to make pairwise comparison. Default is 'vsearch' (--usearch_global)",
                type: "select",
              },
              {
                name: "identity",
                value: 60,
                disabled: "never",
                tooltip: `percent identity per hit. Excluding pairwise comparisons with lower sequence identity than specified threshold. If value = 0, then all sequence comparisons are attempted (note that BLAST not output pairwise comparisons with identity < 60%)`,
                type: "slide",
                min: 0,
                max: 100,
                step: 1,
              },
              {
                name: "coverage",
                value: 60,
                disabled: "never",
                tooltip: `percent query coverage per hit. Excluding pairwise comparisons with lower sequence coverage than specified threshold. If value = 0, then all sequence comparisons are attempted`,
                type: "slide",
                min: 0,
                max: 100,
                step: 1,
              },

            ],
          },
        ],
      },
    ],
    // ############################# 
    // ### pre-compile pipelines ###
    // #############################
    // # vsearch OTUs
    vsearch_OTUs: [
      {
        tooltip: "remove primers sequences from the reads",
        scriptName: "cut_primers_paired_end_reads.sh",
        imageName: "pipecraft/cutadapt:5.2-pc1.2.0",
        serviceName: "cut primers",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/quicktools.html#cut-primers",
        disabled: "never",
        selected: false,
        showExtra: false,
        extraInputs: [
          {
            name: "no_indels",
            value: true,
            disabled: "never",
            tooltip:
              "do not allow insertions or deletions is primer search. Mismatches are the only type of errors accounted in the error rate parameter",
            type: "bool",
          },
        ],
        Inputs: [
          {
            name: "forward_primers",
            value: [],
            disabled: "never",
            tooltip: "specify forward primer (5'-3'); add up to 13 primers",
            type: "chip",
            iupac: true,
            rules: [(v) => v.length <= 13 || "TOO MANY PRIMERS"],
          },
          {
            name: "reverse_primers",
            value: [],
            disabled: "never",
            tooltip: "specify reverse primer (3'-5'); add up to 13 primers",
            type: "chip",
            iupac: true,
            rules: [(v) => v.length <= 13 || "TOO MANY PRIMERS"],
          },
          {
            name: "mismatches",
            value: 1,
            disabled: "never",
            tooltip: "allowed mismatches in the primer search",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "min_overlap",
            value: 21,
            disabled: "never",
            tooltip:
              "number of overlap bases with the primer sequence. Partial matches are allowed, but short matches may occur by chance, leading to erroneously clipped bases. Specifying higher overlap than the length of primer sequnce will still clip the primer (e.g. primer length is 22 bp, but overlap is specified as 25 - this does not affect the identification and clipping of the primer as long as the match is in the specified mismatch error range)",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "seqs_to_keep",
            items: ["keep_all", "keep_only_linked"],
            value: "keep_all",
            disabled: "never",
            tooltip:
              "'keep_all' keeps the sequences where at least one primer was found (fwd or rev); recommended when cutting primers from paired-end data (unassembled), where individual R1 or R2 read lenghts are shorther than the expected amplicon length. 'keep_only_linked' = keep sequences if primers are found in both ends (fwd…rev); discards the read if both primers were not found in this read; maybe useful for single-end data",
            type: "select",
          },
          {
            name: "pair_filter",
            items: ["both", "any"],
            value: "both",
            disabled: "single_end",
            tooltip:
              "applies only for paired-end data. Option 'both' discards a read-pair when both reads do not contain a primer sequence. Option 'any' discards the read-pair when one of the reads does not contain a primer sequence",
            type: "select",
          },
        ],
      },
      {
        tooltip: "quality filtering with vsearch",
        scriptName: "quality_filtering_paired_end_vsearch.sh",
        imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
        serviceName: "quality filtering",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/quicktools.html#qfilt-vsearch",
        disabled: "never",
        selected: "always",
        showExtra: false,
        extraInputs: [
          {
            name: "max_length",
            value: null,
            disabled: "never",
            tooltip:
              "discard sequences with more than the specified number of bases (0 or empty field = no action taken). Note that if 'trunc length' setting is specified, then 'max length' SHOULD NOT be lower than 'trunc length' (otherwise all reads are discared)",
            type: "numeric",
            rules: [
              (v) =>
                (v >= 0) | (v == "") ||
                "ERROR: specify values >= 0",
            ],
          },
          {
            name: "qmin",
            value: 0,
            disabled: "never",
            tooltip:
              "the minimum quality score accepted for FASTQ files. The default is 0, which is usual for recent Sanger/Illumina 1.8+ files. Older formats may use scores between -5 and 2",
            type: "numeric",
            rules: [(v) => v >= -5 || "ERROR: specify values >= -5"],
          },
          {
            name: "maxee_rate",
            value: null,
            disabled: "never",
            tooltip:
              "discard sequences with more than the specified number of expected errors per base (0 or empty field = no action taken)",
            type: "numeric",
            rules: [
              (v) =>
                (v >= 0) | (v == "") ||
                "ERROR: specify values >=0.001",
            ],
          },
          {
            name: "truncqual",
            value: null,
            disabled: "never",
            tooltip:
              "tuncate sequences starting from the first base with the specified base quality score value or lower (0 or empty field = no action taken)",
            type: "numeric",
            rules: [
              (v) =>
                (v >= 0) | (v == "") ||
                "ERROR: specify values >=0",
            ],
          },
          {
            name: "truncee",
            value: null,
            disabled: "never",
            tooltip:
              "truncate sequences so that their total expected error is not higher than the specified value (0 or empty field = no action taken)",
            type: "numeric",
            rules: [
              (v) =>
                (v >= 0) | (v == "") ||
                "ERROR: specify values >=0.001",
            ],
          },
          {
            name: "strip_left",
            value: 0,
            disabled: "never",
            tooltip:
              "Default 0. The number of base pairs to remove from the start of each read",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "strip_right",
            value: 0,
            disabled: "never",
            tooltip:
              "Default 0. The number of nucleotides to remove from the end of each read",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
        ],
        Inputs: [
          {
            name: "maxee",
            value: 1,
            disabled: "never",
            tooltip:
              "maximum number of expected errors per sequence. Sequences with higher error rates will be discarded",
            type: "numeric",
            rules: [(v) => v >= 0.001 || "ERROR: specify values >=0.001"],
          },
          {
            name: "maxNs",
            value: 0,
            disabled: "never",
            tooltip:
              "discard sequences with more than the specified number of Ns",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "min_length",
            value: 32,
            disabled: "never",
            tooltip:
              "minimum length of the filtered output sequence. Note that if 'trunc length' setting is specified, then 'min length' SHOULD BE lower than 'trunc length' (otherwise all reads are discared)",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "trunc_length",
            value: null,
            disabled: "never",
            tooltip:
              "truncate sequences to the specified length (0 or empty field = no action taken). Shorter sequences are discarded; thus if specified, check that 'min length' setting is lower than 'trunc length' ('min length' therefore has basically no effect)",
            type: "numeric",
            rules: [
              (v) =>
                (v >= 0) | (v == "") ||
                "ERROR: specify values >= 0",
            ],
          },
          {
            name: "qmax",
            value: 41,
            disabled: "never",
            tooltip:
              "specify the maximum quality score accepted when reading FASTQ files. The default is 41, which is usual for recent Sanger/Illumina 1.8+ files. For PacBio data use 93 or see what is the maximum quality score in your data via QualityCheck module",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
        ],
      },
      {
        tooltip: "assemble paired-end reads with vsearch",
        scriptName: "assemble_paired_end_data_vsearch.sh",
        imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
        serviceName: "merge reads",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/quicktools.html#merge-vsearch",
        selected: "always",
        disabled: "single_end",
        showExtra: false,
        extraInputs: [
          {
            name: "max_diffs",
            value: 20,
            disabled: "never",
            tooltip:
              "the maximum number of non-matching nucleotides allowed in the overlap region",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "max_Ns",
            value: 0,
            disabled: "never",
            tooltip:
              "discard sequences with more than the specified number of Ns",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "max_length",
            value: 999,
            disabled: "never",
            tooltip: "maximum length of the merged sequence",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "keep_disjointed",
            value: false,
            disabled: "never",
            tooltip:
              "output reads that were not merged into separate FASTQ files",
            type: "bool",
          },
          {
            name: "fastq_qmax",
            value: 41,
            disabled: "never",
            tooltip:
              "maximum quality score accepted when reading FASTQ files. The default is 41, which is usual for recent Sanger/Illumina 1.8+ files",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
        ],
        Inputs: [
          {
            name: "min_overlap",
            value: 12,
            disabled: "never",
            tooltip: "minimum overlap between the merged reads",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "min_length",
            value: 32,
            disabled: "never",
            tooltip: "minimum length of the merged sequence",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "allow_merge_stagger",
            value: true,
            disabled: "never",
            tooltip:
              "allow to merge staggered read pairs. Staggered pairs are pairs where the 3' end of the reverse read has an overhang to the left of the 5' end of the forward read. This situation can occur when a very short fragment is sequenced",
            type: "bool",
          },
          {
            name: "include_only_R1",
            value: false,
            disabled: "never",
            tooltip:
              "include unassembled R1 reads to the set of assembled reads per sample. This may be relevant when working with e.g. ITS2 sequences, because the ITS2 region in some taxa is too long for assembly, therefore discarded completely after assembly process. Thus, including also unassembled R1 reads, partial ITS2 sequences for these taxa will be represented in the final output",
            type: "bool",
          },
        ],
      },
      {
        tooltip:
          "chimera filtering with vsearch. Untick the checkbox to skip this step",
        scriptName: "chimera_filtering_vsearch.sh",
        imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
        serviceName: "chimera filtering",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/quicktools.html#chimera-filtering",
        disabled: "never",
        selected: "always",
        showExtra: false,
        extraInputs: [
          {
            name: "abundance_skew",
            value: 2,
            disabled: "never",
            tooltip:
              "the abundance skew is used to distinguish in a threeway alignment which sequence is the chimera and which are the parents. The assumption is that chimeras appear later in the PCR amplification process and are therefore less abundant than their parents. The default value is 2.0, which means that the parents should be at least 2 times more abundant than their chimera. Any positive value equal or greater than 1.0 can be used",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "min_h",
            value: 0.28,
            disabled: "never",
            tooltip:
              "minimum score (h). Increasing this value tends to reduce the number of false positives and to decrease sensitivity. Values ranging from 0.0 to 1.0 included are accepted",
            max: 1,
            min: 0,
            step: 0.01,
            type: "slide",
          },
        ],
        Inputs: [
          {
            name: "pre_cluster",
            value: 0.97,
            disabled: "never",
            tooltip:
              "identity percentage when performing 'pre-clustering' with --cluster_size for denovo chimera filtering with --uchime_denovo",
            max: 1,
            min: 0,
            step: 0.01,
            type: "slide",
          },
          {
            name: "min_unique_size",
            value: 1,
            disabled: "never",
            tooltip:
              "minimum amount of a unique sequences in a fasta file. If value = 1, then no sequences are discarded after dereplication; if value = 2, then sequences, which are represented only once in a given file are discarded; and so on",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "denovo",
            value: true,
            disabled: "never",
            tooltip:
              "if TRUE, then perform denovo chimera filtering with --uchime_denovo",
            type: "bool",
          },
          {
            name: "reference_based",
            active: false,
            btnName: "select file",
            value: "undefined",
            disabled: "never",
            tooltip:
              "perform reference database based chimera filtering with --uchime_ref. If denovo = TRUE, then reference based chimera filtering will be performed after denovo",
            type: "boolfile",
          },
        ],
      },
      {
        tooltip:
          "if data set consists of ITS sequences; identify and extract the ITS regions using ITSx. Select appropriate ITSx output region for CLUSTERING after the process is finished",
        scriptName: "ITS_extractor.sh",
        imageName: "pipecraft/itsx:1.1.3-pc1.2.0",
        serviceName: "itsx",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/quicktools.html#id17",
        disabled: "never",
        selected: false,
        showExtra: false,
        extraInputs: [
          {
            name: "e_value",
            value: (0.01).toExponential(),
            disabled: "never",
            tooltip:
              "domain E-value cutoff a sequence must obtain in the HMMER-based step to be included in the output. Here, the defaul 1e-2 = 0.01 (more relaxed compared with the default ITSx [1e-5])",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "scores",
            value: 0,
            disabled: "never",
            tooltip:
              "domain score cutoff that a sequence must obtain in the HMMER-based step to be included in the output",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "domains",
            value: 2,
            disabled: "never",
            tooltip:
              "the minimum number of domains (different HMM gene profiles) that must match a sequence for it to be included in the output (detected as an ITS sequence). Setting the value lower than two will increase the number of false positives, while increasing it above two will decrease ITSx detection abilities on fragmentary data",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "complement",
            value: true,
            disabled: "never",
            tooltip:
              "if TRUE, ITSx checks both DNA strands for matches to HMM-profiles",
            type: "bool",
          },
          {
            name: "only_full",
            value: false,
            disabled: "never",
            tooltip:
              "If TRUE, the output is limited to full-length ITS1 and ITS2 regions only",
            type: "bool",
          },
          {
            name: "truncate",
            value: true,
            disabled: "never",
            tooltip:
              "if TRUE, ITSx removes ends of ITS sequences if they are outside of the ITS region. If off, the whole input sequence is saved when ITS region is detected",
            type: "bool",
          },
        ],
        Inputs: [
          {
            name: "organisms",
            items: [
              "all",
              "alveolata",
              "bryophyta",
              "bacillariophyta",
              "amoebozoa",
              "euglenozoa",
              "fungi",
              "chlorophyta",
              "rhodophyta",
              "phaeophyceae",
              "marchantiophyta",
              "metazoa",
              "oomycota",
              "haptophyceae",
              "raphidophyceae",
              "rhizaria",
              "synurophyceae",
              "tracheophyta",
              "eustigmatophyceae",
              "apusozoa",
              "parabasalia",
            ],
            value: ["fungi"],
            disabled: "never",
            tooltip:
              "set of profiles to use for the search. Can be used to restrict the search to only a few organism groups types to save time, if one or more of the origins are not relevant to the dataset under study",
            type: "combobox",
          },
          {
            name: "regions",
            items: ["all", "SSU", "ITS1", "5.8S", "ITS2", "LSU"],
            value: ["all"],
            disabled: "never",
            tooltip:
              "ITS regions to output (note that 'all' will output also full ITS region [ITS1-5.8S-ITS2])",
            type: "combobox",
          },
          {
            name: "partial",
            value: 50,
            disabled: "never",
            tooltip:
              "if larger than 0, ITSx will save additional FASTA-files for full and partial ITS sequences longer than the specified cutoff value. If his setting is left to 0 (zero), it means OFF",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "region_for_clustering",
            items: ["full_ITS", "SSU", "ITS1", "5.8S", "ITS2", "LSU"],
            value: "ITS2",
            disabled: "never",
            tooltip:
              "specify region for clustering at NEXT STEP (because multiple output folders are generated during this process)",
            type: "select",
          },
          {
            name: "cluster_full_and_partial",
            value: true,
            disabled: "never",
            tooltip:
              `if setting 'partial' is not 0, then at the NEXT STEP cluster 'full and partial' 
              (e.g.) ITS2 reads (dir /ITS2/full_and_partial). If OFF, then cluster only full ITS2 reads`,
            type: "bool",
          },
        ],
      },
      {
        tooltip: "cluster reads to OTUs with vsearch",
        scriptName: "clustering_vsearch.sh",
        imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
        serviceName: "clustering",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/quicktools.html#clustering-vsearch",
        disabled: "never",
        selected: "always",
        showExtra: false,
        extraInputs: [
          {
            name: "similarity_type",
            items: ["0", "1", "2", "3", "4"],
            value: "2",
            disabled: "never",
            tooltip: "pairwise sequence identity definition (--iddef)",
            type: "select",
          },
          {
            name: "sequence_sorting",
            items: ["size", "length", "no"],
            value: "size",
            disabled: "never",
            tooltip:
              'size = sort the sequences by decreasing abundance; "length" = sort the sequences by decreasing length (--cluster_fast); "no" = do not sort sequences (--cluster_smallmem --usersort)',
            type: "select",
          },
          {
            name: "centroid_type",
            items: ["similarity", "abundance"],
            value: "similarity",
            disabled: "never",
            tooltip:
              '"similarity" = assign representative sequence to the closest (most similar) centroid (distance-based greedy clustering); "abundance" = assign representative sequence to the most abundant centroid (abundance-based greedy clustering; --sizeorder), --maxaccepts should be > 1',
            type: "select",
          },
          {
            name: "maxaccepts",
            value: 1,
            disabled: "never",
            tooltip:
              "maximum number of hits to accept before stopping the search (should be > 1 for abundance-based selection of centroids [centroid type])",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "mask",
            items: ["dust", "none"],
            value: "dust",
            disabled: "never",
            tooltip:
              'mask regions in sequences using the "dust" method, or do not mask ("none")',
            type: "select",
          },
        ],
        Inputs: [
          {
            name: "OTU_type",
            items: ["centroid", "consout"],
            disabled: "never",
            tooltip:
              '"centroid" = output centroid sequences; "consout" = output consensus sequences',
            value: "centroid",
            type: "select",
          },
          {
            name: "similarity_threshold",
            value: 0.97,
            disabled: "never",
            tooltip:
              "define OTUs based on the sequence similarity threshold; 0.97 = 97% similarity threshold",
            max: 1,
            min: 0,
            step: 0.01,
            type: "slide",
          },
          {
            name: "strands",
            items: ["both", "plus"],
            disabled: "never",
            tooltip:
              "when comparing sequences with the cluster seed, check both strands (forward and reverse complementary) or the plus strand only",
            value: "both",
            type: "select",
          },
          {
            name: "remove_singletons",
            value: false,
            disabled: "never",
            tooltip:
              "remove singleton OTUs (e.g., if TRUE, then OTUs with only one sequence will be discarded)",
            type: "bool",
          },
        ],
      },
      {
        tooltip: "Filter tag-jumps and/or filter OTUs by length",
        scriptName: "curate_table_wf.sh",
        imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
        serviceName: "curate OTU table",
        manualLink:
          "empty",
        disabled: "never",
        selected: true,
        showExtra: false,
        extraInputs: [],
        Inputs: [
          {
            name: "f_value",
            value: 0.03,
            max: 0.4,
            min: 0,
            step: 0.01,
            disabled: "never",
            tooltip:
              "for filtering tag-jumps; f-parameter of UNCROSS2, which defines the expected tag-jumps rate. Default is 0.03 (equivalent to 3%). A higher value enforces stricter filtering. Value 0 means OFF, no tag-jumps filtering",
            type: "slide",
            rules: [],
            onChange: (service, value) => {
              const p_value = service.Inputs.find(input => input.name === "p_value").value;
              if (Number(value) === 0 && Number(p_value) <= 0) {
                service.selected = false;
              }
            },
          },
          {
            name: "p_value", 
            value: 1,
            disabled: "never",
            tooltip:
              "for filtering tag-jumps; p-parameter, which controls the severity of tag-jump removal. It adjusts the exponent in the UNCROSS formula. Default is 1. Opt for 0.5 or 0.3 to steepen the curve. Value 0 means OFF, no tag-jumps filtering",
            type: "numeric",
            rules: [(v) => v > 0 || "OFF. Turn ON with > 0.01"],
            onChange: (service, value) => {
              const f_value = service.Inputs.find(input => input.name === "f_value").value;
              if (Number(value) <= 0 && Number(f_value) === 0) {
                service.selected = false;
              }
            },
          },
          {
            name: "min_length",
            value: 32,
            disabled: "never",
            tooltip:
              "discard OTUs that are shorter than specified value (in base pairs). Value 0 means OFF, no filtering by min length",
            type: "numeric",
            rules: [(v) => v > 0 || "OFF. Turn ON with values > 0"],
            onChange: (service, value) => {
              const allOthersOff =
                service.Inputs.find(input => input.name == "max_length").value == 0 &&
                service.Inputs.find(input => input.name == "f_value").value == 0 &&
                service.Inputs.find(input => input.name == "p_value").value == 0;
              
              if (value == 0 && allOthersOff) {
                service.selected = false;
              }
            },
          },
          {
            name: "max_length",
            value: 0,
            disabled: "never",
            tooltip:
              "discard OTUs that are longer than specified value (in base pairs). Value 0 means OFF, no filtering by max length",
            type: "numeric",
            rules: [(v) => v > 0 || "OFF. Turn ON with values > 0"],
            onChange: (service, value) => {
              const allOthersOff =
                service.Inputs.find(input => input.name == "min_length").value == 0 &&
                service.Inputs.find(input => input.name == "f_value").value == 0 &&
                service.Inputs.find(input => input.name == "p_value").value == 0;
              
              if (value == 0 && allOthersOff) {
                service.selected = false;
              }
            },
          },
        ],
      },
      {
        tooltip: "Merge sequencing runs if working with multuple runs in the 'multiRunDir' directory. \
        Samples with the same name across runs are not merged together.",
        scriptName: "merge_runs_vsearch_wf.sh",
        imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0', 
        serviceName: "Merge sequencing runs",
        manualLink: "https://pipecraft2-manual.readthedocs.io/en/latest/pre-defined_pipelines.html#merge-sequencing-runs",
        disabled: "never",
        selected: false,
        showExtra: false,
        extraInputs: [],
        Inputs: [
          {
            name: "merge_runs",
            value: true,
            disabled: "never",
            tooltip: "Merge sequencing runs if working with multuple runs in the 'multiRunDir' directory",
            type: "bool",
            onChange: (state, value) => {
              // When merge_runs is set to false, also set service selection to false
              if (!value) {
                state.selected = false;
              }
              else {
                state.selected = true;
              }
            }
          },
        ],
      },
    ],

    // # UNOISE ASVs 
    UNOISE_ASVs: [
      {
        tooltip: "remove primers sequences from the reads",
        scriptName: "cut_primers_paired_end_reads.sh",
        imageName: "pipecraft/cutadapt:5.2-pc1.2.0",
        serviceName: "cut primers",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/quicktools.html#cut-primers",
        disabled: "never",
        selected: false,
        showExtra: false,
        extraInputs: [
          {
            name: "no_indels",
            value: true,
            disabled: "never",
            tooltip:
              "do not allow insertions or deletions is primer search. Mismatches are the only type of errors accounted in the error rate parameter",
            type: "bool",
          },
        ],
        Inputs: [
          {
            name: "forward_primers",
            value: [],
            disabled: "never",
            tooltip: "specify forward primer (5'-3'); add up to 13 primers",
            type: "chip",
            iupac: true,
            rules: [(v) => v.length <= 13 || "TOO MANY PRIMERS"],
          },
          {
            name: "reverse_primers",
            value: [],
            disabled: "never",
            tooltip: "specify reverse primer (3'-5'); add up to 13 primers",
            type: "chip",
            iupac: true,
            rules: [(v) => v.length <= 13 || "TOO MANY PRIMERS"],
          },
          {
            name: "mismatches",
            value: 1,
            disabled: "never",
            tooltip: "allowed mismatches in the primer search",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "min_overlap",
            value: 21,
            disabled: "never",
            tooltip:
              "number of overlap bases with the primer sequence. Partial matches are allowed, but short matches may occur by chance, leading to erroneously clipped bases. Specifying higher overlap than the length of primer sequnce will still clip the primer (e.g. primer length is 22 bp, but overlap is specified as 25 - this does not affect the identification and clipping of the primer as long as the match is in the specified mismatch error range)",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "seqs_to_keep",
            items: ["keep_all", "keep_only_linked"],
            value: "keep_all",
            disabled: "never",
            tooltip:
              "'keep_all' keeps the sequences where at least one primer was found (fwd or rev); recommended when cutting primers from paired-end data (unassembled), where individual R1 or R2 read lenghts are shorther than the expected amplicon length. 'keep_only_linked' = keep sequences if primers are found in both ends (fwd…rev); discards the read if both primers were not found in this read; maybe useful for single-end data",
            type: "select",
          },
          {
            name: "pair_filter",
            items: ["both", "any"],
            value: "both",
            disabled: "single_end",
            tooltip:
              "applies only for paired-end data. Option 'both' discards a read-pair when both reads do not contain a primer sequence. Option 'any' discards the read-pair when one of the reads does not contain a primer sequence",
            type: "select",
          },
        ],
      },
      {
        tooltip: "quality filtering with vsearch",
        scriptName: "quality_filtering_paired_end_vsearch.sh",
        imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
        serviceName: "quality filtering",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/quicktools.html#qfilt-vsearch",
        disabled: "never",
        selected: "always",
        showExtra: false,
        extraInputs: [
          {
            name: "max_length",
            value: null,
            disabled: "never",
            tooltip:
              "discard sequences with more than the specified number of bases (0 or empty field = no action taken). Note that if 'trunc length' setting is specified, then 'max length' SHOULD NOT be lower than 'trunc length' (otherwise all reads are discared)",
            type: "numeric",
            rules: [
              (v) =>
                (v >= 0) | (v == "") ||
                "ERROR: specify values >= 0",
            ],
          },
          {
            name: "qmin",
            value: 0,
            disabled: "never",
            tooltip:
              "the minimum quality score accepted for FASTQ files. The default is 0, which is usual for recent Sanger/Illumina 1.8+ files. Older formats may use scores between -5 and 2",
            type: "numeric",
            rules: [(v) => v >= -5 || "ERROR: specify values >= -5"],
          },
          {
            name: "maxee_rate",
            value: null,
            disabled: "never",
            tooltip:
              "discard sequences with more than the specified number of expected errors per base (0 or empty field = no action taken)",
            type: "numeric",
            rules: [
              (v) =>
                (v >= 0) | (v == "") ||
                "ERROR: specify values >=0.001",
            ],
          },
          {
            name: "truncqual",
            value: null,
            disabled: "never",
            tooltip:
              "tuncate sequences starting from the first base with the specified base quality score value or lower (0 or empty field = no action taken)",
            type: "numeric",
            rules: [
              (v) =>
                (v >= 0) | (v == "") ||
                "ERROR: specify values >=0",
            ],
          },
          {
            name: "truncee",
            value: null,
            disabled: "never",
            tooltip:
              "truncate sequences so that their total expected error is not higher than the specified value (0 or empty field = no action taken)",
            type: "numeric",
            rules: [
              (v) =>
                (v >= 0) | (v == "") ||
                "ERROR: specify values >=0.001",
            ],
          },
          {
            name: "strip_left",
            value: 0,
            disabled: "never",
            tooltip:
              "Default 0. The number of base pairs to remove from the start of each read",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "strip_right",
            value: 0,
            disabled: "never",
            tooltip:
              "Default 0. The number of nucleotides to remove from the end of each read",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
        ],
        Inputs: [
          {
            name: "maxee",
            value: 1,
            disabled: "never",
            tooltip:
              "maximum number of expected errors per sequence. Sequences with higher error rates will be discarded",
            type: "numeric",
            rules: [(v) => v >= 0.001 || "ERROR: specify values >=0.001"],
          },
          {
            name: "maxNs",
            value: 0,
            disabled: "never",
            tooltip:
              "discard sequences with more than the specified number of Ns",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "min_length",
            value: 32,
            disabled: "never",
            tooltip:
              "minimum length of the filtered output sequence. Note that if 'trunc length' setting is specified, then 'min length' SHOULD BE lower than 'trunc length' (otherwise all reads are discared)",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "trunc_length",
            value: null,
            disabled: "never",
            tooltip:
              "truncate sequences to the specified length (0 or empty field = no action taken). Shorter sequences are discarded; thus if specified, check that 'min length' setting is lower than 'trunc length' ('min length' therefore has basically no effect)",
            type: "numeric",
            rules: [
              (v) =>
                (v >= 0) | (v == "") ||
                "ERROR: specify values >= 0",
            ],
          },
          {
            name: "qmax",
            value: 41,
            disabled: "never",
            tooltip:
              "specify the maximum quality score accepted when reading FASTQ files. The default is 41, which is usual for recent Sanger/Illumina 1.8+ files. For PacBio data use 93 or see what is the maximum quality score in your data via QualityCheck module",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
        ],
      },
      {
        tooltip: "assemble paired-end reads with vsearch",
        scriptName: "assemble_paired_end_data_vsearch.sh",
        imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
        serviceName: "merge reads",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/quicktools.html#merge-vsearch",
        selected: "always",
        disabled: "single_end",
        showExtra: false,
        extraInputs: [
          {
            name: "max_diffs",
            value: 20,
            disabled: "never",
            tooltip:
              "the maximum number of non-matching nucleotides allowed in the overlap region",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "max_Ns",
            value: 0,
            disabled: "never",
            tooltip:
              "discard sequences with more than the specified number of Ns",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "max_length",
            value: 999,
            disabled: "never",
            tooltip: "maximum length of the merged sequence",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "keep_disjointed",
            value: false,
            disabled: "never",
            tooltip:
              "output reads that were not merged into separate FASTQ files",
            type: "bool",
          },
          {
            name: "fastq_qmax",
            value: 41,
            disabled: "never",
            tooltip:
              "maximum quality score accepted when reading FASTQ files. The default is 41, which is usual for recent Sanger/Illumina 1.8+ files",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
        ],
        Inputs: [
          {
            name: "min_overlap",
            value: 12,
            disabled: "never",
            tooltip: "minimum overlap between the merged reads",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "min_length",
            value: 32,
            disabled: "never",
            tooltip: "minimum length of the merged sequence",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "allow_merge_stagger",
            value: true,
            disabled: "never",
            tooltip:
              "allow to merge staggered read pairs. Staggered pairs are pairs where the 3' end of the reverse read has an overhang to the left of the 5' end of the forward read. This situation can occur when a very short fragment is sequenced",
            type: "bool",
          },
          {
            name: "include_only_R1",
            value: false,
            disabled: "never",
            tooltip:
              "include unassembled R1 reads to the set of assembled reads per sample. This may be relevant when working with e.g. ITS2 sequences, because the ITS2 region in some taxa is too long for assembly, therefore discarded completely after assembly process. Thus, including also unassembled R1 reads, partial ITS2 sequences for these taxa will be represented in the final output",
            type: "bool",
          },
        ],
      },
      {
        tooltip:
          "if data set consists of ITS sequences; identify and extract the ITS regions using ITSx. Select appropriate ITSx output region for UNOISE after the process is finished",
        scriptName: "ITS_extractor.sh",
        imageName: "pipecraft/itsx:1.1.3-pc1.2.0",
        serviceName: "itsx",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/quicktools.html#id17",
        disabled: "never",
        selected: false,
        showExtra: false,
        extraInputs: [
          {
            name: "e_value",
            value: (0.01).toExponential(),
            disabled: "never",
            tooltip:
              "domain E-value cutoff a sequence must obtain in the HMMER-based step to be included in the output. Here, the defaul 1e-2 = 0.01 (more relaxed compared with the default ITSx [1e-5])",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "scores",
            value: 0,
            disabled: "never",
            tooltip:
              "domain score cutoff that a sequence must obtain in the HMMER-based step to be included in the output",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "domains",
            value: 2,
            disabled: "never",
            tooltip:
              "the minimum number of domains (different HMM gene profiles) that must match a sequence for it to be included in the output (detected as an ITS sequence). Setting the value lower than two will increase the number of false positives, while increasing it above two will decrease ITSx detection abilities on fragmentary data",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "complement",
            value: true,
            disabled: "never",
            tooltip:
              "if TRUE, ITSx checks both DNA strands for matches to HMM-profiles",
            type: "bool",
          },
          {
            name: "only_full",
            value: false,
            disabled: "never",
            tooltip:
              "If TRUE, the output is limited to full-length ITS1 and ITS2 regions only",
            type: "bool",
          },
          {
            name: "truncate",
            value: true,
            disabled: "never",
            tooltip:
              "if TRUE, ITSx removes ends of ITS sequences if they are outside of the ITS region. If off, the whole input sequence is saved when ITS region is detected",
            type: "bool",
          },
        ],
        Inputs: [
          {
            name: "organisms",
            items: [
              "all",
              "alveolata",
              "bryophyta",
              "bacillariophyta",
              "amoebozoa",
              "euglenozoa",
              "fungi",
              "chlorophyta",
              "rhodophyta",
              "phaeophyceae",
              "marchantiophyta",
              "metazoa",
              "oomycota",
              "haptophyceae",
              "raphidophyceae",
              "rhizaria",
              "synurophyceae",
              "tracheophyta",
              "eustigmatophyceae",
              "apusozoa",
              "parabasalia",
            ],
            value: ["fungi"],
            disabled: "never",
            tooltip:
              "set of profiles to use for the search. Can be used to restrict the search to only a few organism groups types to save time, if one or more of the origins are not relevant to the dataset under study",
            type: "combobox",
          },
          {
            name: "regions",
            items: ["all", "SSU", "ITS1", "5.8S", "ITS2", "LSU"],
            value: ["all"],
            disabled: "never",
            tooltip:
              "ITS regions to output (note that 'all' will output also full ITS region [ITS1-5.8S-ITS2])",
            type: "combobox",
          },
          {
            name: "partial",
            value: 50,
            disabled: "never",
            tooltip:
              "if larger than 0, ITSx will save additional FASTA-files for full and partial ITS sequences longer than the specified cutoff value. If his setting is left to 0 (zero), it means OFF",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "region_for_clustering",
            items: ["full_ITS", "SSU", "ITS1", "5.8S", "ITS2", "LSU"],
            value: "ITS2",
            disabled: "never",
            tooltip:
              "specify region for next step, UNOISE (because multiple output folders are generated during this process)",
            type: "select",
          },
          {
            name: "cluster_full_and_partial",
            value: true,
            disabled: "never",
            tooltip:
              "if setting 'partial' is not 0, then at the NEXT STEP cluster 'full and partial' (e.g.) ITS2 reads (dir /ITS2/full_and_partial). If OFF, then cluster only full ITS2 reads",
            type: "bool",
          },
        ],
      },
      {
        scriptName: "clustering_unoise.sh",
        tooltip:
          "cluster reads with vsearch --cluster_unoise (and optionally remove chimeras with --uchime3_denovo)",
        imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
        serviceName: "unoise3",
        disabled: "never",
        selected: "always",
        showExtra: false,
        extraInputs: [
          {
            name: "unoise_alpha",
            value: 2.0,
            disabled: "never",
            tooltip:
              "default = 2.0. alpha parameter to the vsearch --cluster_unoise command",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "denoise_level",
            items: ["global", "individual"],
            value: "global",
            disabled: "never",
            tooltip:
              "at which level to perform denoising; global = by pooling samples, individual = independently for each sample (if samples are denoised individually, reducing minsize to 4 may be more reasonable for higher sensitivity)",
            type: "select",
          },
          {
            name: "abskew",
            value: 16,
            disabled: "never",
            tooltip:
              "the abundance skew of chimeric sequences in comparsion with parental sequences (by default, parents should be at least 16 times more abundant than their chimera)",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "similarity_type",
            items: ["0", "1", "2", "3", "4"],
            value: "2",
            disabled: "never",
            tooltip: "pairwise sequence identity definition (--iddef)",
            type: "select",
          },
          {
            name: "maxaccepts",
            value: 1,
            disabled: "never",
            tooltip:
              "maximum number of hits to accept before stopping the search",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "maxrejects",
            value: 32,
            disabled: "never",
            tooltip:
              "maximum number of non-matching target sequences to consider before stopping the search",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "mask",
            items: ["dust", "none"],
            value: "dust",
            disabled: "never",
            tooltip:
              'mask regions in sequences using the "dust" method, or do not mask ("none").',
            type: "select",
          },
        ],
        Inputs: [
          // disabling zOTUs clustering to OTUs for v1.1.0. Number of sequences in OTU table does not match with the seqs in zOTU table (but they should match)
          // {
          //   name: "similarity_threshold",
          //   value: 1,
          //   disabled: "never",
          //   tooltip:
          //     "similarity threshold to further cluster zOTUs. If similarity_threshold = 1, no OTU clustering will be performed, and only zOTUs will be outputted",
          //   max: 1,
          //   min: 0.65,
          //   step: 0.01,
          //   type: "slide",
          // },
          {
            name: "strands",
            items: ["both", "plus"],
            disabled: "never",
            tooltip:
              "when comparing sequences with the cluster seed, check both strands (forward and reverse complementary) or the plus strand only",
            value: "both",
            type: "select",
          },
          {
            name: "minsize",
            value: 8,
            disabled: "never",
            tooltip: "minimum abundance of sequences for denoising",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "remove_chimeras",
            value: true,
            disabled: "never",
            tooltip: "perform chimera removal with UCHIME3 de novo algoritm",
            type: "bool",
          },
        ],
      },
      {
        tooltip: "Filter tag-jumps and/or filter zOTUs by length (if zOTUs are clustered to OTUs in the clustering step, then this step will be applied also to the OTUs)",
        scriptName: "curate_table_wf.sh",
        imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
        serviceName: "curate OTU table",
        manualLink:
          "empty",
        disabled: "never",
        selected: true,
        showExtra: false,
        extraInputs: [],
        Inputs: [
          {
            name: "f_value",
            value: 0.03,
            max: 0.4,
            min: 0,
            step: 0.01,
            disabled: "never",
            tooltip:
              "for filtering tag-jumps; f-parameter of UNCROSS2, which defines the expected tag-jumps rate. Default is 0.03 (equivalent to 3%). A higher value enforces stricter filtering. Value 0 means OFF, no tag-jumps filtering",
            type: "slide",
            rules: [],
            onChange: (service, value) => {
              const p_value = service.Inputs.find(input => input.name === "p_value").value;
              if (Number(value) === 0 && Number(p_value) <= 0) {
                service.selected = false;
              }
            },
          },
          {
            name: "p_value", 
            value: 1,
            disabled: "never",
            tooltip:
              "for filtering tag-jumps; p-parameter, which controls the severity of tag-jump removal. It adjusts the exponent in the UNCROSS formula. Default is 1. Opt for 0.5 or 0.3 to steepen the curve. Value 0 means OFF, no tag-jumps filtering",
            type: "numeric",
            rules: [(v) => v > 0 || "OFF. Turn ON with > 0.01"],
            onChange: (service, value) => {
              const f_value = service.Inputs.find(input => input.name === "f_value").value;
              if (Number(value) <= 0 && Number(f_value) === 0) {
                service.selected = false;
              }
            },
          },
          {
            name: "min_length",
            value: 32,
            disabled: "never",
            tooltip:
              "discard OTUs that are shorter than specified value (in base pairs). Value 0 means OFF, no filtering by min length",
            type: "numeric",
            rules: [(v) => v > 0 || "OFF. Turn ON with values > 0"],
            onChange: (service, value) => {
              const allOthersOff =
                service.Inputs.find(input => input.name == "max_length").value == 0 &&
                service.Inputs.find(input => input.name == "f_value").value == 0 &&
                service.Inputs.find(input => input.name == "p_value").value == 0;
              
              if (value == 0 && allOthersOff) {
                service.selected = false;
              }
            },
          },
          {
            name: "max_length",
            value: 0,
            disabled: "never",
            tooltip:
              "discard OTUs that are longer than specified value (in base pairs). Value 0 means OFF, no filtering by max length",
            type: "numeric",
            rules: [(v) => v > 0 || "OFF. Turn ON with values > 0"],
            onChange: (service, value) => {
              const allOthersOff =
                service.Inputs.find(input => input.name == "min_length").value == 0 &&
                service.Inputs.find(input => input.name == "f_value").value == 0 &&
                service.Inputs.find(input => input.name == "p_value").value == 0;
              
              if (value == 0 && allOthersOff) {
                service.selected = false;
              }
            },
          },
        ],
      },
      {
        tooltip: "Merge sequencing runs if working with multuple runs in the 'multiRunDir' directory. \
        Samples with the same name across runs are not merged together",
        scriptName: "merge_runs_unoise_wf.sh",
        imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0', 
        serviceName: "Merge sequencing runs",
        manualLink: "https://pipecraft2-manual.readthedocs.io/en/latest/pre-defined_pipelines.html#merge-sequencing-runs",
        disabled: "never",
        selected: false,
        showExtra: false,
        extraInputs: [],
        Inputs: [
          {
            name: "merge_runs",
            value: true,
            disabled: "never",
            tooltip: "Merge sequencing runs if working with multuple runs in the 'multiRunDir' directory",
            type: "bool",
            onChange: (state, value) => {
              // When merge_runs is set to false, also set service selection to false
              if (!value) {
                state.selected = false;
              }
              else {
                state.selected = true;
              }
            }
          },
        ],
      },
      
    ],
    // Metaworks_COI: [
    //   {
    //     tooltip:
    //       "MetaWorks v1.12.0 ASVs workflow for Illumina (paired-end) COI amplicons",
    //     scriptName: "metaworks_paired_end_ASV.sh",
    //     imageName: "pipecraft/metaworks:1.12.0",
    //     serviceName: "metaworks_COI",
    //     disabled: "never",
    //     selected: "always",
    //     showExtra: false,
    //     extraInputs: [
    //       {
    //         name: "quality_cutoff",
    //         value: 13,
    //         disabled: "never",
    //         tooltip:
    //           "Assemble paired-end reads setting. Phred score quality cutoff (default 20)",
    //         type: "numeric",
    //         rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
    //       },
    //       {
    //         name: "min_overlap",
    //         value: 25,
    //         disabled: "never",
    //         tooltip:
    //           "Assemble paired-end reads setting. Minimum overlap (bp) length between R1 and R2 reads when merging reads",
    //         type: "numeric",
    //         rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
    //       },
    //       {
    //         name: "match_fraction",
    //         value: 0.9,
    //         disabled: "never",
    //         tooltip:
    //           "Assemble paired-end reads setting. Minimum fraction of matching overlap (default 0.90) when merging reads",
    //         type: "numeric",
    //         rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
    //       },
    //       {
    //         name: "mismatch_fraction",
    //         value: [0.02],
    //         disabled: "never",
    //         tooltip:
    //           "Assemble paired-end reads setting. Maximum fraction of mismatches allowed in overlap (default 0.02) when merging reads",
    //         type: "numeric",
    //         rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
    //       },
    //       {
    //         name: "primer_mismatch",
    //         value: 1,
    //         disabled: "never",
    //         tooltip:
    //           "CUT PRIMERS setting. Maximum number of mismatches when searching and clipping primers",
    //         type: "numeric",
    //         rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
    //       },
    //       {
    //         name: "primer_overlap",
    //         value: 15,
    //         disabled: "never",
    //         tooltip:
    //           "CUT_PRIMERS setting. Minimum overlap to primer sequence when searching and clipping primers",
    //         type: "numeric",
    //         rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
    //       },
    //       {
    //         name: "min_seq_len",
    //         value: 150,
    //         disabled: "never",
    //         tooltip:
    //           "CUT_PRIMERS setting. Minimum sequence length (bp) to retain after trimming primers",
    //         type: "numeric",
    //         rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
    //       },
    //       {
    //         name: "qual_cutoff_3end",
    //         value: 20,
    //         disabled: "never",
    //         tooltip:
    //           "QUALITY FILT setting. Phred quality score cutoffs at the 3' end during quality filtering",
    //         type: "numeric",
    //         rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
    //       },
    //       {
    //         name: "qual_cutoff_5end",
    //         value: 20,
    //         disabled: "never",
    //         tooltip:
    //           "QUALITY FILT setting. Phred quality score cutoffs at the 5' end during quality filtering",
    //         type: "numeric",
    //         rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
    //       },
    //       {
    //         name: "maxNs",
    //         value: 0,
    //         disabled: "never",
    //         tooltip: "QUALITY FILT setting. Maximum number of Ns in the read",
    //         type: "numeric",
    //         rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
    //       },
    //       // denoise
    //       {
    //         name: "minsize",
    //         value: 8,
    //         disabled: "never",
    //         tooltip:
    //           "UNOISE denoising setting. minimum number of reads per cluster to retain (default 8)",
    //         type: "numeric",
    //         rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
    //       },
    //       {
    //         name: "pseudogene_filtering",
    //         value: true,
    //         disabled: "never",
    //         tooltip:
    //           "Filter out putative pseudogenes based on unusually short/long open reading frames (uses ORFfinder)",
    //         type: "bool",
    //       },
    //       {
    //         name: "genetic_code",
    //         items: ["1", "2", "5"],
    //         value: "5",
    //         disabled: "never",
    //         tooltip:
    //           "Pseudogene filtering setting. Genetic code translation table: 1 = standard code (use for rbcL); 2 = vertebrate mitochondrial (use for COI if targeting vertebrates); 5 = invertebrate mitochondrial (use for COI if targeting invertebrates)",
    //         type: "select",
    //       },
    //       {
    //         name: "orf_len",
    //         value: 75,
    //         disabled: "never",
    //         tooltip:
    //           "Pseudogene filtering setting. Minimum length of an open reading frame",
    //         type: "numeric",
    //         rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
    //       },
    //     ],
    //     Inputs: [
    //       {
    //         name: "filename_structure",
    //         value: ["{sample}.R{read}"],
    //         disabled: "single_end",
    //         tooltip:
    //           "specify the sample filename structure. E.g. 'mysample1.R1.fastq' = {sample}.R{read}; 'mysample1_L001_R1_001.fastq' = {sample}_L001_R{read}_001",
    //         type: "chip",
    //         rules: [(v) => v.length <= 1 || "ADD ONLY ONE IDENTIFIER"],
    //       },
    //       // {
    //       //   name: "marker",
    //       //   items: [
    //       //     "16S",
    //       //     "18S_eukaryota",
    //       //     "18S_diatom",
    //       //     "12S_fish",
    //       //     "12S_vertebrate",
    //       //     "ITS_fungi",
    //       //     "28S_fungi",
    //       //     "rbcL_eukaryota",
    //       //     "rbcL_diatom",
    //       //     "rbcL_landPlant",
    //       //     "ITS_plants",
    //       //     "COI",
    //       //   ],
    //       //   value: "COI",
    //       //   disabled: "never",
    //       //   tooltip: "Which marker classifier will you be using?",
    //       //   type: "select",
    //       // },
    //       // {
    //       //   name: "ITS_region",
    //       //   items: ["ITS1", "ITS2"],
    //       //   value: "ITS2",
    //       //   disabled: "never",
    //       //   tooltip:
    //       //     "when marker = ITS, specify which region to extract with ITSx (if using other marker, then this setting is ignored)",
    //       //   type: "select",
    //       // },
    //       {
    //         name: "forward_primers",
    //         value: ["GGWACWGGWTGAACWGTWTAYCCYCC"],
    //         disabled: "never",
    //         tooltip: "specify forward primer (5'-3'); add up to 13 primers",
    //         type: "chip",
    //         iupac: true,
    //         rules: [(v) => v.length <= 13 || "TOO MANY PRIMERS"],
    //       },
    //       {
    //         name: "reverse_primers",
    //         value: ["TANACYTCNGGRTGNCCRAARAAYCA"],
    //         disabled: "never",
    //         tooltip: "specify reverse primer (3'-5'); add up to 13 primers",
    //         type: "chip",
    //         iupac: true,
    //         rules: [(v) => v.length <= 13 || "TOO MANY PRIMERS"],
    //       },
    //       {
    //         name: "database",
    //         btnName: "select RDP db",
    //         value: "undefined",
    //         disabled: "never",
    //         tooltip:
    //           "RDP-trained reference database for the RDP classifier. Click on the header to download trained reference databases the RDP classifier, link MetaWorks user guide: https://terrimporter.github.io/MetaWorksSite/#classifier_table",
    //         type: "file",
    //       },
    //     ],
    //   },
    // ],
    // # OptimOTU
    OptimOTU: [
      {
        tooltip: "Specify target taxa and sequence orientation",
        scriptName:"xxx.sh",
        imageName: OPTIMOTU_IMAGE,
        serviceName: "target taxa and sequence orientation",
        manualLink: "https://pipecraft2-manual.readthedocs.io/en/latest/pre-defined_pipelines.html#target-taxa-and-sequence-orientation",
        disabled: "never",
        selected: "always",
        showExtra: false,
        extraInputs: [],
        Inputs: [
          {
            name: "target_taxa",
            items: ["fungi", "metazoa"],
            value: "fungi",
            disabled: "never",
            tooltip: `fungi = target taxa are fungi; 
            metazoa = target taxa are metazoa`,
            type: "select",
            linked_updates: [
              {
                serviceIndex: 8,
                inputName: "with_outgroup",
                getValue: (value) => value === "fungi" ? 'UNITE_SHs' : 'undefined'
              }, 
              {
                serviceIndex: 8,
                inputName: "location",
                getValue: (value) => value === "fungi" ? 'protaxFungi' : 'protaxAnimal'
              },              
              {
                serviceIndex: 7,
                inputName: "model_align",
                getValue: (value) => value === "metazoa" ? true : false
              },
              {
                serviceIndex: 7,
                inputName: "numt_filter",
                getValue: (value) => value === "metazoa" ? true : false
              },
              {
                serviceIndex: 7,
                inputName: "model_type",
                getValue: (value) => value === "fungi" ? "CM" : "HMM"
              },
              {
                serviceIndex: 7,
                inputName: "model_file",
                getValue: (value) => value === "fungi" ? "ITS3_ITS4.cm" : "COI.hmm"
              },
              {
                serviceIndex: 9,
                inputName: "cluster_thresholds",
                getValue: (value) => value === "fungi" ? "Fungi_GSSP" : 
                value === "metazoa" ? "Metazoa_MBRAVE" : undefined
              },
            ]
          },
          {
            name: "seq_orientation",
            items: ["fwd", "rev", "mixed"],
            value: "fwd",
            disabled: "never",
            tooltip: `fwd = all sequences are expected to be in 5'-3' orientation; 
            rev = all sequences are expected to be in 3'-5' orientation.
            mixed = the orientation of seqs is expected to be mixed (5'-3' and 3'-5)`,
            type: "select",
          },
        ],
      },
      {
        tooltip: `(optional)spike-in sequences: sequences that are added to the samples before PCR, these sequences are expected to be present in every sample.
                    positive control sequences: sequences that are added to only a few specific positive control samples. These sequences are expected to be present only
                    in the positive control samples, and their presence in other samples is indicative of cross-contamination. 
                    In practice both types are treated the same by the pipeline, they are just reported separately.`,
        scriptName:"xxx.sh",
        imageName: OPTIMOTU_IMAGE,
        serviceName: "control sequences",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/pre-defined_pipelines.html#control-sequences",
        disabled: "never",
        selected: "always",
        showExtra: false,
        extraInputs: [],
        Inputs: [
          {
            name: "spike_in",
            value: "undefined",
            btnName: "select fasta",
            disabled: "never",
            tooltip: `(optional) specify a file with spike-in sequences in fasta format. Leave it "undefined" if not provided.`,
            type: "boolfile",
          },
          {
            name: "positive_control",
            value: "undefined",
            btnName: "select fasta",
            disabled: "never",
            tooltip: `(optional) specify a file with positive control sequences in fasta format. Leave it "undefined" if not provided.`,
            type: "boolfile",
          },
        ],
      },
      {
        tooltip: "remove primers sequences and trim the reads; discards all reads that contain N's (ambiguous bases) for following dada2 denoising",
        scriptName: "xxx.sh",
        imageName: OPTIMOTU_IMAGE,
        serviceName: "cut primers and trim reads",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/pre-defined_pipelines.html#cut-primers-and-trim-reads",
        disabled: "never",
        selected: "always",
        showExtra: false,
        extraInputs: [
          {
            name: "custom_sample_table",
            value: "undefined",
            btnName: "select fasta",
            disabled: "never",
            tooltip: `custom primer trimming parameters per sample can be given as columns in the sample table. See example by clicking on the header https://pipecraft2-manual.readthedocs.io/en/latest/pre-defined_pipelines.html#custom-sample-table`,
            type: "boolfile",
          },
        ],
        Inputs: [
          {
            name: "forward_primer",
            value: ["GCATCGATGAAGAACGCAGC"],
            disabled: "never",
            tooltip: "specify forward primer (5'-3'); supports only a single fwd primer",
            type: "chip",
            iupac: true,
            rules: [(v) => v.length <= 1 || "TOO MANY PRIMERS, specify ONE"],
          },
          {
            name: "reverse_primer",
            value: ["TCCTCCGCTTATTGATATGC"],
            disabled: "never",
            tooltip: "specify reverse primer (3'-5'); supports only a single rev primer",
            type: "chip",
            iupac: true,
            rules: [(v) => v.length <= 1 || "TOO MANY PRIMERS, specify ONE"],
          },
          {
            name: "max_err",
            value: 1,
            disabled: "never",
            tooltip: "maximum allowed error rate in the primer search (float; e.g 0.2 = 20% error rate) in the primer sequence; or number of mismatches (int; e.g. 1 = 1 mismatch)",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "truncQ_R1",
            value: 2,
            disabled: "never",
            tooltip: "truncate ends (3') of R1 at first base with quality score <= N",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "truncQ_R2",
            value: 2,
            disabled: "never",
            tooltip: "truncate ends (3') of R2 at first base with quality score <= N",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "min_length",
            value: 100,
            disabled: "never",
            tooltip: "minimum length of the trimmed sequence",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "cut_R1",
            value: 0,
            disabled: "never",
            tooltip: "remove N bases from start of R1",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "cut_R2",
            value: 0,
            disabled: "never",
            tooltip: "remove N bases from start of R2",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "action",
            items: ["trim", "retain"],
            value: "trim",
            disabled: "never",  
            tooltip: `trim = trim the primers from the reads; 
            retain = retain the primers after primer has been founds`,
            type: "select",
          },
        ],
      },
      {
        tooltip: "quality filtering with DADA2 'filterAndTrim' function",
        scriptName: "xxx.sh",
        imageName: OPTIMOTU_IMAGE,
        serviceName: "quality filtering",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/pre-defined_pipelines.html#id12",
        disabled: "never",
        selected: "always",
        showExtra: false,
        extraInputs: [],
        Inputs: [
          {
            name: "maxEE_R1",
            value: 2,
            disabled: "never",
            tooltip:
              "discard sequences with more than the specified number of expected errors in R1 reads",
            type: "numeric",
            rules: [(v) => v >= 0.1 || "ERROR: specify values >= 0.1"],
          },
          {
            name: "maxEE_R2",
            value: 2,
            disabled: "never",
            tooltip:
              "discard sequences with more than the specified number of expected errors in R2 reads",
            type: "numeric",
            rules: [(v) => v >= 0.1 || "ERROR: specify values >= 0.1"],
          },
        ],
      },
      {
        tooltip: `NON-COSTUMIZABLE SETTINGS here! DADA2 denoising with learnErrors(), dada() and mergePairs() functions with default DADA2 parameters. 
                  Sequences with binned quality scores, as produced by newer Illumina sequencers, are automatically detected, and the error model is adjusted accordingly.`,
        scriptName: "xxx.sh",
        imageName: OPTIMOTU_IMAGE,
        serviceName: "denoising and merging paired-end reads",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/pre-defined_pipelines.html#denoising-and-merging-paired-end-reads",
        disabled: "never",
        selected: "always",
        showExtra: false,
        extraInputs: [],
        Inputs: [],
      },
      {
        tooltip: `NON-COSTUMIZABLE SETTINGS here! Chimera filtering with DADA2 'removeBimeraDenovo()' function and vsearch 'uchime_ref' function`,
        scriptName: "xxx.sh",
        imageName: OPTIMOTU_IMAGE,
        serviceName: "chimera filtering",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/pre-defined_pipelines.html#id13",
        disabled: "never",
        selected: "always",
        showExtra: false,
        extraInputs: [],
        Inputs: [],
      },
      {
        tooltip: "Filter tag-jumps with UNCROSS2",
        scriptName: "xxx.sh",
        imageName: OPTIMOTU_IMAGE,
        serviceName: "filter tag-jumps",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/pre-defined_pipelines.html#filter-tag-jumps",
        disabled: "never",
        selected: "always",
        showExtra: false,
        extraInputs: [],
        Inputs: [
          {
            name: "f_value",
            value: 0.03,
            max: 0.4,
            min: 0,
            step: 0.01,
            disabled: "never",
            tooltip:
              "f-parameter defines the expected tag-jumps rate. Default is 0.03 (equivalent to 3%). A higher value enforces stricter filtering.",
            type: "slide",
          },
          {
            name: "p_value", 
            value: 1,
            max: 7,
            min: 0,
            step: 0.5,
            disabled: "never",
            tooltip:
              "p-parameter  controls the severity of tag-jump removal. It adjusts the exponent in the UNCROSS formula. Default is 1.",
            type: "slide",
          },
        ],
      },
      {
        tooltip: "Statistical sequence models are used for 1) aligning ASVs prior to use of protax and/or NUMT detection; 2) filtering ASVs to remove spurious sequences",
        scriptName: "xxx.sh",
        imageName: OPTIMOTU_IMAGE,
        serviceName: "Amplicon model setting",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/pre-defined_pipelines.html#amplicon-model-setting",
        disabled: "never",
        selected: "always",
        showExtra: false,
        extraInputs: [
          {
            name: "max_model_start",
            value: 5,
            disabled: "never",
            tooltip:
              "the match must start at this point in the model or earlier",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "min_model_end",
            value: 140,
            disabled: "never",
            tooltip:
              "the match must end at this point in the model or later",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "min_model_score",
            value: 50,
            disabled: "never",
            tooltip:
              "the match bit score must be at least this",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
        ],
        Inputs: [
          {
            name: "model_type",
            items: ["CM", "HMM", "none"],
            value: "CM",
            disabled: "never",  
            tooltip: `CM = Codon model for Fungi; 
            HMM = Hidden Markov Model for Metazoa; 
            none = skip this step`,
            type: "select",
            depends_on:
            'state.OptimOTU[0].Inputs[0].value == "fungi"',
          },
          {
            name: "model_file",
            items: ["ITS3_ITS4.cm", "f/gITS7_ITS4.cm", "COI.hmm", "custom"],
            value: "ITS3_ITS4.cm",
            disabled: "never",  
            tooltip: `included models: ITS3_ITS4.cm = model for ITS2 amplicons with ITS3 and ITS4 primers.
            f/gITS7_ITS4.cm = model for ITS2 amplicons with fITS7/gITS7 and ITS4 primers.
            COI.hmm = model for COI amplicons.
            custom = specify your own custom model file`,
            type: "select",
            linked_updates: [
              {
                serviceIndex: 7,
                listName: "extraInputs",
                inputName: "max_model_start",
                getValue: (value) => value === "ITS3_ITS4.cm" || value === "f/gITS7_ITS4.cm" ? 5 : 
                                    value === "COI.hmm" ? 245 : undefined
              },
              {
                serviceIndex: 7,
                listName: "extraInputs",
                inputName: "min_model_end",
                getValue: (value) => value === "ITS3_ITS4.cm" ? 140 : 
                                    value === "f/gITS7_ITS4.cm" ? 90 : 
                                    value === "COI.hmm" ? 652 : undefined
              },
              {
                serviceIndex: 7,
                listName: "extraInputs",
                inputName: "min_model_score",
                getValue: (value) => value === "ITS3_ITS4.cm" || value === "f/gITS7_ITS4.cm" ? 50 :
                                    value === "COI.hmm" ? 200 : undefined
              }
            ]
          },
          {
            name: "model_align",
            value: false,
            disabled: "never",
            tooltip:
              "producing aligned sequences will be skipped if the value is false",
            type: "bool",
            linked_updates: [
              {
                serviceIndex: 8,
                listName: "extraInputs",
                inputName: "aligned",
                getValue: (value) => value === true ? true : false
              },
            ],
          },
          {
            name: "numt_filter",
            value: false,
            disabled: "never",
            tooltip:
              "Only for Metazoa: filter NUMTs; requires model_type == HMM and model_align == TRUE",
            type: "bool",
          },
        ],
      },
      {
        tooltip: "Settings for Protax classification",
        scriptName: "xxx.sh",
        imageName: OPTIMOTU_IMAGE,
        serviceName: "Protax classification",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/pre-defined_pipelines.html#protax-classification",
        disabled: "never",
        selected: "always",
        showExtra: false,
        extraInputs: [
          {
            name: "aligned",
            value: false,
            disabled: "never",
            tooltip:
              "Are all reference and query sequences are aligned (default = FALSE)",
            type: "bool",
          },
        ],
        Inputs: [
          {
            name: "location",
            items: ["protaxFungi", "protaxAnimal", "custom"],
            value: "protaxFungi",
            disabled: "never",
            tooltip:
              "directory where protax is located. For fungi, default is protaxFungi and for protaxAnimal for metazoa (included in the PipeCraft2 container)",
            type: "select",
          },
          {
            name: "with_outgroup",
            items: ["UNITE_SHs", "custom",],
            value: "UNITE_SHs",
            disabled: "never",
            tooltip:
              `additional database which contains also outgroup (non-target) sequences from the same locus. 
              For fungi, default is UNITE_SHs, which is sh_matching_data_0_5_v9 sequences (included in the PipeCraft2 container).
              For other downloadable databases for e.g. metazoa, click on the outgroup header https://pipecraft2-manual.readthedocs.io/en/latest/pre-defined_pipelines.html#protax-classification . 
              custom -> to specify your own file in fasta format. The outgroup reference should be taxonomically annotated sequences which
              include not only the ingroup (i.e., those sequences which Protax can identify) but also (ideally) all other groups which could conceivably be encountered
              with the chosen marker.`,
            type: "select",
          },
        ],
      },
      {
        tooltip: "Clustering",
        scriptName: "xxx.sh",
        imageName: OPTIMOTU_IMAGE,
        serviceName: "Clustering",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/pre-defined_pipelines.html#id14",
        disabled: "never",
        selected: "always",
        showExtra: false,
        extraInputs: [],
        Inputs: [
          {
            name: "cluster_thresholds",
            items: ["Fungi_GSSP", "Metazoa_MBRAVE", "custom"],
            value: "Fungi_GSSP",
            disabled: "never",
            tooltip:"select file with clustering thresholds. Default is pre-calculated thresholds for Fungi (included in the PipeCraft2 container)",
            type: "select",
          },
        ],
      },
    ],

    // # NextITS
    NextITS: [
      {
        tooltip:
          "Settings for STEP_1 (sequence filtering processes per sequencing run) in NextITS pipeline",
        scriptName: "",
        imageName: "pipecraft/nextits:1.1.0-pc1.2.0",
        serviceName: "Step_1",
        manualLink: "https://pipecraft2-manual.readthedocs.io/en/latest/pre-defined_pipelines.html#nextits",
        disabled: "never",
        selected: "always",
        showExtra: false,
        extraInputs: [
          {
            name: "qc_maxee",
            value: 1,
            disabled: "never",
            tooltip: "Maximum number of expected errors",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "qc_maxhomopolymerlen",
            value: 25,
            disabled: "never",
            tooltip:
              "Threshold for a homopolymer region length in a sequence (default, 25)",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "qc_maxn",
            value: 4,
            disabled: "never",
            tooltip:
              "Discard sequences with more than the specified number of Ns",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "ITSx_evalue",
            value: (0.01).toExponential(),
            disabled: "never",
            tooltip: "ITSx E-value cutoff threshold (default, 1e-1)",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify only values > 0"],
          },
          {
            name: "ITSx_partial",
            value: 0,
            disabled: "never",
            tooltip:
              "Keep partial ITS sequences (defalt, off), otherwise specify min length cutoff",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "chimera_db",
            active: false,
            btnName: "select file",
            value: "undefined",
            disabled: "never",
            tooltip: "Database for reference-based chimera removal",
            type: "boolfile",
          },
          {
            name: "ITSx_tax",
            items: [
              "all",
              "alveolata",
              "bryophyta",
              "bacillariophyta",
              "amoebozoa",
              "euglenozoa",
              "fungi",
              "chlorophyta",
              "rhodophyta",
              "phaeophyceae",
              "marchantiophyta",
              "metazoa",
              "oomycota",
              "haptophyceae",
              "raphidophyceae",
              "rhizaria",
              "synurophyceae",
              "tracheophyta",
              "eustigmatophyceae",
              "apusozoa",
              "parabasalia",
            ],
            value: ["all"],
            disabled: "never",
            tooltip: "ITSx taxonomy profile (default, 'all')",
            type: "combobox",
          },
          {
            name: "chimera_rescueoccurrence",
            value: 2,
            disabled: "never",
            tooltip:
              "Min occurrence of chimeric sequences required to rescue them (default, 2)",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "tj_f",
            value: 0.01,
            disabled: "never",
            tooltip:
              "Tag-jump filtering, UNCROSS parameter `f` (default, 0.01)",
            max: 1,
            min: 0,
            step: 0.01,
            type: "slide",
          },
          {
            name: "tj_p",
            value: 1,
            disabled: "never",
            tooltip: "Tag-jump filtering parameter `p` (default, 1)",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "hp",
            value: true,
            disabled: "never",
            tooltip: "Homopolymer compression (default, true)",
            type: "bool",
          },
        ],
        Inputs: [
          {
            name: "primer_forward",
            value: ["GTACACACCGCCCGTCG"],
            disabled: "never",
            tooltip: "specify forward primer",
            type: "chip",
            iupac: true,
            rules: [(v) => v.length <= 1 || "TOO MANY PRIMERS"],
          },
          {
            name: "primer_reverse",
            value: ["CCTSCSCTTANTDATATGC"],
            disabled: "never",
            tooltip: "specify reverse primer",
            type: "chip",
            iupac: true,
            rules: [(v) => v.length <= 1 || "TOO MANY PRIMERS"],
          },
          {
            name: "primer_mismatches",
            value: 2,
            disabled: "never",
            tooltip: "Maximum number of mismatches when searching for primers",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "its_region",
            items: ["full", "ITS1", "ITS2"],
            value: "full",
            disabled: "never",
            tooltip: "sub-regions of the internal transcribed spacer",
            type: "select",
          },
        ],
      },
      {
        tooltip: "Settings for STEP_2 (clustering) in NextITS pipeline",
        scriptName: "",
        imageName: "pipecraft/nextits:1.1.0-pc1.2.0",
        serviceName: "Step_2",
        manualLink: "https://pipecraft2-manual.readthedocs.io/en/latest/pre-defined_pipelines.html#nextits",
        disabled: "never",
        selected: "always",
        showExtra: false,
        extraInputs: [
          {
            name: "otu_iddef",
            value: 2,
            disabled: "never",
            tooltip:
              "Sequence similarity definition for tag-jump removal step (default, 2)",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "otu_qmask",
            items: ["dust", "none"],
            value: "dust",
            disabled: "never",
            tooltip:
              'mask regions in sequences using the "dust" method, or do not mask ("none").',
            type: "select",
          },
          {
            name: "swarm_fastidious",
            value: true,
            disabled: "never",
            tooltip: "Link nearby low-abundance swarms (fastidious option)",
            type: "bool",
            depends_on:
              'state.NextITS[1].Inputs[0].value == "swarm" && state.NextITS[1].Inputs[2].value <= 1',
          },
          {
            name: "unoise_alpha",
            value: 6,
            disabled: "never",
            tooltip: "Alpha parameter of UNOISE",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
            depends_on: "state.NextITS[1].Inputs[4].value === 'unoise'",
          },
          {
            name: "unoise_minsize",
            value: 1,
            disabled: "never",
            tooltip: "Minimum sequence abundance ",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
            depends_on: "state.NextITS[1].Inputs[4].value === 'unoise'",
          },
          {
            name: "max_MEEP",
            value: 0.5,
            disabled: "never",
            tooltip: "Maximum allowed number of expected errors per 100 bp",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 1"],
          },
          {
            name: "max_ChimeraScore",
            value: 0.5,
            disabled: "never",
            tooltip: "Maximum allowed de novo chimera score",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 1"],
          },
          {
            name: "lulu_match",
            value: 95,
            disabled: "never",
            tooltip: "Minimum similarity threshold",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 1"],
            depends_on: "state.NextITS[1].Inputs[3].value == true",
          },
          {
            name: "lulu_ratio",
            value: 1,
            disabled: "never",
            tooltip: "Minimum abundance ratio",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 1"],
            depends_on: "state.NextITS[1].Inputs[3].value == true",
          },
          {
            name: "lulu_ratiotype",
            items: ["min", "avg"],
            value: "min",
            disabled: "never",
            tooltip: "Abundance ratio type - 'min' or 'avg'	",
            type: "select",
            depends_on: "state.NextITS[1].Inputs[3].value == true",
          },
          {
            name: "lulu_relcooc",
            value: 0.95,
            disabled: "never",
            tooltip: "Relative co-occurrence",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 1"],
            depends_on: "state.NextITS[1].Inputs[3].value == true",
          },
          {
            name: "lulu_maxhits",
            value: 0,
            disabled: "never",
            tooltip: "Maximum number of hits (0 = unlimited)",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 1"],
            depends_on: "state.NextITS[1].Inputs[3].value == true",
          },
          {
            name: "ampliconlen_min",
            value: null,
            disabled: "never",
            tooltip: "Filtering sequences (trimmed amplicons) by length",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 1"],
          },
          {
            name: "ampliconlen_max",
            value: null,
            disabled: "never",
            tooltip: "Filtering sequences (trimmed amplicons) by length",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 1"],
          },
        ],
        Inputs: [
          {
            name: "clustering",
            items: ["vsearch", "swarm", "unoise"],
            value: "vsearch",
            disabled: "never",
            tooltip: "Sequence clustering method",
            type: "select",
          },
          {
            name: "otu_id",
            value: 0.98,
            disabled: "never",
            tooltip: "Sequence similarity for OTU clustering (default, 0.98)",
            max: 1,
            min: 0,
            step: 0.01,
            type: "slide",
          },
          {
            name: "swarm_d",
            value: 1,
            disabled: "never",
            tooltip: "SWARM clustering resolution (d)",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 1"],
            depends_on: 'state.NextITS[1].Inputs[0].value == "swarm"',
          },
          {
            name: "lulu",
            value: true,
            disabled: "never",
            tooltip: "Run post-clustering curation with LULU",
            type: "bool",
          },
          {
            name: "preclustering",
            items: ["none", "swarm_d1", "unoise"],
            value: "none",
            disabled: "never",
            tooltip: "Sequence clustering method",
            type: "select",
          },
        ],
      },
    ],

    // # FunBarONT pipeline
    FunBarONT: [
      // Pipeline Options
      {
        tooltip: "General pipeline configuration options",
        scriptName: "FunBarONT_Pipeline.sh",
        imageName: "pipecraft/funbaront:1-pc1.2.0",
        serviceName: "pipeline options",
        manualLink: "https://github.com/mdziurzynski/ont_fungal_barcoding_pipeline",
        disabled: "never",
        selected: "always",
        showExtra: true,
        extraInputs: [],
        Inputs: [
          {
            name: "use_ITSx",
            value: true,
            disabled: "never",
            tooltip: "Set to false if you want to omit extraction of full ITS region using ITSx",
            type: "bool"
          },
          {
            name: "output_all_polished_seqs",
            value: false,
            disabled: "never",
            tooltip: "Output all polished sequences even those without UNITE hits (useful if working with non-ITS sequences)",
            type: "bool"
          },
          {
            name: "rel_abu_threshold",
            value: 10,
            disabled: "never",
            tooltip: "Output only clusters with barcode-wise relative abundance above this value (0-100)",
            type: "numeric",
            rules: [(v) => v >= 0 && v <= 100 || "ERROR: specify values between 0 and 100"]
          },
          {
            name: "medaka_model",
            value: "r1041_e82_400bps_hac_variant_v4.3.0",
            disabled: "never",
            tooltip: "Medaka inference model for consensus polishing. Select based on your flowcell, kit, and basecaller model.",
            type: "select",
            items: [
              "r103_fast_g507", "r103_fast_snp_g507", "r103_fast_variant_g507", "r103_hac_g507", "r103_hac_snp_g507", "r103_hac_variant_g507",
              "r103_sup_g507", "r103_sup_snp_g507", "r103_sup_variant_g507",
              "r1041_e82_260bps_fast_g632", "r1041_e82_260bps_fast_variant_g632", "r1041_e82_260bps_hac_g632", "r1041_e82_260bps_hac_v4.0.0", "r1041_e82_260bps_hac_v4.1.0",
              "r1041_e82_260bps_hac_variant_g632", "r1041_e82_260bps_hac_variant_v4.1.0", "r1041_e82_260bps_joint_apk_ulk_v5.0.0",
              "r1041_e82_260bps_sup_g632", "r1041_e82_260bps_sup_v4.0.0", "r1041_e82_260bps_sup_v4.1.0", "r1041_e82_260bps_sup_variant_g632", "r1041_e82_260bps_sup_variant_v4.1.0",
              "r1041_e82_400bps_bacterial_methylation",
              "r1041_e82_400bps_fast_g615", "r1041_e82_400bps_fast_g632", "r1041_e82_400bps_fast_variant_g615", "r1041_e82_400bps_fast_variant_g632",
              "r1041_e82_400bps_hac_g615", "r1041_e82_400bps_hac_g632", "r1041_e82_400bps_hac_v4.0.0", "r1041_e82_400bps_hac_v4.1.0", "r1041_e82_400bps_hac_v4.2.0", "r1041_e82_400bps_hac_v4.3.0",
              "r1041_e82_400bps_hac_v5.0.0", "r1041_e82_400bps_hac_v5.0.0_rl_lstm384_dwells", "r1041_e82_400bps_hac_v5.0.0_rl_lstm384_no_dwells",
              "r1041_e82_400bps_hac_v5.2.0", "r1041_e82_400bps_hac_v5.2.0_rl_lstm384_dwells", "r1041_e82_400bps_hac_v5.2.0_rl_lstm384_no_dwells",
              "r1041_e82_400bps_hac_variant_g615", "r1041_e82_400bps_hac_variant_g632", "r1041_e82_400bps_hac_variant_v4.1.0", "r1041_e82_400bps_hac_variant_v4.2.0", "r1041_e82_400bps_hac_variant_v4.3.0", "r1041_e82_400bps_hac_variant_v5.0.0",
              "r1041_e82_400bps_sup_g615", "r1041_e82_400bps_sup_v4.0.0", "r1041_e82_400bps_sup_v4.1.0", "r1041_e82_400bps_sup_v4.2.0", "r1041_e82_400bps_sup_v4.3.0",
              "r1041_e82_400bps_sup_v5.0.0", "r1041_e82_400bps_sup_v5.0.0_rl_lstm384_dwells", "r1041_e82_400bps_sup_v5.0.0_rl_lstm384_no_dwells",
              "r1041_e82_400bps_sup_v5.2.0", "r1041_e82_400bps_sup_v5.2.0_rl_lstm384_dwells", "r1041_e82_400bps_sup_v5.2.0_rl_lstm384_no_dwells",
              "r1041_e82_400bps_sup_variant_g615", "r1041_e82_400bps_sup_variant_v4.1.0", "r1041_e82_400bps_sup_variant_v4.2.0", "r1041_e82_400bps_sup_variant_v4.3.0", "r1041_e82_400bps_sup_variant_v5.0.0",
              "r104_e81_fast_g5015", "r104_e81_fast_variant_g5015", "r104_e81_hac_g5015", "r104_e81_hac_variant_g5015", "r104_e81_sup_g5015", "r104_e81_sup_g610", "r104_e81_sup_variant_g610",
              "r941_e81_fast_g514", "r941_e81_fast_variant_g514", "r941_e81_hac_g514", "r941_e81_hac_variant_g514", "r941_e81_sup_g514", "r941_e81_sup_variant_g514",
              "r941_min_fast_g507", "r941_min_fast_snp_g507", "r941_min_fast_variant_g507", "r941_min_hac_g507", "r941_min_hac_snp_g507", "r941_min_hac_variant_g507",
              "r941_min_sup_g507", "r941_min_sup_snp_g507", "r941_min_sup_variant_g507",
              "r941_prom_fast_g507", "r941_prom_fast_snp_g507", "r941_prom_fast_variant_g507", "r941_prom_hac_g507", "r941_prom_hac_snp_g507", "r941_prom_hac_variant_g507",
              "r941_prom_sup_g507", "r941_prom_sup_snp_g507", "r941_prom_sup_variant_g507",
              "r941_sup_plant_g610", "r941_sup_plant_variant_g610"
            ]
          },
          {
            name: "chopper_quality",
            value: 10,
            disabled: "never",
            tooltip: "Minimum read quality score for chopper filtering",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"]
          },
          {
            name: "chopper_min_read_length",
            value: 150,
            disabled: "never",
            tooltip: "Reads shorter than this value won't be used for cluster generation",
            type: "numeric",
            rules: [(v) => v >= 50 || "ERROR: specify values >= 50"]
          },
          {
            name: "chopper_max_read_length",
            value: 1000,
            disabled: "never",
            tooltip: "Reads longer than this value won't be used for cluster generation",
            type: "numeric",
            rules: [(v) => v >= 100 || "ERROR: specify values >= 100"]
          },
          {
            name: "racon_quality_threshold",
            value: 20,
            disabled: "never",
            tooltip: "Minimum average base quality for windows used by Racon. Higher values use only higher quality bases; 0 disables filtering (default: 10).",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"]
          },
          {
            name: "racon_window_length",
            value: 100,
            disabled: "never",
            tooltip: "Window length used by Racon for polishing. Larger windows smooth over more bases; smaller windows make finer, local corrections (default: 500).",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"]
          }
        ],
      },
      // VSEARCH clustering
      {
        tooltip: "VSEARCH clustering parameters",
        scriptName: "FunBarONT_Pipeline.sh",
        imageName: "pipecraft/funbaront:1-pc1.2.0",
        serviceName: "VSEARCH clustering",
        manualLink: "https://github.com/torognes/vsearch",
        disabled: "never",
        selected: "always",
        showExtra: true,
        extraInputs: [],
        Inputs: [
          {
            name: "similarity_threshold",
            value: 0.95,
            disabled: "never",
            tooltip: "Similarity threshold (0-1). Sequences with similarity above this threshold will be clustered together.",
            max: 1,
            min: 0,
            step: 0.01,
            type: "slide"
          },
          {
            name: "strands",
            items: ["both", "plus"],
            value: "both",
            disabled: "never",
            tooltip: "Check both strands (both) or the plus strand only (plus) during clustering",
            type: "select"
          }
        ],
      },
      // Taxonomy Assignment
      {
        tooltip: "Taxonomy assignment using BLAST against reference database. BLAST database will be automatically created from the provided reference file.",
        scriptName: "FunBarONT_Pipeline.sh",
        imageName: "pipecraft/funbaront:1-pc1.2.0",
        serviceName: "taxonomy assignment",
        manualLink: "https://blast.ncbi.nlm.nih.gov/Blast.cgi",
        disabled: "never",
        selected: "always",
        showExtra: true,
        extraInputs: [],
        Inputs: [
          {
            name: "database_file",
            value: "",
            btnName: "select file",
            disabled: "never",
            tooltip: "database file (may be fasta formated - automatically will convert to BLAST database format)",
            type: "file"
          },
          {
            name: "run_id",
            value: "funbaront_run",
            disabled: "never",
            tooltip: "Unique identifier for this analysis run. Used for naming output directories and files.",
            type: "text"
          },
          {
            name: "strands",
            items: ["plus", "both"],
            value: "both",
            disabled: "never",
            tooltip: "query strand to search against database. Both = search also reverse complement",
            type: "select"
          },
          {
            name: "e_value",
            value: 10,
            disabled: "never",
            tooltip: "a parameter that describes the number of hits one can expect to see by chance when searching a database of a particular size. The lower the e-value the more 'significant' the match is",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"]
          },
          {
            name: "word_size",
            value: 11,
            disabled: "never",
            tooltip: "the size of the initial word that must be matched between the database and the query sequence",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"]
          },
          {
            name: "reward",
            value: 2,
            disabled: "never",
            tooltip: "reward for a match",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"]
          },
          {
            name: "penalty",
            value: -3,
            disabled: "never",
            tooltip: "penalty for a mismatch",
            type: "numeric",
            rules: [(v) => v <= 0 || "ERROR: specify values <= 0"]
          },
          {
            name: "gap_open",
            value: 5,
            disabled: "never",
            tooltip: "cost to open a gap",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"]
          },
          {
            name: "gap_extend",
            value: 2,
            disabled: "never",
            tooltip: "cost to extend a gap",
            type: "numeric"
          }
        ],
      },
    ],

    // # DADA2 ASVs pipeline
    DADA2_ASVs: [
      {
        tooltip: "remove primers sequences from the reads",
        scriptName: {
          FORWARD: "cut_primers_paired_end_reads.sh",
          MIXED: "cut_mixed_primers_paired_end_reads.sh",
          SINGLE_END: "cut_primers_single_end_reads.sh",
        },
        imageName: "pipecraft/cutadapt:5.2-pc1.2.0",
        serviceName: "cut primers",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/quicktools.html#cut-primers",
        disabled: "never",
        selected: false,
        showExtra: false,
        extraInputs: [
          {
            name: "no_indels",
            value: true,
            disabled: "never",
            tooltip:
              "do not allow insertions or deletions is primer search. Mismatches are the only type of errors accounted in the error rate parameter. ",
            type: "bool",
          },
        ],
        Inputs: [
          {
            name: "forward_primers",
            value: [],
            disabled: "never",
            tooltip: "specify forward primer (5'-3'); add up to 13 primers",
            type: "chip",
            iupac: true,
            rules: [(v) => v.length <= 13 || "TOO MANY PRIMERS"],
          },
          {
            name: "reverse_primers",
            value: [],
            disabled: "never",
            tooltip: "specify reverse primer (3'-5'); add up to 13 primers",
            type: "chip",
            iupac: true,
            rules: [(v) => v.length <= 13 || "TOO MANY PRIMERS"],
          },
          {
            name: "mismatches",
            value: 1,
            disabled: "never",
            tooltip: "allowed mismatches in the primer search",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "min_overlap",
            value: 21,
            disabled: "never",
            tooltip:
              "number of overlap bases with the primer sequence. Partial matches are allowed, but short matches may occur by chance, leading to erroneously clipped bases. Specifying higher overlap than the length of primer sequnce will still clip the primer (e.g. primer length is 22 bp, but overlap is specified as 25 - this does not affect the identification and clipping of the primer as long as the match is in the specified mismatch error range)",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "seqs_to_keep",
            items: ["keep_all", "keep_only_linked"],
            value: "keep_all",
            disabled: "never",
            tooltip:
              "'keep_all' keeps the sequences where at least one primer was found (fwd or rev); recommended when cutting primers from paired-end data (unassembled), where individual R1 or R2 read lenghts are shorther than the expected amplicon length. 'keep_only_linked' = keep sequences if primers are found in both ends (fwd…rev); discards the read if both primers were not found in this read; maybe useful for single-end data",
            type: "select",
          },
          {
            name: "pair_filter",
            items: ["both", "any"],
            value: "both",
            disabled: "single_end",
            tooltip:
              "applies only for paired-end data. Option 'both' discards a read-pair when both reads do not contain a primer sequence. Option 'any' discards the read-pair when one of the reads does not contain a primer sequence",
            type: "select",
          },
        ],
      },
      {
        tooltip: "quality filtering with DADA2 'filterAndTrim' function",
        scriptName: {
          FORWARD: "quality_filtering_paired_end_dada2.sh",
          MIXED: "quality_filtering_paired_end_dada2_mixed.sh",
          SINGLE_END: "quality_filtering_single_end_dada2.sh",
        },
        imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
        serviceName: "quality filtering",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/quicktools.html#quality-filtering",
        disabled: "never",
        selected: "always",
        showExtra: false,
        extraInputs: [
          {
            name: "trimLeft",
            value: 0,
            disabled: "never",
            tooltip: "Default 0. The number of base pairs to remove from the start of each read",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "trimRight",
            value: 0,
            disabled: "never",
            tooltip: "Default 0. The number of nucleotides to remove from the end of each read",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "truncLen",
            value: 0,
            disabled: "never",
            tooltip:
              "truncate reads after truncLen bases (applies to R1 reads when working with paired-end data; 0 = no truncation). Reads shorter than this are discarded. Explore quality profiles (with QualityCheck module) see whether poor quality ends needs to truncated",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "truncLen_R2",
            value: 0,
            disabled: "single_end",
            tooltip:
              "truncate R2 reads after truncLen bases (0 = no truncation). Reads shorter than this are discarded. Explore quality profiles (with QualityCheck module) see whether poor quality ends needs to truncated",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "maxLen",
            value: 9999,
            disabled: "never",
            tooltip:
              "remove reads with length greater than maxLen. maxLen is enforced on the raw reads. In dada2, the default = Inf, but here set as 9999",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "minQ",
            value: 0,
            disabled: "never",
            tooltip:
              "after truncation, reads contain a quality score below minQ will be discarded",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "matchIDs",
            value: true,
            disabled: "single_end",
            tooltip:
              "applies only for paired-end data. If TRUE, then double-checking (with seqkit pair) that only paired reads that share ids are outputted",
            type: "bool",
          },
        ],
        Inputs: [
          {
            name: "maxEE",
            value: 2,
            disabled: "never",
            tooltip:
              "discard sequences with more than the specified number of expected errors",
            type: "numeric",
            rules: [(v) => v >= 0.1 || "ERROR: specify values >= 0.1"],
          },
          {
            name: "maxN",
            value: 0,
            disabled: "never",
            tooltip:
              "discard sequences with more than the specified number of N's (ambiguous bases). This should be set to 0 if denoising is performed with DADA2",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "minLen",
            value: 20,
            disabled: "never",
            tooltip:
              "remove reads with length less than minLen. minLen is enforced after all other trimming and truncation",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "truncQ",
            value: 2,
            disabled: "never",
            tooltip:
              "truncate reads at the first instance of a quality score less than or equal to truncQ (0 = no truncation)",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },

        ],
      },
      {
        tooltip: "select the denoising options for DADA2 'dada' function",
        scriptName: {
          FORWARD: "assemble_paired_end_data_dada2_wf.sh",
          MIXED: "assemble_paired_end_data_dada2_mixed_wf.sh",
          SINGLE_END: "denoise_single_end_data_dada2.sh",
        },
        imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
        serviceName: "denoise",
        // mergePairs runs inside the denoise step (RAM-efficient), but its
        // settings are configured in the "merge Pairs" panel. Pull those
        // env vars in when launching the denoise container.
        extraEnvFromServices: ["merge Pairs"],
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/quicktools.html#dada2-denoise",
        selected: "always",
        disabled: "never",
        showExtra: false,
        extraInputs: [
          {
            name: "BAND_SIZE",
            value: 16,
            disabled: "never",
            tooltip:
              "default = 16 for loessErrfun and 32 for PacBioErrfun. Banding for Needleman-Wunsch alignments.",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "nbases",
            value: (100000000).toExponential(),
            disabled: "never",
            tooltip:
              "denoising setting. The minimum number of bases to use for error rate estimation. Default is 1e+8 (100 million bases)",
            type: "numeric",
            rules: [(v) => v >= 100000000 || "WARNING: default is 1e+8, use default if you have enough reads"],

          },
          {
            name: "randomize",
            value: true,
            disabled: "never",
            tooltip:
              "denoising setting. Default = TRUE. If TRUE, samples are picked at random from those provided. If FALSE, samples are picked in the order they are provided until enough reads are obtained.",
            type: "bool",
          },
          {
            name: "OMEGA_A",
            value: (0.0000000000000000000000000000000000000001).toExponential(),
            disabled: "never",
            tooltip:
              "default = 1e-40. Denoising setting; see DADA2 'setDadaOpt()' for detalis. Default value  is a conservative setting to avoid making false positive inferences, but comes at the cost of reducing the ability to identify some rare variants",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "OMEGA_P",
            value: (0.0001).toExponential(),
            disabled: "never",
            tooltip:
              "default = 1e-4 (0.0001). Denoising setting; see DADA2 'setDadaOpt()' for detalis",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "OMEGA_C",
            value: (0.0000000000000000000000000000000000000001).toExponential(),
            disabled: "never",
            tooltip:
              "default = 0. Denoising setting; see DADA2 'setDadaOpt()' for detalis",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "Homopoly_gap_penalty",
            value: 0,
            disabled: "never",
            tooltip:
              "Denoising setting. The cost of gaps in homopolymer regions (>=3 repeated bases). Default is 0, homopolymer gaps to be treated as normal gaps. See DADA2 'setDadaOpt()' for detalis",
            type: "numeric",
            rules: [(v) => v <= 0 || "ERROR: specify values <= 0"],
          },
          {
            name: "DETECT_SINGLETONS",
            disabled: "never",
            value: false,
            tooltip:
              "Default = FALSE. Denoising setting; see DADA2 'setDadaOpt()' for detalis. If set to TRUE, this removes the requirement for at least two reads with the same sequences to exist in order for a new ASV to be detected",
            type: "bool",
          },
        ],
        Inputs: [
          {
            name: "errorEstFun",
            items: ["PacBioErrfun", "loessErrfun"],
            value: "loessErrfun",
            disabled: "never",
            tooltip:
              "DADA2 errorEstimationFunction. 'loessErrfun' for Illumina data; 'PacBioErrfun' for PacBio data",
            type: "select",
          },
          {
            name: "pool",
            items: ["FALSE", "TRUE", "pseudo"],
            value: "FALSE",
            disabled: "never",
            tooltip:
              "if pool = TRUE, the algorithm will pool together all samples prior to sample inference. Pooling improves the detection of rare variants, but is computationally more expensive. If pool = 'pseudo', the algorithm will perform pseudo-pooling between individually processed samples. This argument has no effect if only 1 sample is provided, and pool does not affect error rates, which are always estimated from pooled observations across samples",
            type: "select",
          },
          {
            name: "qualityType",
            items: ["Auto", "FastqQuality"],
            value: "Auto",
            disabled: "never",
            tooltip:
              "Auto means to attempt to auto-detect the fastq quality encoding. This may fail for PacBio files with uniformly high quality scores, in which case use 'FastqQuality'",
            type: "select",
          },
        ],
      },
      {
        tooltip:
          "assemble paired-end reads (R1 and R2) with DADA2 'mergePairs' function",
        scriptName: {
          FORWARD: "assemble_paired_end_data_dada2_wf.sh",
          MIXED: "assemble_paired_end_data_dada2_mixed_wf.sh",
          SINGLE_END: "disabled.sh",
        },
        imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
        serviceName: "merge Pairs",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/quicktools.html#assemble-paired-end-reads",
        selected: "always",
        disabled: "single_end",
        showExtra: false,
        extraInputs: [],
        Inputs: [
          {
            name: "minOverlap",
            value: 12,
            disabled: "never",
            tooltip:
              "the minimum length of the overlap required for merging the forward and reverse reads",
            type: "numeric",
            rules: [(v) => v >= 1 || "ERROR: specify values >= 1"],
          },
          {
            name: "maxMismatch",
            value: 0,
            disabled: "never",
            tooltip: "the maximum mismatches allowed in the overlap region",
            type: "numeric",
            rules: [(v) => v >= 0 || "ERROR: specify values >= 0"],
          },
          {
            name: "trimOverhang",
            value: false,
            disabled: "never",
            tooltip:
              "if TRUE, overhangs in the alignment between the forwards and reverse read are trimmed off. Overhangs are when the reverse read extends past the start of the forward read, and vice-versa, as can happen when reads are longer than the amplicon and read into the other-direction primer region",
            type: "bool",
          },
          {
            name: "justConcatenate",
            value: false,
            disabled: "never",
            tooltip:
              "if TRUE, the forward and reverse-complemented reverse read are concatenated rather than merged, with a NNNNNNNNNN (10 Ns) spacer inserted between them",
            type: "bool",
          },
        ],
      },
      {
        tooltip: "remove chimeras with DADA2 'removeBimeraDenovo' function",
        scriptName: {
          FORWARD: "chimera_filtering_dada2_wf.sh",
          MIXED: "chimera_filtering_dada2_mixed_wf.sh",
          SINGLE_END: "chimera_filtering_dada2_wf.sh",
        },
        imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
        serviceName: "chimera filtering",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/quicktools.html#chimera-filtering",
        disabled: "never",
        selected: "always",
        showExtra: false,
        extraInputs: [
          {
            name: "allowOneOff",
            value: false,
            disabled: "never",
            tooltip:
              "Default is FALSE. If FALSE, sequences will be identified as a chimera if it is one mismatch or indel away from an exact chimera",
            type: "bool",
          },
          {
            name: "minOneOffParentDistance",
            value: 4,
            max: 40,
            min: 0,
            step: 1,
            disabled: "never",
            tooltip:
              "Default is 4. Only sequences with at least this many mismatches to seq are considered as possible 'parents' \
              when flagging one-off chimeras. This is disabled when identifying exact chimeras",
            type: "slide",
            rules: [],
          },
          {
            name: "maxShift",
            value: 16,
            max: 50,
            min: 0,
            step: 1,
            disabled: "never",
            tooltip:
              "Default is 16. Maximum shift allowed when aligning sequences to potential 'parents'",
            type: "slide",
            rules: [],
          },
        ],
        Inputs: [
          {
            name: "method",
            items: ["consensus", "pooled", "per-sample"],
            value: "consensus",
            disabled: "never",
            tooltip:
              "'consensus' - the samples are independently checked for chimeras, and a consensus decision on each sequence variant is made. \
              If 'pooled', the samples are all pooled together for chimera identification. If 'per-sample', the samples are independently checked for chimeras",
            type: "select",
          },

        ],
      },
      {
        tooltip: "Filter tag-jumps, filter ASV by length, collaplse identical ASVs",
        scriptName: "curate_table_wf.sh",
        imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0',
        serviceName: "curate ASV table",
        manualLink:
          "https://pipecraft2-manual.readthedocs.io/en/latest/quicktools.html#dada2-table-filtering",
        disabled: "never",
        selected: true,
        showExtra: false,
        extraInputs: [],
        Inputs: [
          {
            name: "f_value",
            value: 0.03,
            max: 0.4,
            min: 0,
            step: 0.01,
            disabled: "never",
            tooltip:
              "for filtering tag-jumps; f-parameter of UNCROSS2, which defines the expected tag-jumps rate. \
              Default is 0.03 (equivalent to 3%). A higher value enforces stricter filtering. Value 0 means OFF, no tag-jumps filtering",
            type: "slide",
            rules: [],
            onChange: (service, value) => {
              const p_value = service.Inputs.find(input => input.name === "p_value").value;
              if (Number(value) === 0 && Number(p_value) <= 0) {
                service.selected = false;
              }
            },
          },
          {
            name: "p_value", 
            value: 1,
            disabled: "never",
            tooltip:
              "for filtering tag-jumps; p-parameter, which controls the severity of tag-jump removal. \
              It adjusts the exponent in the UNCROSS formula. Default is 1. Opt for 0.5 or 0.3 to steepen the curve. Value 0 means OFF, no tag-jumps filtering",
            type: "numeric",
            rules: [(v) => v > 0 || "OFF. Turn ON with > 0.01"],
            onChange: (service, value) => {
              const f_value = service.Inputs.find(input => input.name === "f_value").value;
              if (Number(value) <= 0 && Number(f_value) === 0) {
                service.selected = false;
              }
            },
          },
          {
            name: "collapseNoMismatch",
            value: true,
            disabled: "never",
            tooltip:
              "collapses ASVs that have no internal mismatches and vary only in length (using usearch_global -id 1)",
            type: "bool",
            onChange: (service, value) => {
              const allOthersOff =
                service.Inputs.find(input => input.name == "min_length").value == 0 &&
                service.Inputs.find(input => input.name == "max_length").value == 0 &&
                service.Inputs.find(input => input.name == "f_value").value == 0 &&
                service.Inputs.find(input => input.name == "p_value").value == 0;
              
              if (value == false && allOthersOff) {
                service.selected = false;
              }
            },
          },
          {
            name: "min_length",
            value: 32,
            disabled: "never",
            tooltip:
              "discard ASVs that are shorter than specified value (in base pairs). Value 0 means OFF, no filtering by min length",
            type: "numeric",
            rules: [(v) => v > 0 || "OFF. Turn ON with values > 0"],
            onChange: (service, value) => {
              const allOthersOff =
                service.Inputs.find(input => input.name == "max_length").value == 0 &&
                service.Inputs.find(input => input.name == "f_value").value == 0 &&
                service.Inputs.find(input => input.name == "p_value").value == 0 &&
                service.Inputs.find(input => input.name == "collapseNoMismatch").value == false;
              
              if (value == 0 && allOthersOff) {
                service.selected = false;
              }
            },
          },
          {
            name: "max_length",
            value: 0,
            disabled: "never",
            tooltip:
              "discard ASVs that are longer than specified value (in base pairs). Value 0 means OFF, no filtering by max length",
            type: "numeric",
            rules: [(v) => v > 0 || "OFF. Turn ON with values > 0"],
            onChange: (service, value) => {
              const allOthersOff =
                service.Inputs.find(input => input.name == "min_length").value == 0 &&
                service.Inputs.find(input => input.name == "f_value").value == 0 &&
                service.Inputs.find(input => input.name == "p_value").value == 0 &&
                service.Inputs.find(input => input.name == "collapseNoMismatch").value == false;
              
              if (value == 0 && allOthersOff) {
                service.selected = false;
              }
            },
          },
        ],
      },
      {
        tooltip: "Merge sequencing runs if working with multuple runs in the 'multiRunDir' directory. Samples with the same name across runs are merged together",
        scriptName: "merge_runs_dada2_wf.sh",
        imageName: 'pipecraft/vsearch_dada2:4-pc1.2.0', 
        serviceName: "Merge sequencing runs",
        manualLink: "https://pipecraft2-manual.readthedocs.io/en/latest/pre-defined_pipelines.html#merge-sequencing-runs",
        disabled: "never",
        selected: false,
        showExtra: false,
        extraInputs: [],
        Inputs: [
          {
            name: "merge_runs",
            value: true,
            disabled: "never",
            tooltip: "Merge sequencing runs if working with multuple runs in the 'multiRunDir' directory. Samples with the same name across runs are merged together",
            type: "bool",
            onChange: (state, value) => {
              // When merge_runs is set to false, also set service selection to false
              if (!value) {
                state.selected = false;
              }
              else {
                state.selected = true;
              }
            }
          },
          {
            // collapseNoMismatch is visible only in ASV workflow
            name: "collapseNoMismatch",
            value: true,
            disabled: "never",
            tooltip:
              "collapses ASVs (in the MERGED results) that have no internal mismatches and vary only in length (using usearch_global -id 1)",
            type: "bool",
          },
        ],
      },
    ],
    customWorkflowInfo: {
      DADA2_ASVs: {
        info: `DADA2 ASVs workflow for for demultiplexed Illumina or PacBio data.
               PAIRED-END FORWARD is for Illumina paired-end data; select this when all reads of interest are expected to be in 5-3 orient. 
               PAIRED-END MIXED is also for Illumina paired-end data; select this when reads of interest are expected to be in both 5-3 and 3-5 orient. 
               SINGLE-END is for PacBio data, but can be also used for single-end read Illumina data when using loessErrFun as errorEstFun (in DENOISE step)`,
        link: "https://benjjneb.github.io/dada2/index.html",
        title: "DADA2 ASVs workflow",
      },
      UNOISE_ASVs: {
        info: "UNOISE3 ASVs (zOTUs) workflow with vsearch for for demultiplexed Illumina data",
        link: "https://github.com/torognes/vsearch",
        title: "UNOISE3 ASVs workflow",
      },
      vsearch_OTUs: {
        info: "vsearch OTUs workflow for for demultiplexed Illumina data",
        link: "https://github.com/torognes/vsearch",
        title: "vsearch OTUs workflow",
      },
      // Metaworks_COI: {
      //   info: "MetaWorks ASVs workflow for demultiplexed Illumina COI amplicons (paired-end)",
      //   link: "https://terrimporter.github.io/MetaWorksSite/quickstart/",
      //   title: "MetaWorks COI ASVs",
      // },
      NextITS: {
        info: "NextITS pipeline for demultiplexed PacBio ITS (single-end) amplicons. Please see the special requirement (folder structure) for the data input from the PipeCraft user guide",
        link: "https://github.com/vmikk/NextITS",
        title: "NextITS",
      },
      OptimOTU: {
        info: `OptimOTU pipeline for demultiplexed paired-end Illumina ITS amplicons for Fungi`,
        link: "https://github.com/brendanf/optimotu.pipeline",
        title: "OptimOTU",
      },
      FunBarONT: {
        info: "FunBarONT pipeline for Oxford Nanopore Technologies fungal barcoding. Processes ONT basecaller output into high-quality ITS sequences with quality assessment, clustering, consensus calling, ITS extraction, and taxonomy assignment.",
        link: "https://github.com/mdziurzynski/ont_fungal_barcoding_pipeline",
        title: "FunBarONT",
      },
    },
    optimotuToYamlMap:{
      // Service 0: "target taxa and sequence orientation"
      "seq_orientation": {
        yamlKey: "orient",
        transform: (value) => value
      },
      // Service 1: "control sequences"
      "spike_in": {
        yamlKey: "control.spike",
        transform: (value) => {
          if (value === "undefined") {
            return null
          } else {
            const filename = value.split(/[/\\]/).pop();
            return `/optimotu_targets/spike_in/${filename}`;
          }
        }
      },
      "positive_control": {
        yamlKey: "control.positive",
        transform: (value) => {
          if (value === "undefined") {
            return null
          } else {
            const filename = value.split(/[/\\]/).pop();
            return `/optimotu_targets/positive_control/${filename}`;
          }
        }
      },
      
      // Service 2: "cut primers and trim reads"
      "custom_sample_table": {
        yamlKey: "custom_sample_table",
        transform: (value) => {
          if (value === "undefined") {
            return "FALSE";
          } else {
            const filename = value.split(/[/\\]/).pop();
            return `/optimotu_targets/custom_sample_tables/${filename}`;
          }
        }
      },
      "forward_primer": {
        yamlKey: "forward_primer",
        transform: (value) => `"${value}"`
      },
      "reverse_primer": {
        yamlKey: "reverse_primer",
        transform: (value) => `"${value}"`
      },
      "max_err": {
        yamlKey: "trimming.max_err",
        transform: (value) => parseFloat(value)
      },
      "truncQ_R1": {
        yamlKey: "trimming.truncQ_R1",
        transform: (value) => parseFloat(value)
      },
      "truncQ_R2": {
        yamlKey: "trimming.truncQ_R2",
        transform: (value) => parseFloat(value)
      },
      "min_length": {
        yamlKey: "trimming.min_length",
        transform: (value) => parseFloat(value)
      },
      "cut_R1": {
        yamlKey: "trimming.cut_R1",
        transform: (value) => parseFloat(value)
      },
      "cut_R2": {
        yamlKey: "trimming.cut_R2",
        transform: (value) => parseFloat(value)
      },
      "action": {
        yamlKey: "trimming.action",
        transform: (value) => `"${value}"`
      },
      
      // Service 3: "quality filtering"
      "maxEE_R1": {
        yamlKey: "filtering.maxEE_R1",
        transform: (value) => parseFloat(value)
      },
      "maxEE_R2": {
        yamlKey: "filtering.maxEE_R2",
        transform: (value) => parseFloat(value)
      },
      
      // Service 6: "filter tag-jumps"
      "f_value": {
        yamlKey: "tag_jump.f",
        transform: (value) => parseFloat(value) 
      },
      "p_value": {
        yamlKey: "tag_jump.p",
        transform: (value) => parseFloat(value)
      },
      
      // Service 7: "Amplicon model setting"
      "model_type": {
        yamlKey: "amplicon_model.model_type",
        transform: (value) => value
      },
      "model_file": {
        yamlKey: "amplicon_model.model_file",
        transform: (value) => {
          // Handle the special case for f/gITS7_ITS4.cm
          if (value === "f/gITS7_ITS4.cm") {
            return `/optimotu_targets/data/fITS7_ITS4.cm`; // Remove the /g
          }
          // Handle other predefined model files
          else if (value === "ITS3_ITS4.cm" || value === "COI.hmm") {
            return `/optimotu_targets/data/${value}`;
          }
          // Handle custom file paths
          else {
            const filename = value.split(/[/\\]/).pop();
            return `/optimotu_targets/data/custom_models/${filename}`;
          }
        }
      },
      "model_align": {
        yamlKey: "amplicon_model.model_align",
        transform: (value) => value === true ? "yes" : "no"
      },
      "numt_filter": {
        yamlKey: "amplicon_model.numt_filter",
        transform: (value) => value === true ? "yes" : "no"
      },
      "max_model_start": {
        yamlKey: "amplicon_model.model_filter.max_model_start",
        transform: (value) => parseFloat(value)
      },
      "min_model_end": {
        yamlKey: "amplicon_model.model_filter.min_model_end",
        transform: (value) => parseFloat(value)
      },
      "min_model_score": {
        yamlKey: "amplicon_model.model_filter.min_model_score",
        transform: (value) => parseFloat(value)
      },
      
      // Service 8: "Protax classification"
      "location": {
        yamlKey: "protax.location",
        transform: (value) => {
          // Add path prefix based on value
          if (value === "protaxFungi") {
            return '"/optimotu_targets/protaxFungi"';
          } else if (value === "protaxAnimal") {
            return '"/optimotu_targets/protaxAnimal"';
          } else { 
            return '"/optimotu_targets/protaxCustom"';
          }
        }
      },
      "aligned": {
        yamlKey: "protax.aligned",
        transform: (value) => value === true ? "yes" : "no"
      },
      
      // Service 9: "Clustering"
      "cluster_thresholds": {
        yamlKey: "cluster_thresholds",
        transform: (value) => {
          if (value === "Fungi_GSSP") {
            return "/optimotu_targets/metadata/GSSP_thresholds.tsv";
          } else if (value === "Metazoa_MBRAVE") {
            return "/optimotu_targets/metadata/MBRAVE_thresholds.tsv";
          } else { 
            const filename = value.split(/[/\\]/).pop();
            return `/optimotu_targets/metadata/custom_thresholds/${filename}`;
          }
        }
      },
      "target_taxa": {
        yamlKey: "protax",
        transform: (value) => {
          if (value === "fungi") {
            return {
              aligned: "no",
              location: '"/optimotu_targets/protaxFungi"',
              ranks: [
                { kingdom: "Fungi" },
                "phylum",
                "class",
                "order",
                "family",
                "genus",
                "species"
              ]
            };
          } else if (value === "metazoa") {
            return {
              aligned: "no",
              location: '"/optimotu_targets/protaxAnimal"',
              ranks: [
                { kingdom: "Animalia" },
                { phylum: "Arthropoda" },
                "class",
                "order",
                "family",
                "genus",
                "species"
              ]
            };
          }
        }
      },
      "with_outgroup": {
        yamlKey: "outgroup_reference",
        transform: (value) => {
          if (value === "UNITE_SHs") {
            return {
                'sequences': "/optimotu_targets/data/sh_matching_data/sanger_refs_sh.fasta",
                'taxonomy': "/optimotu_targets/data/sh_matching_data/shs_out.txt"
            };
          } else  {
            const filename = value.split(/[/\\]/).pop();
            return {
                'sequences': `/optimotu_targets/data/outgroup/${filename}`,
            };
          }
        }
      }
    },
    pullProgress: 0,
    pullStatus: ''
  },
  getters: {
    isDockerActive: state => state.dockerStatus === "running",
    // What a container gets: the chosen CPU/RAM, capped at what the engine
    // has (a VM engine may have fewer CPUs than the host, and Docker rejects
    // a larger NanoCpus). Win/mac may choose more, applied by a VM restart.
    containerResources: ({ dockerInfo: chosen, engineCapacity: cap }) => ({
      NCPU: cap.NCPU ? Math.min(chosen.NCPU, cap.NCPU) : chosen.NCPU,
      MemTotal: cap.MemTotal ? Math.min(chosen.MemTotal, cap.MemTotal) : chosen.MemTotal,
    }),
    activeEngine: state => state.containerRuntime.active,
    sessionEngine: state => state.containerRuntime.sessionEngine,
    bothEnginesDetected: state =>
      Boolean(state.containerRuntime.available.docker && state.containerRuntime.available.podman),
    engineLabel: (state, getters) =>
      engineDisplayName(
        getters.activeEngine ||
          state.containerRuntime.sessionEngine ||
          state.containerRuntime.preference
      ),
    // Status / error strings that mention Docker or Podman based on preference.
    runtimeStatusText: (state, getters) => {
      if (state.containerRuntime.starting) {
        return `Starting ${getters.engineLabel}...`;
      }
      if (getters.isDockerActive) {
        return `${getters.engineLabel} is running`;
      }
      if (state.containerRuntime.startError) {
        return state.containerRuntime.startError;
      }
      if (state.containerRuntime.sessionEngine === "podman" || state.containerRuntime.preference === "podman") {
        return "Podman is not running";
      }
      if (state.containerRuntime.sessionEngine === "docker" || state.containerRuntime.preference === "docker") {
        return "Docker is not running";
      }
      return "No container engine is running";
    },
    engineNotFoundMessage: (state, getters) => {
      if (state.containerRuntime.starting) {
        return `Starting ${getters.engineLabel}...`;
      }
      if (state.containerRuntime.startError) {
        return state.containerRuntime.startError;
      }
      if (state.containerRuntime.sessionEngine === "podman" || state.containerRuntime.preference === "podman") {
        return "Failed to find Podman";
      }
      if (state.containerRuntime.sessionEngine === "docker" || state.containerRuntime.preference === "docker") {
        return "Failed to find Docker";
      }
      if (getters.engineLabel && getters.engineLabel !== "container engine") {
        return `Failed to find ${getters.engineLabel}`;
      }
      return "Failed to find Docker or Podman";
    },
    mostCommonExtenson: (state) => (files) => {
      const extensionCounts = Object.fromEntries(
        state.SUPPORTED_EXTENSIONS.map(ext => [ext, 0])
      );

      files.forEach(file => {
        const ext = matchSupportedExtension(file, state.SUPPORTED_EXTENSIONS);
        if (ext) extensionCounts[ext]++;
      });
      
      // Find most common extension
      const mostCommonExtension = Object.keys(extensionCounts).reduce((a, b) => 
        extensionCounts[a] > extensionCounts[b] ? a : b
      );
      
      return extensionCounts[mostCommonExtension] > 0 
        ? mostCommonExtension 
        : null;
    },
    mostCommonInList: () => (extensions) => {
      if (!extensions.length) return null;
      
      const counts = extensions.reduce((acc, ext) => {
        acc[ext] = (acc[ext] || 0) + 1;
        return acc;
      }, {});

      return Object.entries(counts).sort((a, b) => b[1] - a[1])[0][0];
    },
    dada2modeIndex: (state) => {
      if (state.data.dada2mode == "FORWARD") {
        return 0;
      } else if (state.data.dada2mode == "MIXED") {
        return 1;
      } else if (state.data.dada2mode == "SINGLE_END") {
        return 2;
      }
    },
    check_depends_on: (state) => (input) => {
      if (input.depends_on && state) {
        return !eval(input.depends_on);
      } else {
        return false;
      }
    },
    linkify: () => (tooltip) => {
      var urlRegex = /(((https?:\/\/)|(www\.))[^\s]+)/g;
      return tooltip.match(urlRegex);
    },
    singleStepNames: (state) => state.steps.map(({ stepName }) => stepName),
    steps2Run: (state) => (id) => {
      let steps = state[id].filter(
        (el) => el.selected == true || el.selected == "always"
      );
      return steps.length;
    },
    selectedStepsReady: (state) => {
      let x = 0;
      let fileInputValues = [];
      for (let index of state.selectedSteps.entries()) {
        state.selectedSteps[index[0]].services.forEach((input) => {
          if (input.selected === true || input.selected == "always") {
            x = x + 1;
          }
        });
      }
      for (let index of state.selectedSteps.entries()) {
        state.selectedSteps[index[0]].services.forEach((input) => {
          if (input.selected === true || input.selected == "always") {
            input.Inputs.forEach((input) => {
              if (
                (input.type == "file" &&
                  (input.depends_on == undefined || eval(input.depends_on))) ||
                input.type == "chip" ||
                (input.type == "boolfile" && input.active == true)
              ) {
                fileInputValues.push(input.value);
              }
            });
          }
        });
      }
      if (
        x == state.selectedSteps.length &&
        state.selectedSteps.length > 0 &&
        !fileInputValues.includes("undefined") &&
        !fileInputValues.some(value => Array.isArray(value) && value.length === 0)
      ) {
        return true;
      } else {
        return false;
      }
    },
    customWorkflowReady: (state) => {
      let Ready = [];
      if (state.route.params.workflowName) {
        Ready.push(true);
        state[state.route.params.workflowName].forEach((step) => {
          if (step.selected == true || step.selected == "always") {
            step.Inputs.forEach((input) => {
              if (
                (input.type == "file" &&
                  (input.depends_on == undefined || eval(input.depends_on))) ||
                input.type == "chip" ||
                (input.type == "boolfile" && input.active == true)
              ) {
                if (input.value == "undefined" || input.value.length < 1) {
                  Ready.push(false);
                }
              }
            });
            step.extraInputs.forEach((input) => {
              if (
                (input.type == "file" &&
                  (input.depends_on == undefined || eval(input.depends_on))) ||
                input.type == "chip" ||
                (input.type == "boolfile" && input.active == true)
              ) {
                if (input.value == "undefined" || input.value.length < 1) {
                  Ready.push(false);
                }
              }
            });
          }
        });
      }
      if (Ready.includes(false)) {
        return false;
      } else {
        return true;
      }
    },
  },
  mutations: {
    setSystemSpecs(state, specs) {
      state.systemSpecs = specs;
    },
    scanFiles(state, files) {
      const extensionCounts = Object.fromEntries(
        state.SUPPORTED_EXTENSIONS.map(ext => [ext, 0])
      );
      files.forEach(file => {
        const ext = matchSupportedExtension(file, state.SUPPORTED_EXTENSIONS);
        if (ext) extensionCounts[ext]++;
      });
      const mostCommonExtension = Object.keys(extensionCounts).reduce((a, b) => 
        extensionCounts[a] > extensionCounts[b] ? a : b
      );
      return extensionCounts[mostCommonExtension] > 0 
        ? mostCommonExtension 
        : null;
    },
    setOsType(state, osType) {
      state.OStype = osType;
    },
    setNCPU(state, value) {
      state.dockerInfo.NCPU = value;
      state.resourcesChosen = true;
    },
    setMemTotal(state, value) {
      state.dockerInfo.MemTotal = value;
      state.resourcesChosen = true;
    },
    setEngineCapacity(state, { NCPU, MemTotal }) {
      state.engineCapacity = { NCPU, MemTotal };
      if (!state.resourcesChosen) {
        state.dockerInfo = { NCPU, MemTotal };
      }
    },
    activatePullLoader(state) {
      state.pullLoader.active = true;
    },
    deactivatePullLoader(state) {
      state.pullLoader.active = false;
    },
    addWorkflowRun(state) {
      state.workflowRunCount += 1;
    },
    removeWorkflowRun(state) {
      state.workflowRunCount = Math.max(0, state.workflowRunCount - 1);
    },
    setStopRequested(state, value) {
      state.stopRequested = Boolean(value);
    },
    setRunContainerID(state, containerID) {
      state.runInfo.containerID = containerID || null;
    },
    resetRunInfo(state) {
      state.runInfo = {
        active: false,
        type: null,
        step: null,
        nrOfSteps: null,
        containerID: null,
      };
    },
    addRunInfo(state, payload) {
      let result = Object.fromEntries(
        Object.keys(state.runInfo).map((_, i) => [
          Object.keys(state.runInfo)[i],
          payload[i],
        ])
      );
      state.runInfo = result;
    },
    toggle_PE_SE_scripts(state, payload) {
      for (const [key] of Object.entries(state.customWorkflowInfo)) {
        for (let i = 0; i < state[key].length; i++) {
          if (
            payload == "paired_end" &&
            typeof state[key][i].scriptName !== "object"
          ) {
            state[key][i].scriptName = state[key][i].scriptName.replace(
              "single_end",
              "paired_end"
            );
            if (state[key][i].disabled == "single_end") {
              state[key][i].selected = "always";
            }
          }
          if (
            payload == "single_end" &&
            typeof state[key][i].scriptName !== "object"
          ) {
            state[key][i].scriptName = state[key][i].scriptName.replace(
              "paired_end",
              "single_end"
            );
            if (state[key][i].disabled == "single_end") {
              state[key][i].selected = "never";
            }
          }
        }
      }
      for (let i = 0; i < state.steps.length; i++) {
        for (let j = 0; j < state.steps[i].services.length; j++) {
          if (payload == "paired_end") {
            state.steps[i].services[j].scriptName = state.steps[i].services[
              j
            ].scriptName.replace("single_end", "paired_end");
          }
          if (payload == "single_end") {
            state.steps[i].services[j].scriptName = state.steps[i].services[
              j
            ].scriptName.replace("paired_end", "single_end");
          }
        }
      }
      for (let i = 0; i < state.selectedSteps.length; i++) {
        for (let j = 0; j < state.selectedSteps[i].services.length; j++) {
          if (payload == "paired_end") {
            state.selectedSteps[i].services[j].scriptName = state.selectedSteps[
              i
            ].services[j].scriptName.replace("single_end", "paired_end");
          }
          if (payload == "single_end") {
            state.selectedSteps[i].services[j].scriptName = state.selectedSteps[
              i
            ].services[j].scriptName.replace("paired_end", "single_end");
          }
        }
      }
      for (let i = 0; i < state.selectedSteps.length; i++) {
        if (payload == "single_end") {
          state.selectedSteps = state.selectedSteps.filter(
            (item) => !(item.stepName == "assemble paired-end")
          );
        }
      }
    },
    loadWorkflow(state, payload) {
      state.selectedSteps = payload;
    },
    loadCustomWorkflow(state, payload) {
      state[payload[1]] = payload[0];
    },
    toggleExtra(state, payload) {
      state.selectedSteps[payload.stepIndex].services[
        payload.serviceIndex
      ].showExtra =
        !state.selectedSteps[payload.stepIndex].services[payload.serviceIndex]
          .showExtra;
    },
    toggleExtraCustomWorkflow(state, payload) {
      state[payload.workflowName][payload.serviceIndex].showExtra =
        !state[payload.workflowName][payload.serviceIndex].showExtra;
    },
    addWorkingDir(state, filePath) {
      state.workingDir = filePath;
    },
    updateDockerStatus(state, payload) {
      state.dockerStatus = payload;
    },
    setRuntimePreference(state, preference) {
      state.containerRuntime.preference = preference || "";
    },
    setSessionEngine(state, engine) {
      state.containerRuntime.sessionEngine = engine || "";
    },
    setRuntimeStarting(state, starting) {
      state.containerRuntime.starting = Boolean(starting);
    },
    setRuntimeStartError(state, message) {
      state.containerRuntime.startError = message || "";
      state.containerRuntime.startErrorDismissed = false;
    },
    dismissRuntimeStartError(state) {
      state.containerRuntime.startErrorDismissed = true;
    },
    setNeedChooser(state, needChooser) {
      state.containerRuntime.needChooser = Boolean(needChooser);
    },
    setNeedInstallWarning(state, needInstallWarning) {
      state.containerRuntime.needInstallWarning = Boolean(needInstallWarning);
    },
    setActiveRuntime(state, runtime) {
      state.containerRuntime.active = runtime?.engine || "";
      state.containerRuntime.socketPath = runtime?.socketPath || "";
      state.containerRuntime.rootless = Boolean(runtime?.rootless);
    },
    setAvailableRuntimes(state, available) {
      state.containerRuntime.available = {
        docker: Boolean(available?.docker?.detected),
        podman: Boolean(available?.podman?.detected),
      };
    },
    setContainerUser(state, mode) {
      state.containerRuntime.containerUser = mode && !mode.blocked ? mode.user : "";
    },
    setRuntimeRunning(state, running) {
      state.containerRuntime.running = {
        docker: Boolean(running?.docker),
        podman: Boolean(running?.podman),
      };
    },
    addInputDir(state, filePath) {
      state.inputDir = filePath;
    },
    addInputInfo(state, payload) {
      (state.data.fileFormat = payload.fileFormat),
      (state.data.readType = payload.readType),
      (state.data.output_fasta = payload.output_fasta),
      (state.data.output_feature_table = payload.output_feature_table);
    },
    removeStep(state, index) {
      state.selectedSteps.splice(index, 1);
    },
    addStep(state, payload) {
      state.selectedSteps = [];
      let step = _.cloneDeep(payload.step);
      state.selectedSteps.push(step);
    },
    DraggableUpdate(state, value) {
      state.selectedSteps = value;
    },
    blastSwitch(state, value) {
      if (value == "blastn") {
        state.vsearch_OTUs[6].extraInputs[1].value = 11;
        state.vsearch_OTUs[6].extraInputs[2].value = 2;
        state.vsearch_OTUs[6].extraInputs[3].value = -3;
        state.vsearch_OTUs[6].extraInputs[4].value = 5;
        state.vsearch_OTUs[6].extraInputs[5].value = 2;
        state.UNOISE_ASVs[5].extraInputs[1].value = 11;
        state.UNOISE_ASVs[5].extraInputs[2].value = 2;
        state.UNOISE_ASVs[5].extraInputs[3].value = -3;
        state.UNOISE_ASVs[5].extraInputs[4].value = 5;
        state.UNOISE_ASVs[5].extraInputs[5].value = 2;
      } else if (value == "megablast") {
        state.vsearch_OTUs[6].extraInputs[1].value = 28;
        state.vsearch_OTUs[6].extraInputs[2].value = 1;
        state.vsearch_OTUs[6].extraInputs[3].value = -2;
        state.vsearch_OTUs[6].extraInputs[4].value = 0;
        state.vsearch_OTUs[6].extraInputs[5].value = undefined;
        state.UNOISE_ASVs[5].extraInputs[1].value = 28;
        state.UNOISE_ASVs[5].extraInputs[2].value = 1;
        state.UNOISE_ASVs[5].extraInputs[3].value = -2;
        state.UNOISE_ASVs[5].extraInputs[4].value = 0;
        state.UNOISE_ASVs[5].extraInputs[5].value = undefined;
      }
    },
    blastSwitch2(state, payload) {
      if (payload.value == "blastn") {
        state.selectedSteps[payload.i1].services[
          payload.i2
        ].extraInputs[1].value = 11;
        state.selectedSteps[payload.i1].services[
          payload.i2
        ].extraInputs[2].value = 2;
        state.selectedSteps[payload.i1].services[
          payload.i2
        ].extraInputs[3].value = -3;
        state.selectedSteps[payload.i1].services[
          payload.i2
        ].extraInputs[4].value = 5;
        state.selectedSteps[payload.i1].services[
          payload.i2
        ].extraInputs[5].value = 2;
      } else if (payload.value == "megablast") {
        state.selectedSteps[payload.i1].services[
          payload.i2
        ].extraInputs[1].value = 28;
        state.selectedSteps[payload.i1].services[
          payload.i2
        ].extraInputs[2].value = 1;
        state.selectedSteps[payload.i1].services[
          payload.i2
        ].extraInputs[3].value = -2;
        state.selectedSteps[payload.i1].services[
          payload.i2
        ].extraInputs[4].value = 0;
        state.selectedSteps[payload.i1].services[
          payload.i2
        ].extraInputs[5].value = undefined;
      }
    },
    serviceInputUpdate(state, payload) {
      state.selectedSteps[payload.stepIndex].services[payload.serviceIndex] =
        payload.value;
    },
    setDADAmode(state, payload) {
      console.log(payload);
      state.data.dada2mode = payload;
      if (payload == "SINGLE_END") {
        state.data.readType = "single_end";
        state.DADA2_ASVs[3].selected = false;
        state.DADA2_ASVs[2].Inputs[0].value = "PacBioErrfun";
        state.DADA2_ASVs[2].extraInputs[0].value = 32;
        state.DADA2_ASVs[2].Inputs[2].value = "FastqQuality";
      } else {
        state.data.dada2mode = "FORWARD";
        state.DADA2_ASVs[3].selected = "always";
        state.DADA2_ASVs[2].Inputs[0].value = "loessErrfun";
        state.DADA2_ASVs[2].Inputs[2].value = "Auto";
        state.DADA2_ASVs[2].extraInputs[0].value = 16;
      }
      if (payload == "MIXED") {
        state.data.dada2mode = "MIXED";
        state.DADA2_ASVs[0].selected = "always";
      } else {
        state.DADA2_ASVs[0].selected = false;
      }
    },
    inputUpdate(state, payload) {
      const service =
        state.selectedSteps[payload.stepIndex].services[payload.serviceIndex];
      service[payload.listName][payload.inputIndex].value = payload.value;

      if (
        service.serviceName === "swarm" &&
        payload.listName === "Inputs" &&
        service[payload.listName][payload.inputIndex].name === "swarm_d"
      ) {
        const dValue = Number(payload.value);
        if (dValue !== 1) {
          const fastidiousInput = service.Inputs.find(
            (input) => input.name === "swarm_fastidious"
          );
          if (fastidiousInput) {
            fastidiousInput.value = false;
          }
        }
      }
    },
    premadeInputUpdate(state, payload) {
      const service = state[payload.workflowName][payload.serviceIndex];
      const input = service[payload.listName][payload.inputIndex];
      if (
        input.items &&
        input.items.includes("custom") &&
        payload.value !== "custom" &&
        !input.items.includes(payload.value)
      ) {
        input.items.push(payload.value);
      }

      input.value = payload.value;

      if (
        service.serviceName === "swarm" &&
        payload.listName === "Inputs" &&
        input.name === "swarm_d"
      ) {
        const dValue = Number(payload.value);
        if (dValue !== 1) {
          const fastidiousInput = service.Inputs.find(
            (item) => item.name === "swarm_fastidious"
          );
          if (fastidiousInput) {
            fastidiousInput.value = false;
          }
        }
      }

      // Call onChange handler if it exists (for same-service updates)
      if (input.onChange) {
        input.onChange(service, payload.value);
      }

      // Handle linked_updates if they exist (for cross-service updates)
      if (input.linked_updates) {
        const processUpdates = (updates, currentValue) => {
          updates.forEach(update => {
            const targetService = state[payload.workflowName][update.serviceIndex];
            const targetList = update.listName || 'Inputs';
            const targetInput = targetService[targetList].find(input => input.name === update.inputName);
            if (targetInput) {
              const newValue = update.getValue(currentValue);
              targetInput.value = newValue;

              // If this input has its own linked_updates, process them too
              if (targetInput.linked_updates) {
                processUpdates(targetInput.linked_updates, newValue);
              }
            }
          });
        };

        processUpdates(input.linked_updates, payload.value);
      }
    },
    toggleActive(state, payload) {
      state.selectedSteps[payload.stepIndex].services[payload.serviceIndex][
        payload.listName
      ][payload.inputIndex].active = payload.value;
      if (payload.value == false) {
        state.selectedSteps[payload.stepIndex].services[payload.serviceIndex][
          payload.listName
        ][payload.inputIndex].value = "undefined";
      }
    },
    premadeToggleActive(state, payload) {
      state[payload.workflowName][payload.serviceIndex][payload.listName][
        payload.inputIndex
      ].active = payload.value;
      if (payload.value == false) {
        state[payload.workflowName][payload.serviceIndex][payload.listName][
          payload.inputIndex
        ].value = "undefined";
      }
    },
    checkService(state, payload) {
      for (
        let index = 0;
        index < state.selectedSteps[payload.stepIndex].services.length;
        index++
      ) {
        if (index === payload.serviceIndex) {
          state.selectedSteps[payload.stepIndex].services[index].selected =
            payload.selected;
        } else {
          state.selectedSteps[payload.stepIndex].services[
            index
          ].selected = false;
        }
      }
    },
    checkCustomService(state, payload) {
      state[payload.name][payload.serviceIndex].selected = payload.selected;
    },
    toggleDebugger(state) {
      state.data.debugger = !state.data.debugger;
    },
    updatePullProgress(state, progress) {
      state.pullProgress = progress;
    },
    updatePullStatus(state, status) {
      state.pullStatus = status;
    }
  },
  actions: {
    async gatherSystemSpecs({ commit }) {
      try {

        // Get OS type
        const platform = os.platform();
        const osType = platform === 'win32' ? 'windows' : 
                       platform === 'darwin' ? 'mac' : 
                       platform === 'linux' ? 'linux' : 'unknown';
  
        // Get architecture
        const arch = os.arch();
  
        // Get user and group IDs (Unix-like systems)
        let userId = null;
        let groupId = null;
        if (platform !== 'win32') {
          userId = process.getuid();
          groupId = process.getgid();
        }
  
        // Get home directory
        const homeDir = os.homedir();

        // Get cores
        const cpuCores = os.cpus().length;

        // Get total memory
        const totalMemory = os.totalmem();
  
        // Docker Desktop JSON is used to apply CPU/RAM on macOS (and Linux
        // Desktop). Windows WSL2 does not read those keys — VM limits live in
        // %UserProfile%\.wslconfig.
        let dockerSettings = null;

        if (platform === 'darwin') {
          const macDir = path.join(os.homedir(), 'Library', 'Group Containers', 'group.com.docker');
          const macSettingsPath = path.join(macDir, 'settings-store.json');
          const macLegacyPath = path.join(macDir, 'settings.json');
          if (fs.existsSync(macSettingsPath)) {
            dockerSettings = macSettingsPath;
          } else if (fs.existsSync(macLegacyPath)) {
            dockerSettings = macLegacyPath;
          }
        } else if (platform === 'linux') {
          // Check Docker Desktop first, then fallback to regular Docker
          const desktopSettingsPath = path.join(os.homedir(), '.docker', 'desktop', 'settings-store.json');
          const regularSettingsPath = path.join(os.homedir(), '.docker', 'settings-store.json');
          if (fs.existsSync(desktopSettingsPath)) {
            dockerSettings = desktopSettingsPath;
          } else if (fs.existsSync(regularSettingsPath)) {
            dockerSettings = regularSettingsPath;
          }
        }
  
        const specs = {
          os: osType,
          architecture: arch,
          userId,
          groupId,
          homeDir,
          dockerSettings,
          CPU: cpuCores,
          memory: totalMemory
        };
  
        commit('setSystemSpecs', specs);
        return specs;
      } catch (error) {
        console.error('Error gathering system specs:', error);
        throw error;
      }
    },
    async imageCheck({ commit }, imageName) {
      const docker = getDocker();
      console.log(imageName);

      // Force amd64 everywhere: PipeCraft's published images are amd64-only,
      // so on arm64 hosts (Apple Silicon) we rely on Docker Desktop's Rosetta /
      // QEMU emulation. Without an explicit platform, the daemon defaults to the
      // host arch and pull fails with "no matching manifest for linux/arm64/v8".
      const PLATFORM = "linux/amd64";
      const imageNameWithTag = imageName.indexOf(":") > 0 ? imageName : `${imageName}:latest`;

      let gotImg = await imageExists(docker, imageNameWithTag);
      if (gotImg) return;

      commit("activatePullLoader");
      console.log(`Pulling image ${imageNameWithTag} (${PLATFORM})`);

      try {
        const layerProgress = new Map();

        const onProgress = (event) => {
          if (event.status === "Downloading" && event.progressDetail) {
            const { current, total } = event.progressDetail;
            if (current && total) {
              layerProgress.set(event.id, { current, total });

              let totalCurrent = 0;
              let totalTotal = 0;
              layerProgress.forEach(({ current, total }) => {
                totalCurrent += current;
                totalTotal += total;
              });

              const percent = Math.round((totalCurrent / totalTotal) * 100);
              commit("updatePullProgress", percent);
              commit("updatePullStatus", "Downloading...");
            }
          } else if (event.status === "Extracting") {
            commit("updatePullStatus", "Extracting...");
          } else if (event.status === "Verifying Checksum") {
            commit("updatePullStatus", "Verifying...");
          } else if (event.status === "Pull complete") {
            commit("updatePullStatus", "Complete!");
          } else if (event.status === "Pulling fs layer") {
            commit("updatePullStatus", "Preparing download...");
          }
        };

        await new Promise((resolve, reject) => {
          docker.pull(imageNameWithTag, { platform: PLATFORM }, (pullErr, stream) => {
            if (pullErr) return reject(pullErr);
            if (!stream) return reject(new Error(`Image '${imageNameWithTag}' could not be pulled`));
            docker.modem.followProgress(
              stream,
              (err) => (err ? reject(err) : resolve()),
              onProgress
            );
          });
        });

        console.log(`Pull complete`);
        commit("deactivatePullLoader");
      } catch (error) {
        console.error("Error pulling image:", error);
        commit("deactivatePullLoader");
        throw error;
      }
    },
    // One container of a run (Run.vue and the QC view): image, name conflicts,
    // the run's locked user, then the shared launch path. Removes it on exit.
    async runContainer({ state, getters, dispatch }, { userLock, log, sanitizeChunk, env = [], binds = [], ...spec }) {
      await dispatch("imageCheck", spec.imageName);
      await dispatch("clearContainerConflicts", spec.containerName);
      const userMode = await userLock.get();
      // Stop pressed while the image was pulling or the probe ran: there is
      // no container yet, so do not create one.
      if (state.stopRequested) {
        throw Object.assign(new Error("Workflow stopped"), { stopped: true });
      }
      return launchContainer(
        getDocker(),
        {
          ...spec,
          env: [`fileFormat=${state.data.fileFormat}`, `readType=${state.data.readType}`, ...env],
          binds: prepareBindMounts(binds),
          hostConfig: applyEngineHostConfig({
            Memory: getters.containerResources.MemTotal,
            NanoCpus: Math.round(Number(getters.containerResources.NCPU) * 1e9),
          }),
        },
        {
          userMode,
          shouldAbort: () => state.stopRequested,
          handleStreams: (stdout, stderr) => collectStreams(stdout, stderr, { log, sanitizeChunk }),
        }
      );
    },
    async clearContainerConflicts(_, Hostname) {
      console.log(Hostname);
      const docker = getDocker()
      let container = docker.getContainer(Hostname);
      let nameConflicts = await container
        .remove({ force: true })
        .then(async () => {
          return "Removed conflicting duplicate container";
        })
        .catch(() => {
          return "No conflicting container names";
        });
      console.log(nameConflicts);
      return nameConflicts;
    },
    async generateOptimOTUYamlConfig({state}) {
      try {// Set default values
      const yamlConfig = {
        project_name: "OptimOTU_in_PipeCraft2",
        file_extension: `"${state.data.fileFormat}"`,
        added_reference: {
          fasta: null,
          table: null
        },
        max_batchsize: 10000,
        workers_per_seqrun: 2,
        max_jobs: 100,
        min_jobs: 1,
        repeats: '"sum"',
        dense_table: "yes",
        guilds: "no",
        trimming: {
          min_overlap: 10,  // Add missing parameter
          max_n: 0,         // Add missing parameter
        }
      };
      // Process each service in OptimOTU
      state.OptimOTU.forEach(service => {
        const allInputs = [
          ...(service.Inputs || []),
          ...(service.extraInputs || [])
        ];
        allInputs.forEach(input => {
            const mapping = state.optimotuToYamlMap[input.name];
            if (mapping) {
              if (mapping.yamlKey) {
                const keys = mapping.yamlKey.split('.');
                
                // Handle special cases that return complete objects
                if (keys.length === 1 && typeof mapping.transform(input.value) === 'object') {
                  // Direct assignment of complete object
                  yamlConfig[keys[0]] = mapping.transform(input.value);
                } else {
                  // Handle nested properties
                  let current = yamlConfig;
                  
                  // Create nested objects if needed
                  for (let i = 0; i < keys.length - 1; i++) {
                    if (!current[keys[i]]) {
                      current[keys[i]] = {};
                    }
                    current = current[keys[i]];
                  }
                  
                  // Set the value
                  current[keys[keys.length - 1]] = mapping.transform(input.value);
                }
              }
            }
          });
      });
      // Convert to YAML string
      let yamlString = yaml.dump(yamlConfig, {
        lineWidth: -1,  // Don't wrap lines
        noRefs: true,   // Don't output YAML references
        noCompatMode: true // Use the newest YAML standard
      });

      
      // Write to file
      const filePath = getWorkflowConfigPath("pipeline_options.yaml");
      yamlString = yamlString.replace(/: '"([^"]*)"'/g, ': "$1"');
      yamlString = yamlString.replace(/: 'FALSE'/g, ': FALSE');
      yamlString = yamlString.replace(/: null$/gm, ':');
      await fs.promises.writeFile(filePath, yamlString, 'utf8');
      
        return yamlString;
      } catch (error) {
        console.error('Error generating YAML configuration:', error);
        throw error;
      }
    },
    async generateFunBarONTConfig({ state, getters }) {
      try {
        // Get inputs from different sections
        const pipelineConfig = state.FunBarONT[0];  // pipeline options section
        const vsearchConfig = state.FunBarONT[1];  // VSEARCH section
        const taxonomyConfig = state.FunBarONT[2];  // Taxonomy assignment section
        
        // Get main inputs from taxonomy assignment section
        const databaseFile = taxonomyConfig.Inputs.find(i => i.name === 'database_file')?.value || "";
        
        // Validate that a database file was selected (even though we use container path in config)
        if (!databaseFile) {
          throw new Error("No database file selected. Please select a database file in the Taxonomy Assignment section.");
        }
        
        const runId = taxonomyConfig.Inputs.find(i => i.name === 'run_id')?.value || "funbaront_run";
        
        // Get pipeline options
        const useItsx = pipelineConfig.Inputs.find(i => i.name === 'use_itsx')?.value ?? true;
        const outputAllPolished = pipelineConfig.Inputs.find(i => i.name === 'output_all_polished_seqs')?.value ?? false;
        const relAbuThreshold = pipelineConfig.Inputs.find(i => i.name === 'rel_abu_threshold')?.value ?? 10;
        const cpuThreads = getters.containerResources.NCPU;
        const medakaModel = pipelineConfig.Inputs.find(i => i.name === 'medaka_model')?.value || "r1041_e82_400bps_hac_variant_v4.3.0";
        const chopperQuality = pipelineConfig.Inputs.find(i => i.name === 'chopper_quality')?.value ?? 10;
        const chopperMinLength = pipelineConfig.Inputs.find(i => i.name === 'chopper_min_read_length')?.value ?? 150;
        const chopperMaxLength = pipelineConfig.Inputs.find(i => i.name === 'chopper_max_read_length')?.value ?? 1000;
        const raconQuality = pipelineConfig.Inputs.find(i => i.name === 'racon_quality_threshold')?.value ?? 20;
        const raconWindow = pipelineConfig.Inputs.find(i => i.name === 'racon_window_length')?.value ?? 100;
        
        // Get VSEARCH options
        const vsearchClusterId = vsearchConfig.Inputs.find(i => i.name === 'vsearch_cluster_id')?.value ?? 0.95;
        const vsearchClusterStrand = vsearchConfig.Inputs.find(i => i.name === 'vsearch_cluster_strand')?.value ?? "both";
        
        // Get BLAST/Taxonomy options
        const blastStrands = taxonomyConfig.Inputs.find(i => i.name === 'strands')?.value ?? "both";
        const blastE = taxonomyConfig.Inputs.find(i => i.name === 'e_value')?.value ?? 10;
        const blastWord = taxonomyConfig.Inputs.find(i => i.name === 'word_size')?.value ?? 11;
        const blastReward = taxonomyConfig.Inputs.find(i => i.name === 'reward')?.value ?? 2;
        const blastPenalty = taxonomyConfig.Inputs.find(i => i.name === 'penalty')?.value ?? -3;
        const blastGapOpen = taxonomyConfig.Inputs.find(i => i.name === 'gap_open')?.value ?? 5;
        const blastGapExtend = taxonomyConfig.Inputs.find(i => i.name === 'gap_extend')?.value ?? 2;
        
        // Create config object
        const configObj = {
          database_file: "/database/database.fasta",  // Use container path, not host path
          blastdb_path: "/sequences/blastdb",
          run_id: runId,
          // Pipeline options
          use_itsx: useItsx ? 1 : 0,
          output_all_polished_seqs: outputAllPolished ? 1 : 0,
          rel_abu_threshold: relAbuThreshold,
          cpu_threads: cpuThreads,
          // Medaka options
          medaka_model: medakaModel,
          // Chopper options
          chopper_quality: chopperQuality,
          chopper_min_read_length: chopperMinLength,
          chopper_max_read_length: chopperMaxLength,
          // Racon options
          racon_quality_threshold: raconQuality,
          racon_window_length: raconWindow,
          // VSEARCH clustering options
          vsearch_cluster_id: vsearchClusterId,
          vsearch_cluster_strand: vsearchClusterStrand,
          // BLAST options
          blast_task: "blastn",
          blast_strands: blastStrands,
          blast_e_value: blastE,
          blast_word_size: blastWord,
          blast_reward: blastReward,
          blast_penalty: blastPenalty,
          blast_gap_open: blastGapOpen,
          blast_gap_extend: blastGapExtend
        };
        
        // Write config file
        const configPath = getWorkflowConfigPath("FunBarONTConfig.json");
        
        await fs.promises.writeFile(configPath, JSON.stringify(configObj, null, 2), 'utf8');
        
        return configPath;
      } catch (error) {
        console.error('Error generating FunBarONT configuration:', error);
        throw error;
      }
    },
    async fetchDockerInfo({ commit }) {
      try {
        const { NCPU, MemTotal } = await getDocker().info();
        commit("setEngineCapacity", { NCPU, MemTotal });
      } catch (error) {
        // Leave the values unchanged. Workflows cannot start while the engine
        // is inactive; resources are refreshed when status monitoring sees
        // it become "running" (and again when opening Resource Manager).
        console.error("Failed to fetch container engine info:", error);
      }
    },
    // Which user containers run as on the active engine (measured once per
    // engine, see utils/containerUser.js). `quiet` skips the offline warning.
    async resolveContainerUser({ commit }, { quiet = false } = {}) {
      const runtime = getCachedRuntime();
      if (!runtime?.options) {
        throw new Error("No container engine is connected. Choose Docker or Podman in Resource Manager.");
      }
      const mode = await ensureContainerUser({ docker: getDocker(runtime), runtime });
      if (engineId(getCachedRuntime()) === engineId(runtime)) {
        commit("setContainerUser", mode);
      }
      if (mode.warning && !quiet) {
        Swal.fire({ toast: true, position: "top-end", icon: "warning", title: mode.warning, showConfirmButton: false, timer: 8000, theme: "dark" });
      }
      return mode;
    },
    async setDefaultRuntime({ commit }, engine) {
      const preference = persistRuntimePreference(engine || "");
      commit("setRuntimePreference", preference);
    },
    async activateEngine({ commit, dispatch, state }, { engine, persistDefault = false, start = true, known = null } = {}) {
      if (engine !== "docker" && engine !== "podman") {
        throw new Error("Choose Docker or Podman.");
      }

      engineActivationCount += 1;
      commit("setSessionEngine", engine);
      commit("setNeedChooser", false);
      commit("setRuntimeStarting", true);
      commit("setRuntimeStartError", "");
      commit("updateDockerStatus", "");

      if (persistDefault) {
        const preference = persistRuntimePreference(engine);
        commit("setRuntimePreference", preference);
      }

      try {
        const knownRuntime = known || getKnownRuntime(engine);
        let runtime = null;
        if (start) {
          runtime =
            engine === "podman"
              ? await ensurePodmanRuntime(knownRuntime)
              : await ensureDockerRuntime(knownRuntime);
        } else {
          runtime = knownRuntime || detectEngine(engine);
        }
        if (!runtime?.options) {
          throw new Error(
            `${engineDisplayName(engine)} is not installed or its socket could not be located.`
          );
        }
        const connected = await pingRuntime(runtime);
        if (!connected) {
          throw new Error(`${engineDisplayName(engine)} is not running.`);
        }
        setCachedRuntime(connected);
        commit("setActiveRuntime", connected);
        commit("updateDockerStatus", "running");
        commit("setRuntimeRunning", {
          ...state.containerRuntime.running,
          [connected.engine]: true,
        });
        await dispatch("fetchDockerInfo");
        // Measure the container user for this engine in the background (cached
        // per engine, so switching back does not re-probe). Runs await it.
        dispatch("resolveContainerUser", { quiet: true }).catch((err) =>
          console.warn("Container user probe failed:", err?.message || err)
        );
        return "running";
      } catch (error) {
        setCachedRuntime(null);
        commit("setActiveRuntime", null);
        commit("updateDockerStatus", "stopped");
        commit("setRuntimeStartError", error?.message || String(error));
        if (state.containerRuntime.available.docker && state.containerRuntime.available.podman) {
          commit("setNeedChooser", true);
        }
        throw error;
      } finally {
        commit("setRuntimeStarting", false);
      }
    },
    async setContainerRuntimePreference({ dispatch }, preference) {
      if (preference === "docker" || preference === "podman") {
        await dispatch("activateEngine", {
          engine: preference,
          persistDefault: true,
          start: true,
        });
        return;
      }
      await dispatch("setDefaultRuntime", "");
      await dispatch("probeContainerRuntimes", { force: true });
    },
    async bootstrapContainerRuntime({ commit, dispatch, state }) {
      const { docker, podman, available } = detectRuntimes();
      commit("setAvailableRuntimes", available);

      const dockerInstalled = Boolean(available?.docker?.detected);
      const podmanInstalled = Boolean(available?.podman?.detected);
      const knownFor = (engine) => (engine === "podman" ? podman : docker);

      const isReachable = (runtime) =>
        runtime ? pingRuntime(runtime).then(Boolean, () => false) : Promise.resolve(false);
      const [dockerRunning, podmanRunning] = await Promise.all([
        isReachable(docker),
        isReachable(podman),
      ]);
      commit("setRuntimeRunning", { docker: dockerRunning, podman: podmanRunning });

      if (!dockerInstalled && !podmanInstalled) {
        commit("setNeedChooser", false);
        commit("setNeedInstallWarning", true);
        commit("updateDockerStatus", "stopped");
        return { needChooser: false, needInstallWarning: true };
      }

      commit("setNeedInstallWarning", false);

      if (dockerInstalled && podmanInstalled) {
        const preference = state.containerRuntime.preference;
        if (preference === "docker" || preference === "podman") {
          await dispatch("activateEngine", {
            engine: preference,
            persistDefault: false,
            start: true,
            known: knownFor(preference),
          });
          return { needChooser: false };
        }
        commit("setNeedChooser", true);
        commit("updateDockerStatus", "stopped");
        return { needChooser: true };
      }

      const only = dockerInstalled ? "docker" : "podman";
      await dispatch("activateEngine", {
        engine: only,
        persistDefault: false,
        start: true,
        known: knownFor(only),
      });
      return { needChooser: false };
    },
    // Every 10 s. Pings the last known address of the chosen engine; never starts
    // or switches engines. Runs the slow CLI detection only when forced by a user
    // action, right after the engine went down, or when no address is known (at
    // most once a minute).
    async probeContainerRuntimes({ commit, dispatch, state }, options = {}) {
      if (state.containerRuntime.starting) {
        return state.dockerStatus;
      }
      const force = Boolean(options && options.force);
      const wasRunning = state.dockerStatus === "running";
      const { available } = state.containerRuntime;
      const nothingInstalled = !available.docker && !available.podman;
      const activationAtStart = engineActivationCount;
      const superseded = () => activationAtStart !== engineActivationCount;

      if (force || (nothingInstalled && detectionIsStale())) {
        commit("setAvailableRuntimes", detectRuntimes().available);
      }

      const connect = async (runtime) => {
        if (!runtime) {
          return false;
        }
        try {
          const connected = await pingRuntime(runtime);
          if (!connected || superseded()) {
            return false;
          }
          missedPings = 0;
          // Same engine: keep the cached object, so code holding it stays valid.
          if (engineId(connected) !== engineId(getCachedRuntime())) {
            setCachedRuntime(connected);
            commit("setActiveRuntime", connected);
          }
          commit("updateDockerStatus", "running");
          if (!wasRunning) {
            await dispatch("fetchDockerInfo");
          }
          return true;
        } catch {
          return false;
        }
      };

      const engine = chosenEngine(state);
      if (engine) {
        let runtime = getKnownRuntime(engine);
        if (!runtime && detectionIsStale()) {
          runtime = detectEngine(engine);
        }
        if (await connect(runtime)) {
          return "running";
        }
        if (wasRunning && !force && !superseded()) {
          console.log(`${engineDisplayName(engine)} stopped responding; re-detecting.`);
          if (await connect(detectEngine(engine))) {
            return "running";
          }
        }
      }

      if (superseded()) {
        return state.dockerStatus;
      }
      // Keep the engine through one missed ping, and while a workflow runs
      // (Stop needs it; the run itself notices a dead engine).
      if (wasRunning && !force && (state.workflowRunCount > 0 || (missedPings += 1) < 2)) {
        return state.dockerStatus;
      }
      missedPings = 0;
      setCachedRuntime(null);
      commit("setActiveRuntime", null);
      commit("updateDockerStatus", "stopped");
      return "stopped";
    },
    async setWorkingDir({ commit, state, dispatch }, mode) {
      let dirPath;
      console.log('step1');
      console.log(mode);
      try {
        // 1. Directory selection
        const { filePaths: [selectedDir] } = await dialog.showOpenDialog({
          title: "Select sequence files folder",
          properties: ["openDirectory", "showHiddenFiles"],
        });
        if (!selectedDir) return;
        dirPath = slash(selectedDir);
        
        } catch (err) {
          console.error('Scan error:', err);
        }
        console.log(dirPath);
        let mostCommonExtension = await dispatch("scanDirectory", { dirPath, mode });
        // Check if any supported files were found
        console.log(mostCommonExtension);
        if (!['.fastq', '.fq', '.fastq.gz', '.fq.gz'].includes(mostCommonExtension) && mode === "fastqcANDmultiqc") {
          console.log('step3')
          await Swal.fire({
            title: 'No supported files found',
            text: `The selected folder does not contain any supported files ('.fastq', '.fq', '.fastq.gz', '.fq.gz')`,
            icon: 'warning',
            confirmButtonText: 'OK',
            theme: 'dark'
          });
          return;
        }
        else if (['.fastq', '.fq', '.fastq.gz', '.fq.gz'].includes(mostCommonExtension) && mode === "fastqcANDmultiqc") {
          state.Qcheck.fileExtension = mostCommonExtension;
          state.Qcheck.folderPath = dirPath;
          return;
        }
        else if (mostCommonExtension == null) {
          await Swal.fire({
            title: 'No supported files found',
            text: `The selected folder or subfolders do not contain any supported files (${state.SUPPORTED_EXTENSIONS.join(', ')})`,
            icon: 'warning',
            confirmButtonText: 'OK',
            theme: 'dark'
          });
        }
        
        // Add the directory path now that we know it contains supported files
        commit("addInputDir", slash(dirPath));

        // 3. SweetAlert2 configuration
        const Queue = Swal.mixin({
          progressSteps: ['1', '2'],
          confirmButtonText: 'Confirm',
          showCancelButton: true,
          cancelButtonText: 'Cancel',
          allowOutsideClick: false,
          allowEscapeKey: false,
          theme: 'dark'
        });
        
        // 4. Organize extensions for the dropdown using array indices
        const extensions = {
          Uncompressed: {},
          Compressed: {}
        };
        
        // Use indices as keys
        state.SUPPORTED_EXTENSIONS.forEach((ext, index) => {
          if (ext.endsWith('.gz')) {
            extensions.Compressed[index] = ext;
          } else {
            extensions.Uncompressed[index] = ext;
          }
        });
        

        // 5. Execute steps
        const step1 = await Queue.fire({
          title: "Sequence files extension",
          currentProgressStep: 0,
          input: "select",
          inputOptions: extensions,
          inputValue: mostCommonExtension ? state.SUPPORTED_EXTENSIONS.indexOf(mostCommonExtension) : undefined,
          theme: 'dark',
          inputValidator: (value) => (value === '' || value === null ? 'Please select a file extension.' : undefined)
        });
        if (step1.isDismissed) return;
        
        const step2 = await Queue.fire({
          title: "Sequencing read types",
          currentProgressStep: 1,
          input: "select",
          inputOptions: { paired_end: "paired-end", single_end: "single-end" },
          inputValidator: (value) => (value === '' || value === null ? 'Please select a read type.' : undefined)
        });
        
        // 6. Process results
        if (step2.isConfirmed) {
          // Get the actual extension using the index
          const fileFormat = state.SUPPORTED_EXTENSIONS[step1.value].replace(/^\./, ''); // Remove leading dot
          const readType = step2.value;
          
          commit("addInputInfo", { readType, fileFormat });
          commit("setDADAmode", readType === "single_end" ? "SINGLE_END" : "FORWARD");
          commit("toggle_PE_SE_scripts", readType);
        }
        
        console.log(state.data.readType);
        console.log(state.data.fileFormat); 
        console.log(state.data.dada2mode);
        console.log(state.inputDir);

    },
    async scanDirectory({ getters }, payload) {
      const { dirPath, mode } = payload;
      console.log(mode);

      // Read the directory contents asynchronously (non-blocking)
      async function readDirectoryAsync(targetDirPath) {
        try {
          const entryNames = await fs.promises.readdir(targetDirPath);
          const entries = await Promise.all(
            entryNames.map(async (entryName) => {
              const fullPath = path.join(targetDirPath, entryName);
              try {
                const stats = await fs.promises.stat(fullPath);
                return { name: entryName, path: fullPath, stats };
              } catch (err) {
                console.error("stat failed for", fullPath, err);
                return null; // Skip entries that fail to stat
              }
            })
          );

          const validEntries = entries.filter(Boolean);
          const files = validEntries
            .filter((entry) => entry.stats.isFile())
            .map((entry) => entry.name);
          const subdirectories = validEntries
            .filter((entry) => entry.stats.isDirectory())
            .map((entry) => entry.name);

          console.log(files);
          return { files, subdirectories };
        } catch (error) {
          console.error("readDirectory failed:", error);
          return { files: [], subdirectories: [] };
        }
      }

      try {
        const { files, subdirectories } = await readDirectoryAsync(dirPath);

        console.log(files);
        console.log(subdirectories);

        let mostCommonExtension = getters.mostCommonExtenson(files);
        console.log(mostCommonExtension);

        // Count how many files at root match the most common extension
        const rootMatchCount = mostCommonExtension
          ? files.filter((f) => f.toLowerCase().endsWith(mostCommonExtension)).length
          : 0;

        // For fastqcANDmultiqc, do NOT scan subdirectories; always trust root if any supported file exists
        if (mode === "fastqcANDmultiqc") {
          return mostCommonExtension; // may be null if no supported files are found at root
        }

        if (mostCommonExtension == null || rootMatchCount < 2) {
          // Flat folder: accept a single supported file (e.g. one PacBio/ONT .fastq.gz)
          if (subdirectories.length === 0) {
            return mostCommonExtension;
          }

          // Collect extensions from subdirectories in parallel
          const subdirExtensions = await Promise.all(
            subdirectories.map(async (subdirectory) => {
              const subPath = path.join(dirPath, subdirectory);
              console.log(subPath);
              const { files: subFiles } = await readDirectoryAsync(subPath);
              console.log(subFiles);
              const ext = getters.mostCommonExtenson(subFiles);
              return ext || null;
            })
          );

          const extensions = subdirExtensions.filter(Boolean);

          // Edge Case: All subdirectories returned empty
          if (extensions.length === 0) {
            return null; // or a default like "unknown"
          }

          return getters.mostCommonInList(extensions);
        } else {
          return mostCommonExtension;
        }
      } catch (error) {
        console.error("scanDirectory failed:", error);
        return null;
      }
    },
    async startDockerStatusMonitoring({ dispatch }) {
      let probing = false;
      const checkDockerStatus = async () => {
        if (probing) {
          return;
        }
        probing = true;
        try {
          await dispatch("probeContainerRuntimes");
        } finally {
          probing = false;
        }
      };
      checkDockerStatus();
      setInterval(checkDockerStatus, 10000);
    },
  },
  modules: {},
});
