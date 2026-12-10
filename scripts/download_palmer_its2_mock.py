#!/usr/bin/env python3
"""Download the Palmer 2018 BioMock-standards ITS2 library and its metadata.

SRR7109326 is one Illumina MiSeq run of an equimolar, post-PCR mix of cloned
fungal ITS sequences (BioMockStds). The primers are fITS7 and ITS4, which is
the amplicon the OptimOTU model f/gITS7_ITS4.cm was built for.

The reads land in testData/palmer-its2-mock, which is already gitignored.
Python 3 standard library only.

    python scripts/download_palmer_its2_mock.py
    python scripts/download_palmer_its2_mock.py --out D:\\data\\palmer-its2-mock
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

STUDY_ACCESSION = "PRJNA305924"
RUN_ACCESSION = "SRR7109326"
SAMPLE_ACCESSION = "SAMN09012302"
LIBRARY_NAME = "BioMockStds"

RUN_FIELDS = (
    "run_accession,sample_accession,sample_title,sample_alias,library_name,"
    "library_layout,instrument_platform,instrument_model,library_strategy,"
    "read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes,scientific_name"
)
SAMPLE_FIELDS = (
    "sample_accession,sample_title,sample_alias,description,sample_description"
)

FORWARD_PRIMER = "GTGARTCATCGAATCTTTG"
REVERSE_PRIMER = "TCCTCCGCTTATTGATATGC"

METADATA_URLS = {
    "BioMockStds.known.tsv": (
        "https://raw.githubusercontent.com/peterjc/thapbi-pict/master/"
        "examples/synthetic_mycobiome/BioMockStds.known.tsv"
    ),
    "amptk_mock2.fa": (
        "https://raw.githubusercontent.com/nextgenusfs/amptk/master/"
        "amptk/DB/amptk_mock2.fa"
    ),
    "amptk_mock3.fa": (
        "https://raw.githubusercontent.com/nextgenusfs/amptk/master/"
        "amptk/DB/amptk_mock3.fa"
    ),
}

USER_AGENT = "pipecraft-palmer-its2-mock/1.0"
REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT = REPO_ROOT / "testData" / "palmer-its2-mock"

# ENA file report fetched 9 Dec 2026. Used when the portal search is empty.
FALLBACK_RUNS = """run_accession\tsample_accession\tsample_title\tsample_alias\tlibrary_name\tlibrary_layout\tinstrument_platform\tinstrument_model\tlibrary_strategy\tread_count\tbase_count\tfastq_ftp\tfastq_md5\tfastq_bytes\tscientific_name
SRR7109326\tSAMN09012302\tMetagenome or environmental sample from metagenome\tBioMockStds\tm6-stds\tPAIRED\tILLUMINA\tIllumina MiSeq\tAMPLICON\t817764\t492293928\tftp.sra.ebi.ac.uk/vol1/fastq/SRR710/006/SRR7109326/SRR7109326_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR710/006/SRR7109326/SRR7109326_2.fastq.gz\td0712e4aea83301b074b2dbc39cc63ed;923bf66c9c51699e5a7ec8faa3fb6318\t104789936;123327235\tmetagenome
"""


def parse_args():
    parser = argparse.ArgumentParser(
        description="Download the Palmer 2018 BioMock-standards ITS2 reads and metadata."
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=DEFAULT_OUT,
        help="Output directory (default: testData/palmer-its2-mock)",
    )
    return parser.parse_args()


def fetch_text(url, timeout=120):
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return response.read().decode("utf-8", errors="replace")


def ena_search(result, query, fields, timeout=120):
    params = urllib.parse.urlencode(
        {
            "result": result,
            "query": query,
            "fields": fields,
            "format": "tsv",
            "limit": "5",
        },
        quote_via=urllib.parse.quote,
    )
    return fetch_text("https://www.ebi.ac.uk/ena/portal/api/search?" + params, timeout=timeout)


def parse_tsv(text):
    lines = [line for line in text.splitlines() if line.strip()]
    if not lines:
        return []
    header = lines[0].split("\t")
    rows = []
    for line in lines[1:]:
        parts = line.split("\t")
        if len(parts) < len(header):
            parts.extend([""] * (len(header) - len(parts)))
        rows.append(dict(zip(header, parts)))
    return rows


def https_url(ftp_path):
    path = ftp_path.strip()
    if path.startswith("ftp://"):
        path = path[len("ftp://") :]
    if path.startswith("http://") or path.startswith("https://"):
        return path
    return "https://" + path


def split_field(value):
    if not value:
        return []
    return [part for part in value.split(";") if part]


def md5_file(path):
    digest = hashlib.md5()
    with path.open("rb") as handle:
        while True:
            chunk = handle.read(1024 * 1024)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def download_file(url, dest, expected_md5="", expected_bytes=""):
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and expected_md5 and md5_file(dest) == expected_md5:
        print("  already present  " + dest.name, flush=True)
        return
    if dest.exists() and not expected_md5:
        print("  already present  " + dest.name, flush=True)
        return

    partial = dest.with_suffix(dest.suffix + ".part")
    last_error = None
    for attempt in range(1, 4):
        if partial.exists():
            try:
                partial.unlink()
            except PermissionError:
                pass
        request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        print("  downloading      " + dest.name + "  attempt " + str(attempt), flush=True)
        try:
            with urllib.request.urlopen(request, timeout=120) as response, partial.open("wb") as handle:
                while True:
                    chunk = response.read(1024 * 1024)
                    if not chunk:
                        break
                    handle.write(chunk)
            size = partial.stat().st_size
            if expected_bytes and size != int(expected_bytes):
                raise RuntimeError(
                    dest.name + " size mismatch: expected " + expected_bytes + ", got " + str(size)
                )
            if expected_md5:
                actual = md5_file(partial)
                if actual != expected_md5:
                    raise RuntimeError(
                        dest.name + " md5 mismatch: expected " + expected_md5 + ", got " + actual
                    )
            partial.replace(dest)
            return
        except (urllib.error.URLError, RuntimeError, TimeoutError, PermissionError) as error:
            last_error = error
            try:
                if partial.exists():
                    partial.unlink()
            except PermissionError:
                pass
            if attempt == 3:
                break
            time.sleep(2)
    raise RuntimeError(str(last_error))


def load_run():
    print("Fetching ENA record", flush=True)
    try:
        run_tsv = ena_search("read_run", "run_accession=" + RUN_ACCESSION, RUN_FIELDS, timeout=25)
    except (urllib.error.URLError, TimeoutError, OSError) as error:
        print("ENA search failed: " + str(error), flush=True)
        run_tsv = ""
    rows = [row for row in parse_tsv(run_tsv) if row.get("run_accession") == RUN_ACCESSION]
    if len(rows) == 1 and split_field(rows[0].get("fastq_ftp", "")):
        if not run_tsv.endswith("\n"):
            run_tsv += "\n"
        return run_tsv, rows[0]
    print("ENA returned no run table. Using the saved file list from 9 Dec 2026.", flush=True)
    rows = parse_tsv(FALLBACK_RUNS)
    return FALLBACK_RUNS, rows[0]


def write_text(path, text):
    if text and not text.endswith("\n"):
        text += "\n"
    path.write_text(text, encoding="utf-8", newline="\n")


def primer_matches(sequence):
    """fITS7 is GTGARTCATCGAATCTTTG. R is A or G."""
    if len(sequence) < 19:
        return False
    base = sequence[:19].upper()
    return base[:4] == "GTGA" and base[4] in ("A", "G") and base[5:] == "TCATCGAATCTTTG"


def inspect_reads(path, limit=2000):
    prefix_counts = {}
    primer_hits = 0
    quality_chars = set()
    seen = 0
    with gzip.open(path, "rt", encoding="ascii", errors="replace") as handle:
        while seen < limit:
            header = handle.readline()
            if not header:
                break
            sequence = handle.readline().strip()
            handle.readline()
            quality = handle.readline().strip()
            if not sequence or not quality:
                break
            prefix = sequence[:19]
            prefix_counts[prefix] = prefix_counts.get(prefix, 0) + 1
            if primer_matches(sequence):
                primer_hits += 1
            quality_chars.update(quality)
            seen += 1
    top = sorted(prefix_counts.items(), key=lambda item: item[1], reverse=True)[:8]
    return {
        "reads": seen,
        "primer_hits": primer_hits,
        "quality_chars": "".join(sorted(quality_chars)),
        "top": top,
    }


def write_read_check(metadata_dir, r1_path):
    print("Checking the first reads of " + r1_path.name, flush=True)
    report = inspect_reads(r1_path)
    lines = [
        "First " + str(report["reads"]) + " reads of " + r1_path.name,
        "Reads whose R1 starts with fITS7 (GTGARTCATCGAATCTTTG): "
        + str(report["primer_hits"]),
        "Distinct quality characters seen: " + (report["quality_chars"] or "(none)"),
        "",
        "Most common 19-base starts:",
    ]
    for prefix, count in report["top"]:
        lines.append("  " + str(count) + "  " + prefix)
    if len(report["quality_chars"]) <= 1:
        lines.extend(
            [
                "",
                "Quality letters do not vary in this sample of reads.",
                "DADA2 and OptimOTU need a range of quality scores to learn an error model.",
            ]
        )
    write_text(metadata_dir / "read_check.txt", "\n".join(lines))
    return report


def write_notes(metadata_dir, row, report):
    primer_line = "Not measured."
    quality_line = "Not measured."
    if report:
        primer_line = (
            str(report["primer_hits"])
            + " of the first "
            + str(report["reads"])
            + " R1 reads start with fITS7."
        )
        if len(report["quality_chars"]) <= 1:
            quality_line = (
                "The sampled R1 quality letters do not vary ("
                + (report["quality_chars"] or "none")
                + "). See read_check.txt."
            )
        else:
            quality_line = (
                "The sampled R1 reads use more than one quality letter ("
                + report["quality_chars"]
                + ")."
            )
    lines = [
        "Palmer et al. 2018 BioMock-standards",
        "",
        "Study: " + STUDY_ACCESSION,
        "Run: " + row["run_accession"],
        "Sample: " + row.get("sample_accession", SAMPLE_ACCESSION),
        "Sample alias: " + row.get("sample_alias", LIBRARY_NAME),
        "Library name on the instrument: " + row.get("library_name", ""),
        "Scientific name: " + row.get("scientific_name", "metagenome"),
        "Instrument: " + row.get("instrument_model", "Illumina MiSeq"),
        "Layout: " + row.get("library_layout", "PAIRED"),
        "Read pairs: " + row.get("read_count", ""),
        "Bases: " + row.get("base_count", ""),
        "Paper: Palmer, Jusino, Banik and Lindner, PeerJ 2018.",
        "DOI: 10.7717/peerj.4925",
        "ENA: https://www.ebi.ac.uk/ena/browser/view/" + RUN_ACCESSION,
        "",
        "What the sample is",
        "An equimolar mix of PCR products from cloned fungal ITS sequences.",
        "The clones come from 26 cultures. The mix was combined after PCR,",
        "so this run is the BioMock-standards library, not the mixed-plasmid PCR.",
        "amptk_mock2.fa has the 26 cloned sequences.",
        "amptk_mock3.fa has the 23 that remained after three members were dropped",
        "from later sequencing comparisons.",
        "BioMockStds.known.tsv is the THAPBI PICT expected-species table for this run.",
        "The spellings in that table are the ones published with the example.",
        "",
        "Marker and primers, both written 5' to 3'",
        "Region: ITS2.",
        "Forward primer fITS7: " + FORWARD_PRIMER,
        "Reverse primer ITS4: " + REVERSE_PRIMER,
        "OptimOTU model: f/gITS7_ITS4.cm. The fungi switch resets the model to",
        "ITS3_ITS4.cm, so the model has to be changed after choosing fungi.",
        "Orientation setting: fwd, if R1 starts with fITS7.",
        "Measured on this file: " + primer_line,
        "Enter both primer strings as written here. The OptimOTU reverse-primer",
        "tooltip says 3'-5', and the value already in the form is the 5'-3' ITS4",
        "sequence. The manual example uses that 5'-3' sequence.",
        "",
        "Quality scores",
        quality_line,
        "",
        "Where to point PipeCraft",
        "OptimOTU reads run folders inside the selected directory. Select",
        "  sequences/01_raw",
        "That folder contains Run1. Extension fastq.gz, read type paired-end.",
        "DADA2, vsearch OTUs, UNOISE3, and the quality check read the files in",
        "the selected folder. Select",
        "  sequences/01_raw/Run1",
        "The file names are BioMockStds_R1.fastq.gz and BioMockStds_R2.fastq.gz.",
        "",
        "This is one full MiSeq sample, about 818,000 pairs. The PipeCraft",
        "manual's 1-CPU note is for the tiny tutorial zip, not for this run.",
        "",
    ]
    write_text(metadata_dir / "NOTES.txt", "\n".join(lines))


def write_primers(metadata_dir):
    text = "\n".join(
        [
            "forward_primer: " + FORWARD_PRIMER + "  # fITS7, 5' to 3'",
            "reverse_primer: " + REVERSE_PRIMER + "  # ITS4, 5' to 3'",
            "model_file: f/gITS7_ITS4.cm",
            "seq_orientation: fwd",
            "",
        ]
    )
    write_text(metadata_dir / "primers.txt", text)


def write_manifest(metadata_dir, manifest):
    header = "local_path\turl\tmd5\trun_accession\tlibrary_name\n"
    body = []
    for item in manifest:
        body.append(
            "\t".join(
                [
                    item["local_path"],
                    item["url"],
                    item["md5"],
                    item["run_accession"],
                    item["library_name"],
                ]
            )
        )
    write_text(metadata_dir / "files.tsv", header + "\n".join(body))


def main():
    args = parse_args()
    out_dir = args.out.resolve()
    metadata_dir = out_dir / "metadata"
    metadata_dir.mkdir(parents=True, exist_ok=True)
    run_dir = out_dir / "sequences" / "01_raw" / "Run1"
    run_dir.mkdir(parents=True, exist_ok=True)

    run_tsv, row = load_run()
    write_text(metadata_dir / "runs.tsv", run_tsv)
    write_primers(metadata_dir)

    try:
        sample_tsv = ena_search(
            "sample", "sample_accession=" + SAMPLE_ACCESSION, SAMPLE_FIELDS, timeout=25
        )
        write_text(metadata_dir / "sample.tsv", sample_tsv)
    except (urllib.error.URLError, TimeoutError, OSError) as error:
        print("Sample table was not refreshed: " + str(error), flush=True)

    try:
        sample_xml = fetch_text(
            "https://www.ebi.ac.uk/ena/browser/api/xml/" + SAMPLE_ACCESSION, timeout=25
        )
        write_text(metadata_dir / "sample.xml", sample_xml)
    except (urllib.error.URLError, TimeoutError, OSError) as error:
        print("Sample XML was not refreshed: " + str(error), flush=True)

    for name, url in METADATA_URLS.items():
        print("Fetching " + name, flush=True)
        try:
            download_file(url, metadata_dir / name)
        except (urllib.error.URLError, TimeoutError, OSError, RuntimeError) as error:
            print(name + " was not refreshed: " + str(error), flush=True)

    urls = split_field(row["fastq_ftp"])
    md5s = split_field(row["fastq_md5"])
    sizes = split_field(row["fastq_bytes"])
    if len(urls) < 2:
        raise RuntimeError("Expected two FASTQ files for " + RUN_ACCESSION)

    manifest = []
    local_names = ("BioMockStds_R1.fastq.gz", "BioMockStds_R2.fastq.gz")
    for index, url in enumerate(urls[:2]):
        dest = run_dir / local_names[index]
        digest = md5s[index] if index < len(md5s) else ""
        size = sizes[index] if index < len(sizes) else ""
        download_file(https_url(url), dest, digest, size)
        manifest.append(
            {
                "local_path": dest.relative_to(out_dir).as_posix(),
                "url": https_url(url),
                "md5": digest,
                "run_accession": RUN_ACCESSION,
                "library_name": LIBRARY_NAME,
            }
        )

    report = write_read_check(metadata_dir, run_dir / local_names[0])
    write_notes(metadata_dir, row, report)
    write_manifest(metadata_dir, manifest)
    print("Saved " + str(len(manifest)) + " read files in " + str(out_dir), flush=True)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except urllib.error.URLError as error:
        print("Download failed: " + str(error), file=sys.stderr)
        sys.exit(1)
    except RuntimeError as error:
        print(str(error), file=sys.stderr)
        sys.exit(1)
