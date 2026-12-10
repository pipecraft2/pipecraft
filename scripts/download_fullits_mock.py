#!/usr/bin/env python3
"""Download the PRJEB108994 MOCK community and its metadata.

Sample MOCK (SAMEA121908003) is one mock community of 103 fungal fruiting
bodies. It was sequenced twice on Illumina, PacBio Revio, and Oxford Nanopore
MinION. This script downloads those six runs and writes the ENA records plus
the primer files from the study repository.

The reads land in testData/fullITS-mock, which is already gitignored.
Python 3 standard library only.

    python scripts/download_fullits_mock.py
    python scripts/download_fullits_mock.py --out D:\\data\\fullITS-mock
    python scripts/download_fullits_mock.py --include-bam
"""

from __future__ import annotations

import argparse
import hashlib
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

STUDY_ACCESSION = "PRJEB108994"
SAMPLE_ACCESSION = "SAMEA121908003"
SAMPLE_TITLE = "MOCK"
RUN_ACCESSIONS = (
    "ERR16773638",
    "ERR16773639",
    "ERR16773545",
    "ERR16773546",
    "ERR16773453",
    "ERR16773454",
)

RUN_FIELDS = (
    "run_accession,sample_title,sample_accession,library_name,"
    "instrument_platform,instrument_model,library_layout,library_strategy,"
    "library_source,library_selection,read_count,base_count,nominal_length,"
    "fastq_ftp,fastq_md5,fastq_bytes,submitted_ftp,submitted_md5,submitted_bytes"
)
SAMPLE_FIELDS = (
    "sample_accession,sample_title,sample_alias,description,sample_description"
)

STUDY_REPO = (
    "https://raw.githubusercontent.com/Mycology-Microbiology-Center/"
    "fullITS-multiplatform-eval/main"
)
PRIMER_FILES = ("primers.fas", "bcGenes.txt")

USER_AGENT = "pipecraft-fullits-mock/1.0"
REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT = REPO_ROOT / "testData" / "fullITS-mock"


def parse_args():
    parser = argparse.ArgumentParser(
        description="Download the PRJEB108994 MOCK reads and metadata."
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=DEFAULT_OUT,
        help="Output directory (default: testData/fullITS-mock)",
    )
    parser.add_argument(
        "--include-bam",
        action="store_true",
        help="Also download the Nanopore BAM files. FunBarONT reads the FASTQ.",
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
            "limit": "20",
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


def download_file(url, dest, expected_md5, expected_bytes=""):
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and expected_md5 and md5_file(dest) == expected_md5:
        print("  already present  " + dest.name, flush=True)
        return

    partial = dest.with_suffix(dest.suffix + ".part")
    last_error = None
    for attempt in range(1, 4):
        if partial.exists():
            partial.unlink()
        request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        print("  downloading      " + dest.name + "  attempt " + str(attempt), flush=True)
        try:
            with urllib.request.urlopen(request, timeout=60) as response, partial.open("wb") as handle:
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


# Saved ENA file report from 8 Dec 2026. Used when the portal search returns
# an empty table, which it does during short outages.
FALLBACK_RUNS = """run_accession\tsample_title\tsample_accession\tlibrary_name\tinstrument_platform\tinstrument_model\tlibrary_layout\tlibrary_strategy\tlibrary_source\tlibrary_selection\tread_count\tbase_count\tnominal_length\tfastq_ftp\tfastq_md5\tfastq_bytes\tsubmitted_ftp\tsubmitted_md5\tsubmitted_bytes
ERR16773454\tMOCK\tSAMEA121908003\tNANOvs__MOCK_2\tOXFORD_NANOPORE\tMinION\tSINGLE\tAMPLICON\tMETAGENOMIC\tPCR\t22273\t20574864\t\tftp.sra.ebi.ac.uk/vol1/fastq/ERR167/054/ERR16773454/ERR16773454.fastq.gz\tec9756ad55e7aba5da30de9353c5928e\t17424790\tftp.sra.ebi.ac.uk/vol1/run/ERR167/ERR16773454/NANOvs__MOCK_2.bam\tbee04e11a4a27e84105891e2e989e51f\t29416298
ERR16773545\tMOCK\tSAMEA121908003\tPACBvs__MOCK\tPACBIO_SMRT\tRevio\tSINGLE\tAMPLICON\tMETAGENOMIC\tPCR\t19722\t16564324\t\tftp.sra.ebi.ac.uk/vol1/fastq/ERR167/045/ERR16773545/ERR16773545.fastq.gz\ta0301241d8dc9790792dbb6a5a8befd8\t2980679\tftp.sra.ebi.ac.uk/vol1/run/ERR167/ERR16773545/PACBvs__MOCK.fastq.gz\t042a209c0c95958ad01c9b51f1c2acf6\t2985182
ERR16773546\tMOCK\tSAMEA121908003\tPACBvs__MOCK_2\tPACBIO_SMRT\tRevio\tSINGLE\tAMPLICON\tMETAGENOMIC\tPCR\t32411\t27536470\t\tftp.sra.ebi.ac.uk/vol1/fastq/ERR167/046/ERR16773546/ERR16773546.fastq.gz\t149d64a15b5eecfd04c09012f829b6d5\t4655534\tftp.sra.ebi.ac.uk/vol1/run/ERR167/ERR16773546/PACBvs__MOCK_2.fastq.gz\tde63f777961d9aa45ea8f04084fb4d87\t4658687
ERR16773638\tMOCK\tSAMEA121908003\tILLUvs__MOCK\tILLUMINA\tIllumina iSeq 100\tPAIRED\tAMPLICON\tMETAGENOMIC\tPCR\t54190\t26823822\t\tftp.sra.ebi.ac.uk/vol1/fastq/ERR167/038/ERR16773638/ERR16773638_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/ERR167/038/ERR16773638/ERR16773638_2.fastq.gz\tcd6d973929347f7793cf69a9f9b3f717;5275d49c1c34096cd7140499c9006b15\t2485006;3249373\tftp.sra.ebi.ac.uk/vol1/run/ERR167/ERR16773638/ILLUvs__MOCK_R1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/run/ERR167/ERR16773638/ILLUvs__MOCK_R2.fastq.gz\t3c06735cdfb761a4ec8a71c8165112d1;c5aa0cd11e71563f5828a1d6f81e5c7a\t4153771;5077174
ERR16773639\tMOCK\tSAMEA121908003\tILLUvs__MOCK_2\tILLUMINA\tIllumina iSeq 100\tPAIRED\tAMPLICON\tMETAGENOMIC\tPCR\t118440\t58625475\t\tftp.sra.ebi.ac.uk/vol1/fastq/ERR167/039/ERR16773639/ERR16773639_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/ERR167/039/ERR16773639/ERR16773639_2.fastq.gz\t13f843492dfc7a8d7e06d97d0e710ee1;37254080f5d1da823e0f5828b5e61652\t5801787;8147162\tftp.sra.ebi.ac.uk/vol1/run/ERR167/ERR16773639/ILLUvs__MOCK_2_R1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/run/ERR167/ERR16773639/ILLUvs__MOCK_2_R2.fastq.gz\t8cdc90e23841ddad58a462503507f6f5;a040a76f956989c7daeb3260364cc87b\t9717123;12479367
ERR16773453\tMOCK\tSAMEA121908003\tNANOvs__MOCK\tOXFORD_NANOPORE\tMinION\tSINGLE\tAMPLICON\tMETAGENOMIC\tPCR\t7319\t6746662\t\tftp.sra.ebi.ac.uk/vol1/fastq/ERR167/053/ERR16773453/ERR16773453.fastq.gz\t0b938211b2ef8bd3995b21d94f36b297\t5606244\tftp.sra.ebi.ac.uk/vol1/run/ERR167/ERR16773453/NANOvs__MOCK.bam\t8abdcf863cee04b66a8876dcdd392c0d\t9557998
"""


def mock_rows(tsv_text):
    return [row for row in parse_tsv(tsv_text) if row.get("sample_title") == SAMPLE_TITLE]


def load_mock_runs():
    queries = (
        "sample_accession=" + SAMPLE_ACCESSION,
        " OR ".join("run_accession=" + accession for accession in RUN_ACCESSIONS),
    )
    for query in queries:
        print("Fetching ENA records", flush=True)
        try:
            run_tsv = ena_search("read_run", query, RUN_FIELDS, timeout=25)
        except (urllib.error.URLError, TimeoutError, OSError) as error:
            print("ENA search failed: " + str(error), flush=True)
            continue
        rows = mock_rows(run_tsv)
        if len(rows) == len(RUN_ACCESSIONS):
            if not run_tsv.endswith("\n"):
                run_tsv += "\n"
            return run_tsv, rows
    print("ENA returned no run table. Using the saved file list from 8 Dec 2026.", flush=True)
    return FALLBACK_RUNS, mock_rows(FALLBACK_RUNS)


def choose_files(row, include_bam):
    """Return (url, md5, byte count, relative path) for the files PipeCraft can read."""
    platform = row["instrument_platform"]
    library = row["library_name"]
    fastq_urls = split_field(row["fastq_ftp"])
    fastq_md5 = split_field(row["fastq_md5"])
    fastq_bytes = split_field(row["fastq_bytes"])
    submitted_urls = split_field(row["submitted_ftp"])
    submitted_md5 = split_field(row["submitted_md5"])
    submitted_bytes = split_field(row["submitted_bytes"])

    if platform == "ILLUMINA":
        use_submitted = bool(submitted_urls)
        urls = submitted_urls or fastq_urls
        md5s = submitted_md5 if use_submitted else fastq_md5
        sizes = submitted_bytes if use_submitted else fastq_bytes
        chosen = []
        for index, url in enumerate(urls):
            name = Path(url).name
            if not use_submitted:
                name = library + ("_R1.fastq.gz" if index == 0 else "_R2.fastq.gz")
            chosen.append(
                (url, md5_at(md5s, index), md5_at(sizes, index), Path("illumina") / name)
            )
        return chosen

    if platform == "PACBIO_SMRT":
        use_submitted = bool(submitted_urls)
        url = (submitted_urls or fastq_urls)[0]
        md5 = md5_at(submitted_md5 if use_submitted else fastq_md5, 0)
        size = md5_at(submitted_bytes if use_submitted else fastq_bytes, 0)
        folder = library.split("__", 1)[-1]
        return [(url, md5, size, Path("pacbio") / folder / Path(url).name)]

    chosen = []
    if fastq_urls:
        chosen.append(
            (
                fastq_urls[0],
                md5_at(fastq_md5, 0),
                md5_at(fastq_bytes, 0),
                Path("nanopore") / (library + ".fastq.gz"),
            )
        )
    if include_bam:
        for index, url in enumerate(submitted_urls):
            if url.endswith(".bam"):
                chosen.append(
                    (
                        url,
                        md5_at(submitted_md5, index),
                        md5_at(submitted_bytes, index),
                        Path("nanopore") / "bam" / Path(url).name,
                    )
                )
    return chosen


def md5_at(values, index):
    if index >= len(values):
        return ""
    return values[index]


def write_notes(metadata_dir, rows):
    lines = [
        "PRJEB108994 MOCK community",
        "",
        "Sample title: MOCK",
        "Sample accession: " + SAMPLE_ACCESSION,
        "Study: " + STUDY_ACCESSION,
        "Description: Mock community composed of 103 heterospecific fungal fruiting body specimens.",
        "Scientific name: fungus metagenome (taxon 1670606).",
        "Alias: Benchmarks__MOCK. Secondary accession: ERS29406397.",
        "Collected: 2022-07-19, Estonia. Center: University of Tartu.",
        "Source: https://www.ebi.ac.uk/ena/browser/view/" + STUDY_ACCESSION,
        "Study repository: https://github.com/Mycology-Microbiology-Center/fullITS-multiplatform-eval",
        "",
        "Marker: full-length eukaryotic ITS.",
        "Forward primer ITS9mun (5' to 3'): GTACACACCGCCCGTCG",
        "Reverse primer ITS4ngsUni, as used by NextITS (5' to 3'): CCTSCSCTTANTDATATGC",
        "The same reverse primer is stored reverse-complemented in primers.fas, after '...':",
        "  GCATATHANTAAGSGSAGGcg",
        "Expected amplicon length in bcGenes.txt: 450 to 3001 bp.",
        "Library: AMPLICON, source METAGENOMIC, selection PCR.",
        "",
        "Each instrument has two libraries, MOCK and MOCK_2.",
        "The study describes these as 30-cycle and 35-cycle PCR technical replicates.",
        "The ENA record does not say which suffix is which cycle count.",
        "",
        "ENA records the Illumina instrument as Illumina iSeq 100.",
        "The paper and the study repository describe Illumina MiSeq i100 2x500.",
        "Nanopore basecalling in the study repository is dna_r10.4.1_e8.2_400bps_sup@v5.2.0.",
        "In FunBarONT set Medaka to r1041_e82_400bps_sup_v5.2.0.",
        "The default HAC v4.3.0 model does not match these reads.",
        "A reference FASTA is not part of this download. FunBarONT still needs one.",
        "",
        "Folders:",
        "  illumina/   both paired-end libraries. PipeCraft matches _R1 and _R2.",
        "  pacbio/     one subfolder per library, which is the NextITS run layout.",
        "  nanopore/   both FASTQ files in one folder, which is the FunBarONT layout.",
        "",
        "Runs:",
    ]
    for row in rows:
        lines.append(
            "  {run}  {library}  {platform} {model}  {layout}  reads={reads}".format(
                run=row["run_accession"],
                library=row["library_name"],
                platform=row["instrument_platform"],
                model=row["instrument_model"],
                layout=row["library_layout"],
                reads=row["read_count"],
            )
        )
    lines.extend(
        [
            "",
            "Citation: Tedersoo et al. 2026, Molecular Ecology Resources.",
            "DOI: 10.1111/1755-0998.70189",
            "",
        ]
    )
    (metadata_dir / "NOTES.txt").write_text("\n".join(lines), encoding="utf-8", newline="\n")


def write_manifest(metadata_dir, manifest):
    header = "local_path\turl\tmd5\trun_accession\tlibrary_name\tinstrument_platform\n"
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
                    item["instrument_platform"],
                ]
            )
        )
    text = header + "\n".join(body) + "\n"
    (metadata_dir / "files.tsv").write_text(text, encoding="utf-8", newline="\n")


def main():
    args = parse_args()
    out_dir = args.out.resolve()
    metadata_dir = out_dir / "metadata"
    metadata_dir.mkdir(parents=True, exist_ok=True)

    run_tsv, rows = load_mock_runs()
    if len(rows) != len(RUN_ACCESSIONS):
        raise SystemExit("The saved MOCK file list is incomplete.")
    (metadata_dir / "runs.tsv").write_text(run_tsv, encoding="utf-8", newline="\n")

    try:
        sample_tsv = ena_search("sample", "sample_accession=" + SAMPLE_ACCESSION, SAMPLE_FIELDS, timeout=25)
        (metadata_dir / "sample.tsv").write_text(sample_tsv, encoding="utf-8", newline="\n")
    except (urllib.error.URLError, TimeoutError, OSError) as error:
        print("Sample table was not refreshed: " + str(error), flush=True)

    sample_xml_url = "https://www.ebi.ac.uk/ena/browser/api/xml/" + SAMPLE_ACCESSION
    try:
        sample_xml = fetch_text(sample_xml_url, timeout=25)
        (metadata_dir / "sample.xml").write_text(sample_xml, encoding="utf-8", newline="\n")
    except (urllib.error.URLError, TimeoutError, OSError) as error:
        print("Sample XML was not refreshed: " + str(error), flush=True)

    for name in PRIMER_FILES:
        print("Fetching " + name, flush=True)
        try:
            text = fetch_text(STUDY_REPO + "/" + name, timeout=25)
        except (urllib.error.URLError, TimeoutError, OSError) as error:
            print(name + " was not refreshed: " + str(error), flush=True)
            continue
        (metadata_dir / name).write_text(text, encoding="utf-8", newline="\n")

    write_notes(metadata_dir, rows)

    manifest = []
    for row in rows:
        print(row["library_name"] + "  " + row["instrument_platform"], flush=True)
        for ftp_path, digest, size, relative in choose_files(row, args.include_bam):
            dest = out_dir / relative
            download_file(https_url(ftp_path), dest, digest, size)
            manifest.append(
                {
                    "local_path": relative.as_posix(),
                    "url": https_url(ftp_path),
                    "md5": digest,
                    "run_accession": row["run_accession"],
                    "library_name": row["library_name"],
                    "instrument_platform": row["instrument_platform"],
                }
            )
            time.sleep(0.2)

    write_manifest(metadata_dir, manifest)
    print("Saved " + str(len(manifest)) + " files in " + str(out_dir), flush=True)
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
