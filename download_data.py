#!/usr/bin/env python3
"""Fetch every data file the analysis notebook needs into data/.

    python download_data.py            # fetch whatever is missing
    python download_data.py --force    # re-fetch everything
    python download_data.py --skip-r   # gene-set files only; never run R

IMvigor210 ships only as an R object, so its CSVs are exported by data/imvigor210_download.R
(needs Rscript). The MSigDB and NCBI files are plain downloads. Standard library only.
"""
import argparse
import gzip
import shutil
import subprocess
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA_DIR = ROOT / "data"
R_SCRIPT = DATA_DIR / "imvigor210_download.R"

MSIGDB_VERSION = "2024.1.Hs"
HALLMARK_FILE = DATA_DIR / f"h.all.v{MSIGDB_VERSION}.entrez.gmt"
HALLMARK_URL = ("https://data.broadinstitute.org/gsea-msigdb/msigdb/release/"
                f"{MSIGDB_VERSION}/{HALLMARK_FILE.name}")
GENE_INFO_FILE = DATA_DIR / "Homo_sapiens.gene_info.gz"
GENE_INFO_URL = f"https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/{GENE_INFO_FILE.name}"
R_OUTPUTS = [DATA_DIR / "imvigor210_counts.csv", DATA_DIR / "imvigor210_clinical.csv"]

REQUIRED_FILES = [*R_OUTPUTS, HALLMARK_FILE, GENE_INFO_FILE]


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--force", action="store_true", help="re-fetch every file")
    parser.add_argument("--skip-r", action="store_true", help="do not run the R export")
    return parser.parse_args()


def export_imvigor210(force, skip_r):
    """Run the R export if the IMvigor210 CSVs are missing (or --force)."""
    if skip_r or (all(p.exists() for p in R_OUTPUTS) and not force):
        print("[skip] IMvigor210 CSVs")
        return
    rscript = shutil.which("Rscript") or sys.exit(
        "ERROR: Rscript not found. Install R 4.x, e.g. on Ubuntu/WSL:\n"
        "  sudo apt install r-base r-base-dev libcurl4-openssl-dev libssl-dev libxml2-dev")
    print("[run ] R export (first run installs R packages; 10-30 min)")
    if subprocess.run([rscript, str(R_SCRIPT), str(DATA_DIR)], cwd=ROOT).returncode != 0:
        sys.exit("ERROR: R export failed; see the R output above")


def download(url, dest, force):
    """Download via a .part file so an interrupted download leaves nothing behind."""
    if dest.exists() and not force:
        print(f"[skip] {dest.name}")
        return
    print(f"[get ] {url}")
    tmp = dest.with_name(dest.name + ".part")
    try:
        request = urllib.request.Request(url, headers={"User-Agent": "pdl1-data-downloader"})
        with urllib.request.urlopen(request, timeout=120) as response, open(tmp, "wb") as fh:
            shutil.copyfileobj(response, fh)
    except OSError as err:
        tmp.unlink(missing_ok=True)
        sys.exit(f"ERROR: {err}\nDownload manually from {url}\nand save it as {dest}")
    tmp.replace(dest)


def validate_hallmark():
    """The GMT must be the Entrez ID version, not gene symbols."""
    fields = HALLMARK_FILE.read_text().split("\n", 1)[0].split("\t")
    if not (fields[0].startswith("HALLMARK_") and all(g.isdigit() for g in fields[2:] if g)):
        sys.exit(f"ERROR: {HALLMARK_FILE.name} is not the Hallmark Entrez ID GMT file")


def validate_gene_info():
    with gzip.open(GENE_INFO_FILE, "rt") as fh:
        if not {"GeneID", "Symbol"} <= set(fh.readline().split("\t")):
            sys.exit(f"ERROR: {GENE_INFO_FILE.name} is not an NCBI gene_info file")


def report():
    """List required files; exit non-zero if any are missing."""
    missing = [p for p in REQUIRED_FILES if not p.exists()]
    for p in REQUIRED_FILES:
        print(f"  {p.relative_to(ROOT)}  " + ("MISSING" if p in missing else f"{p.stat().st_size / 1e6:.1f} MB"))
    if missing:
        sys.exit("Some files are missing.")
    print("All data files present.")


def main():
    args = parse_args()
    DATA_DIR.mkdir(exist_ok=True)
    export_imvigor210(args.force, args.skip_r)
    download(HALLMARK_URL, HALLMARK_FILE, args.force)
    validate_hallmark()
    download(GENE_INFO_URL, GENE_INFO_FILE, args.force)
    validate_gene_info()
    report()


if __name__ == "__main__":
    main()
