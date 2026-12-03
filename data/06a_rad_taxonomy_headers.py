#!/usr/bin/env python3
"""
rad_taxonomy_headers.py

Write the headers of RADlib16S.fa with a fourth field:
    taxonomy="d__...;k__...;p__...;c__...;o__...;f__...;g__...;s__..."

Lineages come from the NCBI taxdump via `taxonkit reformat`, using the same
format and prefixes as quickscope_dbsetup.py. The taxdump is downloaded into
--taxdump-dir if it is not already there.

Requires: taxonkit >= 0.20.0 on PATH. Python stdlib only.

Usage:
    python3 rad_taxonomy_headers.py RADlib16S.fa RADlib16S_headers.txt
"""

import argparse
import re
import shutil
import subprocess
import sys
import tarfile
import urllib.request
from pathlib import Path

TAXDUMP_URL = "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"
TAXDUMP_MEMBERS = ("nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp")
REFORMAT_FORMAT = "{d};{K};{p};{c};{o};{f};{g};{s}"
PREFIXES = ("d__", "k__", "p__", "c__", "o__", "f__", "g__", "s__")
TAXID_RE = re.compile(r"\btaxid=(\d+)")


def get_taxdump(data_dir):
    """Download and extract the taxdump files taxonkit needs, if missing."""
    if all((data_dir / m).exists() for m in TAXDUMP_MEMBERS):
        return
    data_dir.mkdir(parents=True, exist_ok=True)
    archive = data_dir / "taxdump.tar.gz"
    print(f"downloading {TAXDUMP_URL}", file=sys.stderr)
    urllib.request.urlretrieve(TAXDUMP_URL, archive)
    with tarfile.open(archive, "r:gz") as tar:
        for member in TAXDUMP_MEMBERS:
            with tar.extractfile(member) as src, open(data_dir / member, "wb") as dst:
                shutil.copyfileobj(src, dst)
    archive.unlink()
    (data_dir / "ranks.txt").unlink(missing_ok=True)  # invalidate taxonkit rank cache


def read_headers(fasta):
    """Return header lines (without '>') from a multi-FASTA."""
    with open(fasta) as fh:
        return [line[1:].rstrip("\r\n") for line in fh if line.startswith(">")]


def reformat(taxids, data_dir, threads):
    """Return {taxid: 8-rank lineage} from taxonkit reformat."""
    cmd = [
        "taxonkit", "reformat",
        "--data-dir", str(data_dir),
        "-I", "1",
        "-f", REFORMAT_FORMAT,
        "-P",
        "--prefix-K", "k__",
        "-j", str(threads),
    ]
    proc = subprocess.run(
        cmd, input="\n".join(taxids) + "\n", capture_output=True, text=True
    )
    if proc.returncode != 0:
        sys.exit(f"ERROR: taxonkit failed ({proc.returncode}):\n{proc.stderr}")
    if proc.stderr.strip():
        sys.stderr.write(proc.stderr)

    lineages = {}
    for row in proc.stdout.splitlines():
        fields = row.split("\t")
        if len(fields) >= 2:
            lineages[fields[0]] = fields[1]
    return lineages


def main():
    p = argparse.ArgumentParser(
        description="Add taxonomy=\"<8-rank lineage>\" to RADlib16S.fa headers."
    )
    p.add_argument("fasta", type=Path, help="Input FASTA (RADlib16S.fa)")
    p.add_argument("out", type=Path, help="Output header mapping file")
    p.add_argument("--taxdump-dir", type=Path, default=Path("taxdump"),
                   help="TaxonKit taxdump location (default: ./taxdump)")
    p.add_argument("--threads", type=int, default=4, help="TaxonKit threads")
    args = p.parse_args()

    if shutil.which("taxonkit") is None:
        sys.exit("ERROR: taxonkit not found on PATH (need taxonkit >= 0.20.0)")

    headers = read_headers(args.fasta)
    if not headers:
        sys.exit(f"ERROR: no FASTA headers found in {args.fasta}")

    taxids = []
    for h in headers:
        m = TAXID_RE.search(h)
        if m is None:
            sys.exit(f"ERROR: no taxid= field in header: {h}")
        taxids.append(m.group(1))

    get_taxdump(args.taxdump_dir)
    lineages = reformat(sorted(set(taxids)), args.taxdump_dir, args.threads)

    all_missing = ";".join(PREFIXES)  # what an all-empty lineage looks like
    bad = set()
    with open(args.out, "w") as fo:
        for h, t in zip(headers, taxids):
            lin = lineages.get(t, "")
            if lin in ("", all_missing):
                bad.add(t)
                lin = ""
            fo.write(f'>{h} taxonomy="{lin}"\n')

    print(f"wrote {len(headers)} headers to {args.out}", file=sys.stderr)
    if bad:
        print(
            f"WARNING: {len(bad)} taxids had no lineage (deleted from taxdump?) "
            f"and got taxonomy=\"\". First few: {sorted(bad)[:10]}",
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()

