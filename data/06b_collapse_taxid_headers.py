#!/usr/bin/env python3
"""
collapse_taxid_headers.py

Collapse headers that share a taxid into one header, with all their
accessions comma-separated in the first field:

    >acc1 taxid=N organism="..." taxonomy="..."
    >acc2 taxid=N organism="..." taxonomy="..."
  becomes
    >acc1,acc2 taxid=N organism="..." taxonomy="..."

The rest of the header is taken from the first occurrence of each taxid.
Output keeps the order in which taxids first appear.

Usage:
    python3 collapse_taxid_headers.py RADlib16S_headers.txt RADlib16S_headers_collapsed.txt
"""

import argparse
import re
import sys
from pathlib import Path

TAXID_RE = re.compile(r"\btaxid=(\d+)")


def main():
    p = argparse.ArgumentParser(description="Collapse headers with identical taxids.")
    p.add_argument("headers", type=Path, help="Header file from rad_taxonomy_headers.py")
    p.add_argument("out", type=Path, help="Collapsed header output file")
    args = p.parse_args()

    accs = {}   # taxid -> [accessions], insertion-ordered
    rest = {}   # taxid -> everything after the accession (first occurrence)
    n_in = 0

    with open(args.headers) as fh:
        for line in fh:
            line = line.rstrip("\r\n").lstrip(">")
            if not line:
                continue
            n_in += 1
            acc, _, tail = line.partition(" ")
            m = TAXID_RE.search(tail)
            if m is None:
                sys.exit(f"ERROR: no taxid= field in header: {line}")
            taxid = m.group(1)

            if taxid not in accs:
                accs[taxid] = []
                rest[taxid] = tail
            elif tail != rest[taxid]:
                print(
                    f"WARNING: taxid {taxid}: {acc} differs from the first header, "
                    f"keeping the first:\n  first: {rest[taxid]}\n  this:  {tail}",
                    file=sys.stderr,
                )
            if acc not in accs[taxid]:
                accs[taxid].append(acc)

    with open(args.out, "w") as fo:
        for taxid, acc_list in accs.items():
            fo.write(f">{','.join(acc_list)} {rest[taxid]}\n")

    print(f"{n_in} headers -> {len(accs)} unique taxids in {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()

