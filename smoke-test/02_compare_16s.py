#!/usr/bin/env python3
"""02_compare_16s.py -- smoke test: does NCBI's *_rna_from_genomic.fna.gz
reproduce the 16S rRNA copies we would get from genomic.fna + genomic.gff?

Standard library only.

Two ways of getting 16S from the fna + gff:
  * "line" method  = what RADLibCreator did: every GFF line with
                     type == rRNA and "16S" in column 9, cut out like
                     `bedtools getfasta -s` (seq[start-1:end], reverse
                     complement on the - strand). One sequence per GFF line.
  * "feature" method = GFF lines grouped by ID, so a multi-part feature
                     (e.g. one spanning the origin of a circular replicon)
                     becomes one joined sequence.
These are compared with the 16S rRNA records in rna_from_genomic
(product contains "16S", gbkey=rRNA).

Checks for each genome:
  1. copy number: n(rna_from_genomic) vs n(GFF lines) vs n(GFF features)
  2. sequence identity, matched by locus_tag (and checked again by
     seqid/strand/coordinates)
  3. the same multiset of sequences, ignoring order and labels

Usage:
  python3 02_compare_16s.py --csv smoke_test_genomes_<group>.csv --outdir results/<group>
Outputs: <outdir>/per_genome.tsv, <outdir>/per_copy.tsv, and a summary on stdout.
"""

import argparse
import csv
import gzip
import os
import re
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = str.maketrans("ACGTRYMKBDHVNacgtrymkbdhvn", "TGCAYRKMVHDBNtgcayrkmvhdbn")


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta_gz(path, keep=None):
    """Return {first_header_token: (full_header, seq)}. If keep is given,
    only sequences whose id is in keep are stored."""
    out = {}
    hdr, sid, chunks = None, None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if hdr is not None and (keep is None or sid in keep):
                    out[sid] = (hdr, "".join(chunks))
                hdr = line[1:]
                sid = hdr.split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if hdr is not None and (keep is None or sid in keep):
            out[sid] = (hdr, "".join(chunks))
    return out


# ---------------------------------------------------------------- rna file
ATTR_RE = re.compile(r"\[([^=\]]+)=([^\]]*)\]")
SEQID_RE = re.compile(r"^lcl\|(.+?)_(?:rrna|rna|trna|ncrna|tmrna|misc_rna)_")
INTERVAL_RE = re.compile(r"<?(\d+)\.\.>?(\d+)")


def parse_location(loc):
    strand = "-" if "complement(" in loc else "+"
    ivs = [(int(a), int(b)) for a, b in INTERVAL_RE.findall(loc)]
    partial = ("<" in loc) or (">" in loc)
    return strand, sorted(ivs), partial


def load_rna_16s(path):
    recs, other_16s = [], []
    for sid, (hdr, seq) in read_fasta_gz(path).items():
        attrs = dict(ATTR_RE.findall(hdr))
        if "16S" not in attrs.get("product", ""):
            continue
        m = SEQID_RE.match(sid)
        strand, ivs, loc_partial = parse_location(attrs.get("location", ""))
        rec = {
            "id": sid,
            "seqid": m.group(1) if m else "",
            "locus_tag": attrs.get("locus_tag", ""),
            "product": attrs.get("product", ""),
            "gbkey": attrs.get("gbkey", ""),
            "strand": strand,
            "intervals": ivs,
            "partial": loc_partial or "partial" in attrs,
            "pseudo": attrs.get("pseudo", "") == "true",
            "seq": seq,
        }
        (recs if rec["gbkey"] == "rRNA" else other_16s).append(rec)
    return recs, other_16s


# ---------------------------------------------------------------- gff + fna
def parse_gff_attrs(col9):
    d = {}
    for kv in col9.strip().strip(";").split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = v
    return d


def load_gff_16s(path):
    """Return (lines, circular_seqids). lines = GFF 16S rRNA lines in file
    order, filtered exactly like RADLibCreator: type == rRNA and '16S' in col 9."""
    lines, circular = [], set()
    with gzip.open(path, "rt") as fh:
        for raw in fh:
            if raw.startswith("#") or not raw.strip():
                continue
            f = raw.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            if f[2] == "region" and "Is_circular=true" in f[8]:
                circular.add(f[0])
            if f[2] == "rRNA" and "16S" in f[8]:
                a = parse_gff_attrs(f[8])
                lines.append({
                    "seqid": f[0], "start": int(f[3]), "end": int(f[4]),
                    "strand": f[6], "ID": a.get("ID", ""),
                    "locus_tag": a.get("locus_tag", ""),
                    "product": a.get("product", ""),
                    "partial": a.get("partial", "") == "true",
                    "pseudo": a.get("pseudo", "") == "true",
                })
    return lines, circular


def cut(genome, seqid, start, end, strand, circular):
    """Like bedtools getfasta -s. Wraps past the end only for circular
    replicons (bedtools itself would not)."""
    s = genome[seqid][1]
    if end > len(s) and seqid in circular:
        sub = s[start - 1:] + s[:end - len(s)]
    else:
        sub = s[start - 1:end]
    return revcomp(sub) if strand == "-" else sub


def gff_line_seqs(lines, genome, circular):
    out = []
    for ln in lines:
        out.append(dict(ln, seq=cut(genome, ln["seqid"], ln["start"], ln["end"],
                                    ln["strand"], set())))   # pure bedtools
    return out


def gff_feature_seqs(lines, genome, circular):
    groups = defaultdict(list)
    order = []
    for ln in lines:
        key = ln["ID"] or f'{ln["seqid"]}:{ln["start"]}-{ln["end"]}'
        if key not in groups:
            order.append(key)
        groups[key].append(ln)
    feats = []
    for key in order:
        parts = sorted(groups[key], key=lambda x: x["start"])
        strand = parts[0]["strand"]
        plus = "".join(cut(genome, p["seqid"], p["start"], p["end"], "+", circular)
                       for p in parts)
        seq = revcomp(plus) if strand == "-" else plus
        feats.append({
            "ID": key, "seqid": parts[0]["seqid"], "strand": strand,
            "locus_tag": parts[0]["locus_tag"], "n_parts": len(parts),
            "intervals": sorted((p["start"], p["end"]) for p in parts),
            "partial": any(p["partial"] for p in parts), "seq": seq,
        })
    return feats


# ---------------------------------------------------------------- compare
def compare_genome(row, outdir_rows):
    acc = row["accession"]
    rna_path = os.path.join(HERE, "anno-rna", os.path.basename(row["rna_url"]))
    fna_path = os.path.join(HERE, "anno-fna", os.path.basename(row["fna_url"]))
    gff_path = os.path.join(HERE, "anno-fna", os.path.basename(row["gff_url"]))

    rna, rna_other = load_rna_16s(rna_path)
    gff_lines, circular = load_gff_16s(gff_path)
    genome = read_fasta_gz(fna_path, keep={l["seqid"] for l in gff_lines})
    line_recs = gff_line_seqs(gff_lines, genome, circular)
    feat_recs = gff_feature_seqs(gff_lines, genome, circular)

    # match feature-level GFF records to rna records by locus_tag
    rna_by_lt = defaultdict(list)
    for r in rna:
        rna_by_lt[r["locus_tag"]].append(r)
    n_seq_match = n_coord_match = n_case_only = n_unmatched = 0
    for f in feat_recs:
        cands = rna_by_lt.get(f["locus_tag"], [])
        r = cands.pop(0) if cands else None
        if r is None:
            n_unmatched += 1
            status = "NO_RNA_RECORD"
            coord_ok = False
        else:
            coord_ok = (r["seqid"] == f["seqid"] and r["strand"] == f["strand"]
                        and r["intervals"] == f["intervals"])
            n_coord_match += coord_ok
            if r["seq"] == f["seq"]:
                n_seq_match += 1
                status = "IDENTICAL"
            elif r["seq"].upper() == f["seq"].upper():
                n_case_only += 1
                status = "CASE_ONLY_DIFF"
            else:
                status = "SEQ_DIFF"
        outdir_rows.append([
            acc, f["locus_tag"], f["seqid"], f["strand"],
            ";".join(f"{a}-{b}" for a, b in f["intervals"]), f["n_parts"],
            int(f["partial"]), len(f["seq"]),
            len(r["seq"]) if r else "", int(coord_ok), status,
        ])
    leftover_rna = sum(len(v) for v in rna_by_lt.values())

    def multiset(recs):
        return Counter(x["seq"].upper() for x in recs)

    ms_rna = multiset(rna)
    res = {
        "accession": acc,
        "organism": row["organism_name"],
        "assembly_level": row["assembly_level"],
        "pick": row.get("pick", ""),
        "n_rna_16S": len(rna),
        "n_gff_16S_lines": len(gff_lines),
        "n_gff_16S_features": len(feat_recs),
        "n_multipart_features": sum(f["n_parts"] > 1 for f in feat_recs),
        "n_partial_rna": sum(r["partial"] for r in rna),
        "n_rna_16S_non_rRNA": len(rna_other),
        "n_identical": n_seq_match,
        "n_case_only": n_case_only,
        "n_coord_match": n_coord_match,
        "n_gff_without_rna": n_unmatched,
        "n_rna_without_gff": leftover_rna,
        "multiset_eq_feature": int(ms_rna == multiset(feat_recs)),
        "multiset_eq_line": int(ms_rna == multiset(line_recs)),
        "rna_len_min": min((len(r["seq"]) for r in rna), default=0),
        "rna_len_max": max((len(r["seq"]) for r in rna), default=0),
    }
    res["copy_number_eq_feature"] = int(res["n_rna_16S"] == res["n_gff_16S_features"])
    res["copy_number_eq_line"] = int(res["n_rna_16S"] == res["n_gff_16S_lines"])
    res["EXACT"] = int(
        res["copy_number_eq_feature"] and res["multiset_eq_feature"]
        and n_seq_match == len(feat_recs) == len(rna)
        and n_coord_match == len(feat_recs)
    )
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--csv", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    with open(args.csv, newline="") as fh:
        rows = list(csv.DictReader(fh))

    per_genome, per_copy = [], []
    for row in rows:
        try:
            per_genome.append(compare_genome(row, per_copy))
        except Exception as e:  # report, don't hide
            print(f"ERROR {row['accession']}: {type(e).__name__}: {e}", file=sys.stderr)
            per_genome.append({"accession": row["accession"], "EXACT": 0,
                               "organism": row["organism_name"], "error": str(e)})

    cols = ["accession", "organism", "assembly_level", "pick", "n_rna_16S",
            "n_gff_16S_lines", "n_gff_16S_features", "n_multipart_features",
            "n_partial_rna", "n_rna_16S_non_rRNA", "n_identical", "n_case_only",
            "n_coord_match", "n_gff_without_rna", "n_rna_without_gff",
            "copy_number_eq_line", "copy_number_eq_feature", "multiset_eq_line",
            "multiset_eq_feature", "rna_len_min", "rna_len_max", "EXACT", "error"]
    with open(os.path.join(args.outdir, "per_genome.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in per_genome:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    with open(os.path.join(args.outdir, "per_copy.tsv"), "w") as fh:
        fh.write("\t".join(["accession", "locus_tag", "seqid", "strand", "intervals",
                            "n_parts", "partial", "len_gff", "len_rna",
                            "coords_match", "status"]) + "\n")
        for r in per_copy:
            fh.write("\t".join(map(str, r)) + "\n")

    # ---- summary
    ok = [r for r in per_genome if "error" not in r]
    tot = lambda k: sum(r[k] for r in ok)
    print(f"genomes tested:                {len(per_genome)} ({len(ok)} without errors)")
    print(f"genomes EXACT:                 {sum(r['EXACT'] for r in per_genome)}/{len(per_genome)}")
    print(f"16S copies  rna_from_genomic:  {tot('n_rna_16S')}")
    print(f"16S copies  gff lines:         {tot('n_gff_16S_lines')}  (RADLibCreator unit)")
    print(f"16S copies  gff features:      {tot('n_gff_16S_features')}")
    print(f"multi-part features:           {tot('n_multipart_features')}")
    print(f"identical sequences:           {tot('n_identical')}  (case-only diffs: {tot('n_case_only')})")
    print(f"coordinates match:             {tot('n_coord_match')}")
    print(f"gff copies without rna record: {tot('n_gff_without_rna')}")
    print(f"rna records without gff copy:  {tot('n_rna_without_gff')}")
    print(f"partial 16S (rna headers):     {tot('n_partial_rna')}")
    print(f"16S products with gbkey!=rRNA: {tot('n_rna_16S_non_rRNA')}")
    print(f"genomes with 0 16S copies:     {sum(r['n_rna_16S'] == 0 and r['n_gff_16S_features'] == 0 for r in ok)}")
    bad = [r["accession"] for r in per_genome if not r["EXACT"]]
    print("non-exact genomes:", ", ".join(bad) if bad else "none")
    print(f"tables: {args.outdir}/per_genome.tsv, per_copy.tsv")
    return 0 if not bad else 2


if __name__ == "__main__":
    sys.exit(main())
