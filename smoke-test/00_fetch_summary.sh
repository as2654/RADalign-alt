#!/usr/bin/env bash
# 00_fetch_summary.sh
# Fetch a RefSeq assembly_summary.txt (archaea or bacteria) and write a CSV of
# download links (rna_from_genomic, genomic.fna, genomic.gff, md5checksums) for
# a random, reproducible sample of RefSeq *reference genomes*, plus optional
# hand-picked organisms.
#
# Usage: bash 00_fetch_summary.sh [GROUP] [N_SAMPLE] [SEED] ["Organism prefix" ...]
#   GROUP     archaea | bacteria          (default archaea)
#   N_SAMPLE  random reference genomes    (default 25)
#   SEED      awk srand seed              (default 20261202)
#   extra args: organism-name prefixes; for each, the first reference genome
#               whose organism_name starts with it is added (pick=manual).
# Outputs (in this script's directory):
#   assembly_summary_<GROUP>.txt     raw NCBI summary (kept for provenance)
#   smoke_test_genomes_<GROUP>.csv   one row per selected genome
# Runs on the login node (network + light text processing only).

set -euo pipefail

GROUP="${1:-archaea}"
N_SAMPLE="${2:-25}"
SEED="${3:-20261202}"
shift $(( $# < 3 ? $# : 3 ))
EXTRAS=("$@")

case "${GROUP}" in archaea|bacteria) ;; *) echo "GROUP must be archaea or bacteria" >&2; exit 1;; esac

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SUMMARY_URL="https://ftp.ncbi.nlm.nih.gov/genomes/refseq/${GROUP}/assembly_summary.txt"
SUMMARY="${HERE}/assembly_summary_${GROUP}.txt"
OUT_CSV="${HERE}/smoke_test_genomes_${GROUP}.csv"

echo "[$(date '+%F %T')] fetching ${SUMMARY_URL}"
curl -fsS --retry 3 --retry-delay 5 -o "${SUMMARY}" "${SUMMARY_URL}"
echo "summary fetched: $(wc -l < "${SUMMARY}") lines"

# Columns (1-based): 1 accession, 5 refseq_category, 6 taxid, 7 species_taxid,
# 8 organism_name, 11 version_status, 12 assembly_level, 20 ftp_path.
# The file prefix NCBI uses inside each directory is basename(ftp_path).
REFS="$(awk -F'\t' '$0 !~ /^#/ && $5 == "reference genome" && $11 == "latest" && $20 != "na"' "${SUMMARY}")"
echo "reference genomes available: $(wc -l <<< "${REFS}")"

to_csv() {   # stdin: summary rows; $1: pick label
  awk -F'\t' -v pick="$1" '{
    ftp = $20; sub(/^ftp:\/\//, "https://", ftp); sub(/\/$/, "", ftp)
    n = split(ftp, parts, "/"); base = parts[n]
    org = $8; gsub(/"/, "\"\"", org)            # CSV-escape quotes
    printf "%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,\"%s\"\n", $1, $6, $7, $12, pick, ftp,
      ftp "/" base "_rna_from_genomic.fna.gz",
      ftp "/" base "_genomic.fna.gz",
      ftp "/" base "_genomic.gff.gz",
      ftp "/md5checksums.txt", org
  }'
}

echo "accession,taxid,species_taxid,assembly_level,pick,ftp_dir,rna_url,fna_url,gff_url,md5_url,organism_name" > "${OUT_CSV}"

# random sample: seeded rand() key, keep the N lowest
awk -F'\t' -v seed="${SEED}" 'BEGIN{ srand(seed); OFS="\t" } { print rand(), $0 }' <<< "${REFS}" \
  | sort -t$'\t' -k1,1g \
  | awk -v n="${N_SAMPLE}" 'NR <= n' \
  | cut -f2- \
  | to_csv random >> "${OUT_CSV}"

# hand-picked organisms (skipped if already sampled)
for prefix in "${EXTRAS[@]}"; do
  row="$(awk -F'\t' -v p="${prefix}" 'index($8, p) == 1 { print; exit }' <<< "${REFS}")"
  if [[ -z "${row}" ]]; then
    echo "WARNING: no reference genome found for '${prefix}'" >&2; continue
  fi
  acc="$(cut -f1 <<< "${row}")"
  if grep -q "^${acc}," "${OUT_CSV}"; then
    echo "already in sample: ${prefix} (${acc})"; continue
  fi
  to_csv manual <<< "${row}" >> "${OUT_CSV}"
  echo "added: ${acc} $(cut -f8 <<< "${row}")"
done

echo "selected: $(( $(wc -l < "${OUT_CSV}") - 1 )) -> ${OUT_CSV}"
echo "assembly levels:"
tail -n +2 "${OUT_CSV}" | cut -d, -f4 | sort | uniq -c
