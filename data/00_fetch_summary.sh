#!/usr/bin/env bash
# 00_fetch_summary.sh
# Fetch RefSeq assembly_summary.txt for each group and write a CSV with the
# download links of EVERY RefSeq reference genome (refseq_category ==
# "reference genome", version_status == "latest", ftp_path present).
#
# Usage: bash 00_fetch_summary.sh [GROUP ...]     (default: archaea bacteria)
# Outputs (in this script's directory):
#   assembly_summary_<GROUP>.txt    raw NCBI summary (snapshot, kept for provenance)
#   reference_genomes_<GROUP>.csv   one row per reference genome
#   summary_provenance.tsv          group, fetch time, Last-Modified, row counts
# CSV columns:
#   accession,taxid,species_taxid,assembly_level,ftp_dir,rna_url,fna_url,
#   gff_url,md5_url,organism_name   (organism_name quoted, always last)
# fna/gff links are kept so they can be fetched later (e.g. to check 16S
# genes that span the origin of a circular replicon); 01 fetches rna only by default.
# Runs on the login node (network + light text processing only).

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GROUPS_TO_FETCH=("$@")
(( ${#GROUPS_TO_FETCH[@]} )) || GROUPS_TO_FETCH=(archaea bacteria)
PROV="${HERE}/summary_provenance.tsv"
[[ -f "${PROV}" ]] || printf "group\tfetched_at\tlast_modified\tsummary_rows\treference_genomes\n" > "${PROV}"

for GROUP in "${GROUPS_TO_FETCH[@]}"; do
  case "${GROUP}" in archaea|bacteria) ;; *) echo "unknown group: ${GROUP}" >&2; exit 1;; esac
  URL="https://ftp.ncbi.nlm.nih.gov/genomes/refseq/${GROUP}/assembly_summary.txt"
  SUMMARY="${HERE}/assembly_summary_${GROUP}.txt"
  OUT_CSV="${HERE}/reference_genomes_${GROUP}.csv"

  echo "[$(date '+%F %T')] fetching ${URL}"
  last_mod="$(curl -fsSI "${URL}" | awk -F': ' 'tolower($1)=="last-modified"{sub(/\r$/,"",$2); print $2}')"
  curl -fsS --retry 3 --retry-delay 5 -o "${SUMMARY}" "${URL}"
  n_rows="$(grep -vc '^#' "${SUMMARY}")"

  echo "accession,taxid,species_taxid,assembly_level,ftp_dir,rna_url,fna_url,gff_url,md5_url,organism_name" > "${OUT_CSV}"
  # Columns: 1 accession, 5 refseq_category, 6 taxid, 7 species_taxid,
  # 8 organism_name, 11 version_status, 12 assembly_level, 20 ftp_path.
  # File prefix inside each directory = basename(ftp_path).
  awk -F'\t' '$0 !~ /^#/ && $5 == "reference genome" && $11 == "latest" && $20 != "na" {
      ftp = $20; sub(/^ftp:\/\//, "https://", ftp); sub(/\/$/, "", ftp)
      n = split(ftp, parts, "/"); base = parts[n]
      org = $8; gsub(/"/, "\"\"", org)
      printf "%s,%s,%s,%s,%s,%s,%s,%s,%s,\"%s\"\n", $1, $6, $7, $12, ftp,
        ftp "/" base "_rna_from_genomic.fna.gz",
        ftp "/" base "_genomic.fna.gz",
        ftp "/" base "_genomic.gff.gz",
        ftp "/md5checksums.txt", org
    }' "${SUMMARY}" >> "${OUT_CSV}"

  n_ref=$(( $(wc -l < "${OUT_CSV}") - 1 ))
  n_dup=$(tail -n +2 "${OUT_CSV}" | cut -d, -f1 | sort | uniq -d | wc -l)
  printf "%s\t%s\t%s\t%s\t%s\n" "${GROUP}" "$(date '+%F %T %Z')" "${last_mod}" "${n_rows}" "${n_ref}" >> "${PROV}"
  echo "${GROUP}: ${n_rows} assemblies, ${n_ref} reference genomes (${n_dup} duplicate accessions) -> ${OUT_CSV}"
  tail -n +2 "${OUT_CSV}" | cut -d, -f4 | sort | uniq -c
done
