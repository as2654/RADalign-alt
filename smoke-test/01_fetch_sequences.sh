#!/usr/bin/env bash
# 01_fetch_sequences.sh
# Download per-assembly files listed in the CSV made by 00_fetch_summary.sh:
#   anno-rna/  <prefix>_rna_from_genomic.fna.gz
#   anno-fna/  <prefix>_genomic.fna.gz + <prefix>_genomic.gff.gz
# Every file is checked against the assembly's md5checksums.txt (read into
# memory, not saved) and re-downloaded up to MAX_TRIES times on mismatch.
#
# Usage: bash 01_fetch_sequences.sh [GROUP]      (archaea | bacteria; default archaea)
#   reads smoke_test_genomes_<GROUP>.csv. Files from both groups share
#   anno-rna/ and anno-fna/ (names are unique per assembly).
# Runs on the login node (network I/O only). Safe to re-run: files that
# already exist and pass md5 are skipped.

set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GROUP="${1:-archaea}"
CSV="${HERE}/smoke_test_genomes_${GROUP}.csv"
RNA_DIR="${HERE}/anno-rna"
FNA_DIR="${HERE}/anno-fna"
MAX_TRIES=3

[[ -f "${CSV}" ]] || { echo "CSV not found: ${CSV}" >&2; exit 1; }
mkdir -p "${RNA_DIR}" "${FNA_DIR}"

ok=0; failed=0; failed_list=()

# fetch_verified <url> <dest_dir> <md5checksums text>
fetch_verified() {
  local url="$1" dest_dir="$2" md5s="$3"
  local fname expected got try
  fname="$(basename "${url}")"
  expected="$(awk -v f="./${fname}" '$2 == f {print $1}' <<< "${md5s}")"
  if [[ -z "${expected}" ]]; then
    echo "  MISSING from md5checksums.txt: ${fname}" >&2
    return 1
  fi
  for (( try = 1; try <= MAX_TRIES; try++ )); do
    if [[ -f "${dest_dir}/${fname}" ]]; then
      got="$(md5sum "${dest_dir}/${fname}" | cut -d' ' -f1)"
      if [[ "${got}" == "${expected}" ]]; then
        echo "  ok  ${fname}"
        return 0
      fi
      echo "  md5 mismatch (try ${try}): ${fname}" >&2
    fi
    curl -fsS --retry 3 --retry-delay 5 -o "${dest_dir}/${fname}" "${url}" \
      || echo "  curl failed (try ${try}): ${fname}" >&2
  done
  got="$(md5sum "${dest_dir}/${fname}" 2>/dev/null | cut -d' ' -f1)"
  [[ "${got}" == "${expected}" ]] && { echo "  ok  ${fname}"; return 0; }
  echo "  FAILED: ${fname}" >&2
  rm -f "${dest_dir}/${fname}"
  return 1
}

# CSV columns: accession,taxid,species_taxid,assembly_level,pick,ftp_dir,
#              rna_url,fna_url,gff_url,md5_url,organism_name(quoted, last)
while IFS=, read -r acc taxid sp_taxid level pick ftp_dir rna_url fna_url gff_url md5_url organism; do
  [[ "${acc}" == "accession" || -z "${acc}" ]] && continue
  echo "[$(date '+%T')] ${acc} ${organism} (${level})"
  md5s="$(curl -fsS --retry 3 --retry-delay 5 "${md5_url}")" || {
    echo "  could not fetch md5checksums.txt" >&2
    failed=$((failed + 1)); failed_list+=("${acc}"); continue
  }
  acc_ok=1
  fetch_verified "${rna_url}" "${RNA_DIR}" "${md5s}" || acc_ok=0
  fetch_verified "${fna_url}" "${FNA_DIR}" "${md5s}" || acc_ok=0
  fetch_verified "${gff_url}" "${FNA_DIR}" "${md5s}" || acc_ok=0
  if (( acc_ok )); then ok=$((ok + 1)); else failed=$((failed + 1)); failed_list+=("${acc}"); fi
  sleep 0.5   # be polite to NCBI
done < "${CSV}"

expected=$(( $(wc -l < "${CSV}") - 1 ))
echo "==================="
echo "accessions expected: ${expected}"
echo "accessions complete (3/3 files, md5 verified): ${ok}"
echo "accessions failed: ${failed} ${failed_list[*]:-}"
echo "files: anno-rna=$(ls "${RNA_DIR}" | wc -l)  anno-fna=$(ls "${FNA_DIR}" | wc -l)"
(( ok == expected )) || exit 1
