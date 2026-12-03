#!/usr/bin/env bash
# 01_fetch_sequences.sh
# Download per-assembly files for every row of reference_genomes_<GROUP>.csv
# (made by 00_fetch_summary.sh), verifying each against that assembly's
# md5checksums.txt (held in memory, not saved). Files are stored unmodified.
#
#   anno-rna/<GROUP>/  <prefix>_rna_from_genomic.fna.gz        (default)
#   anno-fna/<GROUP>/  <prefix>_genomic.fna.gz, _genomic.gff.gz (only with WITH_FNA_GFF=1)
#
# Usage: bash 01_fetch_sequences.sh GROUP [JOBS]
#   GROUP  archaea | bacteria
#   JOBS   parallel downloads (default 6; keep modest, NCBI is shared)
#   env WITH_FNA_GFF=1  also fetch genomic.fna + genomic.gff
#   env ONLY_ACCESSIONS=file  restrict to the accessions listed in file (one per line)
#
# Writes logs/fetch_<GROUP>_status.tsv (accession, file, status, detail),
# rewritten on every run. Re-running is safe: files that already pass md5
# are not downloaded again. Exits non-zero unless every accession is complete.
# Runs on the login node (network I/O only).

set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GROUP="${1:?usage: $0 archaea|bacteria [JOBS]}"
JOBS="${2:-6}"
CSV="${HERE}/reference_genomes_${GROUP}.csv"
[[ -f "${CSV}" ]] || { echo "CSV not found: ${CSV} (run 00_fetch_summary.sh)" >&2; exit 1; }

export RNA_DIR="${HERE}/anno-rna/${GROUP}"
export FNA_DIR="${HERE}/anno-fna/${GROUP}"
export WITH_FNA_GFF="${WITH_FNA_GFF:-0}"
export MAX_TRIES=3
mkdir -p "${RNA_DIR}" "${HERE}/logs"
(( WITH_FNA_GFF )) && mkdir -p "${FNA_DIR}"
export STATUS="${HERE}/logs/fetch_${GROUP}_status.tsv"
printf "accession\tfile\tstatus\tdetail\n" > "${STATUS}"

# fetch_verified <acc> <url> <dest_dir> <md5checksums text>
fetch_verified() {
  local acc="$1" url="$2" dest_dir="$3" md5s="$4"
  local fname expected got try
  fname="$(basename "${url}")"
  expected="$(awk -v f="./${fname}" '$2 == f {print $1}' <<< "${md5s}")"
  if [[ -z "${expected}" ]]; then
    printf "%s\t%s\tFAIL\tnot in md5checksums.txt\n" "${acc}" "${fname}" >> "${STATUS}"
    return 1
  fi
  for (( try = 0; try <= MAX_TRIES; try++ )); do
    if [[ -f "${dest_dir}/${fname}" ]]; then
      got="$(md5sum "${dest_dir}/${fname}" | cut -d' ' -f1)"
      if [[ "${got}" == "${expected}" ]]; then
        printf "%s\t%s\tOK\t%s\n" "${acc}" "${fname}" "$([[ ${try} -eq 0 ]] && echo present || echo downloaded)" >> "${STATUS}"
        return 0
      fi
    fi
    (( try == MAX_TRIES )) && break
    curl -fsS --retry 3 --retry-delay 5 --max-time 600 -o "${dest_dir}/${fname}.part" "${url}" \
      && mv -f "${dest_dir}/${fname}.part" "${dest_dir}/${fname}"
    rm -f "${dest_dir}/${fname}.part"
  done
  rm -f "${dest_dir}/${fname}"
  printf "%s\t%s\tFAIL\tmd5 mismatch or download failed after %d tries\n" "${acc}" "${fname}" "${MAX_TRIES}" >> "${STATUS}"
  return 1
}

# fetch_one <csv line>
fetch_one() {
  local acc taxid sp_taxid level ftp_dir rna_url fna_url gff_url md5_url organism md5s
  IFS=, read -r acc taxid sp_taxid level ftp_dir rna_url fna_url gff_url md5_url organism <<< "$1"
  if ! md5s="$(curl -fsS --retry 3 --retry-delay 5 --max-time 120 "${md5_url}")"; then
    printf "%s\tmd5checksums.txt\tFAIL\tcould not fetch\n" "${acc}" >> "${STATUS}"
    return 0
  fi
  fetch_verified "${acc}" "${rna_url}" "${RNA_DIR}" "${md5s}"
  if (( WITH_FNA_GFF )); then
    fetch_verified "${acc}" "${fna_url}" "${FNA_DIR}" "${md5s}"
    fetch_verified "${acc}" "${gff_url}" "${FNA_DIR}" "${md5s}"
  fi
  return 0
}
export -f fetch_one fetch_verified

if [[ -n "${ONLY_ACCESSIONS:-}" ]]; then
  ROWS="$(tail -n +2 "${CSV}" | awk -F, 'NR==FNR{keep[$1]=1; next} ($1 in keep)' "${ONLY_ACCESSIONS}" -)"
else
  ROWS="$(tail -n +2 "${CSV}")"
fi
expected="$(grep -c . <<< "${ROWS}")"
n_files=$(( WITH_FNA_GFF ? 3 : 1 ))

echo "[$(date '+%F %T')] ${GROUP}: ${expected} accessions, ${n_files} file(s) each, ${JOBS} parallel"
printf '%s\n' "${ROWS}" | xargs -d '\n' -P "${JOBS}" -I{} bash -c 'fetch_one "$1"' _ {}

# ---- completeness report
complete="$(awk -F'\t' -v k="${n_files}" 'NR>1 && $3=="OK"{ok[$1]++} END{n=0; for(a in ok) if(ok[a]==k) n++; print n}' "${STATUS}")"
n_fail="$(awk -F'\t' 'NR>1 && $3=="FAIL"' "${STATUS}" | cut -f1 | sort -u | wc -l)"
echo "==================="
echo "[$(date '+%F %T')] ${GROUP} done"
echo "accessions expected:  ${expected}"
echo "accessions complete:  ${complete}  (${n_files}/${n_files} files, md5 verified)"
echo "accessions failed:    ${n_fail}   (see ${STATUS})"
echo "files in anno-rna/${GROUP}: $(find "${RNA_DIR}" -name '*_rna_from_genomic.fna.gz' | wc -l)"
(( complete == expected ))
