#!/bin/bash
#SBATCH --job-name=radlib_vr_final
#SBATCH --partition=main
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=01:00:00
#SBATCH --chdir=/projects/f_wj183_1/data/2026_RADlib/data
#SBATCH --output=/projects/f_wj183_1/data/2026_RADlib/data/logs/vr/%x_%j.out
#SBATCH --error=/projects/f_wj183_1/data/2026_RADlib/data/logs/vr/%x_%j.err
#
# 05_finalize_vr.sbatch -- runs after the 04 arrays (afterany dependency), from
# 04_submit_vr.sh (full run) or 04_resubmit_missing_vr.sh (unfinished pool); can be rerun any time.
#  1. completeness, judged per LOCUS TAG: every RADlib16S locus tag has
#     RADlibVR/vr/<group>/<id>.fa with exactly 9 entries (V1..V9 in order) whose headers
#     equal the RADlib16S header + " variable_region=K", each followed by one sequence line.
#     (.done markers of original chunks and pool slices are counted for information only.)
#  2. assembles RADlibVR/RADlibVR.fa in RADlib16S order (bacteria by name, then
#     archaea by name; V1..V9 within each record)
#  3. report (RADlibVR/vr_report.txt): unresolved failures (listed in a *.failed.tsv and
#     still without output), alignment scores, truncation, empty regions and region-length
#     summaries per group. QC rows are de-duplicated per locus tag; the newest QC file wins
#     (a pool rerun supersedes the original chunk).
# Exit 0 only if every locus tag is complete. Optional env: OUTROOT,
# N_TASKS_bacteria / N_TASKS_archaea (original chunk counts, shown in the report).

set -uo pipefail
export LC_ALL=C
cd /projects/f_wj183_1/data/2026_RADlib/data
OUTROOT="${OUTROOT:-RADlibVR}"
RECORDS=RADlib16S/RADlib16S_records.tsv
FA16S=RADlib16S/RADlib16S.fa
OUT="${OUTROOT}/RADlibVR.fa"
REPORT="${OUTROOT}/vr_report.txt"
status=0
log() { echo "[$(date '+%F %T')] $*"; }
log "finalize on $(hostname), job ${SLURM_JOB_ID:-interactive}"

# ---- chunk / pool-slice markers (informational; completeness is judged per locus tag)
chunk_line=""
for g in bacteria archaea; do
  var="N_TASKS_${g}"; expected="${!var:-?}"
  got=$(find "${OUTROOT}/qc/${g}" -name 'chunk_*.done' 2>/dev/null | wc -l)
  pooled=$(find "${OUTROOT}/qc/${g}" -name '*_chunk_*.done' ! -name 'chunk_*' 2>/dev/null | wc -l)
  chunk_line+="${g}: ${got}/${expected} chunks + ${pooled} pool slices done   "
done
QCFILES=()   # per-slice QC tables, oldest first (newest wins on duplicate locus tags)
while IFS= read -r f; do QCFILES+=("${f}"); done < <(ls -1tr "${OUTROOT}"/qc/*/*chunk_[0-9][0-9][0-9][0-9][0-9].tsv 2>/dev/null)

# ---- missing files
MISSING="${OUTROOT}/missing_vr_files.txt"
awk -F'\t' -v o="${OUTROOT}" 'NR > 1 {print o "/vr/" $2 "/" $4 ".fa"}' "${RECORDS}" > "${OUTROOT}/vr_file_list.txt"
: > "${MISSING}"
while read -r f; do [[ -s "${f}" ]] || echo "${f}" >> "${MISSING}"; done < "${OUTROOT}/vr_file_list.txt"
n_missing=$(wc -l < "${MISSING}")
(( n_missing == 0 )) || status=1
log "missing per-locus files: ${n_missing}"

# ---- assemble in RADlib16S order (existing files only)
grep -vxF -f "${MISSING}" "${OUTROOT}/vr_file_list.txt" | xargs -d '\n' cat > "${OUT}.tmp" && mv -f "${OUT}.tmp" "${OUT}"
log "assembled ${OUT}: $(grep -c '^>' "${OUT}") entries"

# ---- header-by-header check: expected = each RADlib16S header (records with a
#      file) + " variable_region=1..9", in order; compared line by line
n16=$(grep -c '^>' "${FA16S}")
diff_lines=$(diff <(awk 'FILENAME == ARGV[1] { sub(/.*\//, ""); sub(/\.fa$/, ""); miss[$0] = 1; next }
                         /^>/ { h = substr($0, 2); id = h; sub(/ .*/, "", id)
                                if (!(id in miss)) for (k = 1; k <= 9; k++) print h " variable_region=" k }' \
                         "${MISSING}" "${FA16S}") \
                  <(grep '^>' "${OUT}" | cut -c2-) | grep -c '^[<>]' || true)
(( diff_lines == 0 )) || status=1
n_lines=$(wc -l < "${OUT}"); n_hdr=$(grep -c '^>' "${OUT}")
(( n_lines == 2 * n_hdr )) || status=1     # one sequence line (possibly empty) per entry

# ---- failures: ids in any *.failed.tsv; unresolved = still without a per-locus file
FAILED_ALL="$(cat "${OUTROOT}"/qc/*/*.failed.tsv 2>/dev/null)"
n_failed_ever=$(awk -F'\t' 'NF { s[$1] = 1 } END { print length(s) }' <<< "${FAILED_ALL}")
FAILED="$(awk -F'\t' 'FILENAME == ARGV[1] { sub(/.*\//, ""); sub(/\.fa$/, ""); miss[$0] = 1; next }
                      NF && ($1 in miss) { last[$1] = $0 } END { for (i in last) print last[i] }' \
                 "${MISSING}" <(printf '%s\n' "${FAILED_ALL}") | sort)"
n_failed=$(grep -c . <<< "${FAILED}" || true)
(( n_failed == 0 )) || status=1
{
  echo "RADlibVR build report  $(date '+%F %T')  job ${SLURM_JOB_ID:-interactive}"
  echo "models: bacteria -> models/bacteria_model.cm, archaea -> models/archaea_model.cm (RDP Infernal 1.1 training set, June 2013)"
  echo "cmalign: Infernal 1.1.5, -g --dnaout --noprob --outformat Pfam --cpu 0 --mxsize 512 (truncated alignment on); single-record retries and pool reruns may use a larger --mxsize (see pool/resubmissions.tsv)"
  echo "regions: Yarza 2014 E. coli K-12 coordinates (models/variable_regions.tsv)"
  echo
  echo "slices (informational):         ${chunk_line}"
  echo "RADlib16S records:              ${n16}"
  echo "per-locus VR files missing:     ${n_missing}   (${MISSING})"
  echo "records that failed in cmalign: ${n_failed_ever} ever, ${n_failed} still unresolved"
  echo "RADlibVR.fa entries:            ${n_hdr}   (expected $(( n16 * 9 )))   lines ${n_lines} (expected $(( 2 * n_hdr )))"
  echo "header lines differing from RADlib16S + region (diff): ${diff_lines}"
  echo
  echo "Per group (QC rows from qc/<group>/*chunk_NNNNN.tsv, one per locus tag, newest wins):"
  for g in bacteria archaea; do
    (( ${#QCFILES[@]} )) || break
    awk -F'\t' -v g="${g}" '$2 == g && NF >= 16 { if (!($1 in row)) ord[++m] = $1; row[$1] = $0 }
                            END { for (i = 1; i <= m; i++) print row[ord[i]] }' "${QCFILES[@]}" | awk -F'\t' -v g="${g}" '
      { n++; if ($3 + 0 < 0) neg++; if ($4 != "no") tr++; if ($16 > 0) withempty++
        for (r = 1; r <= 9; r++) { L = $(6 + r); if (L == 0) emp[r]++; s[r] += L } }
      END {
        printf "  %s: records %d | negative bit score %d | truncated alignment %d | records with >=1 empty region %d\n", g, n, neg, tr, withempty
        printf "    region  empty   mean_len\n"
        for (r = 1; r <= 9; r++) printf "    V%d     %6d   %8.1f\n", r, emp[r], (n - emp[r]) ? s[r] / (n - emp[r]) : 0
      }'
  done
  echo
  if (( n_failed > 0 )); then echo "UNRESOLVED FAILED RECORDS (redo with 04_resubmit_missing_vr.sh):"; echo "${FAILED}"; fi
  if (( n_missing > n_failed )); then echo "$(( n_missing - n_failed )) missing record(s) have no failure row (task killed?); 04_resubmit_missing_vr.sh picks these up too."; fi
} > "${REPORT}"
cat "${REPORT}"
log "done, exit ${status}"
exit "${status}"
