#!/usr/bin/env bash
# 04_resubmit_missing_vr.sh -- redo ONLY the unfinished RADlibVR records
# (login node: a file listing + sbatch, nothing heavier).
#
# 1. Finds every RADlib16S locus tag whose V-region output is unfinished. A locus tag
#    is FINISHED when both hold:
#      - OUTROOT/vr/<group>/<locus_tag>.fa exists and is non-empty
#      - it has a row in a QC table OUTROOT/qc/<group>/*chunk_NNNNN.tsv
#        (04 writes that row only after the per-locus file is written and closed)
#    Anything else (cmalign failure, task killed, node failure, ...) is UNFINISHED.
# 2. Writes the unfinished pool:  OUTROOT/pool/unfinished_<YYYYmmdd_HHMMSS>.tsv
#      locus_tag <TAB> group <TAB> reason   (no_vr_file | no_qc_row | cmalign_failed)
# 3. Submits, per group with unfinished records, 04_cmalign_vr.sbatch with POOL=<that file>:
#    array task i takes the i-th CHUNK-sized slice of the pool's records of that group.
#    Its outputs are tagged <poolname>_chunk_<i>, so earlier QC files stay untouched.
# 4. Submits 05_finalize_vr.sbatch after those arrays (afterany), unless -F.
# Every submission is appended to OUTROOT/pool/resubmissions.tsv.
# The full header-by-header check of every file is done by 05_finalize_vr.sbatch.
#
# Usage: bash 04_resubmit_missing_vr.sh [options]
#   -o OUTROOT        output root                                   (default RADlibVR)
#   -c CHUNK          records per array task                        (default 50)
#   -t MAX_CONCURRENT array throttle                                (default 50)
#   -m MXSIZE         cmalign --mxsize, Mb, slice alignment         (default 512)
#   -r RETRY_MXSIZE   cmalign --mxsize, Mb, single-record retries   (default 768)
#   -M MEM            sbatch --mem  (default: 2 x max(MXSIZE,RETRY_MXSIZE) + 1024 Mb, in whole G;
#                     cmalign keeps several banded DP matrices, so its peak RSS can reach ~2x --mxsize)
#   -T TIME           sbatch --time                                 (default 01:00:00)
#   -x NODES          sbatch --exclude, e.g. halk0107
#   -F                do not submit 05_finalize_vr.sbatch
#   -n                dry run: write the pool, print the sbatch commands, submit nothing
#   -f                run even if radlib_vr* jobs are still queued/running
# Example (records that ran out of DP matrix memory, "... need X>512.0 Mb limit"): set -m/-r just above X,
#   e.g. bash 04_resubmit_missing_vr.sh -m 1024 -r 1024     (-> --mem=3G)

set -euo pipefail
export LC_ALL=C
cd /projects/f_wj183_1/data/2026_RADlib/data
RECORDS=RADlib16S/RADlib16S_records.tsv
OUTROOT=RADlibVR; CHUNK=50; THROTTLE=50; MXSIZE=512; RETRY_MXSIZE=768; MEM=""; TIME=01:00:00
EXCLUDE=""; FINALIZE=1; DRY=0; FORCE=0
while getopts "o:c:t:m:r:M:T:x:Fnfh" opt; do
  case "${opt}" in
    o) OUTROOT="${OPTARG%/}" ;; c) CHUNK="${OPTARG}" ;; t) THROTTLE="${OPTARG}" ;;
    m) MXSIZE="${OPTARG}" ;; r) RETRY_MXSIZE="${OPTARG}" ;; M) MEM="${OPTARG}" ;; T) TIME="${OPTARG}" ;;
    x) EXCLUDE="${OPTARG}" ;; F) FINALIZE=0 ;; n) DRY=1 ;; f) FORCE=1 ;;
    *) sed -n '2,/^$/p' "$0" | sed 's/^# \{0,1\}//'; exit 1 ;;
  esac
done
[[ -d "${OUTROOT}/vr" ]] || { echo "no ${OUTROOT}/vr; run 04_submit_vr.sh first" >&2; exit 1; }
if [[ -z "${MEM}" ]]; then
  big=$(( MXSIZE > RETRY_MXSIZE ? MXSIZE : RETRY_MXSIZE ))
  MEM="$(( (2 * big + 1024 + 1023) / 1024 ))G"
fi

# records still in flight would be counted as unfinished and done twice
active=$(squeue -u "${USER}" -h -o '%j %T' | awk '$1 ~ /^radlib_vr/ && $1 != "radlib_vr_final"' | wc -l)
if (( active > 0 && FORCE == 0 )); then
  echo "${active} radlib_vr array task(s) still queued/running; wait for them (or use -f)." >&2
  exit 1
fi

# ---- 1-2. unfinished pool
mkdir -p "${OUTROOT}/pool" logs/vr
POOL="${OUTROOT}/pool/unfinished_$(date '+%Y%m%d_%H%M%S').tsv"
{
  printf "locus_tag\tgroup\treason\n"
  awk -F'\t' -v o="${OUTROOT}" '
    /^#STREAM/ { f++; ln = 0; next }
    { ln++ }
    f == 1 { has[$0] = 1; next }                         # non-empty per-locus files
    f == 2 { if (NF >= 16) qc[$2 "/" $1] = 1; next }     # QC rows (written after the file)
    f == 3 { if (NF) failed[$1] = $2; next }             # ids listed in any *.failed.tsv
    f == 4 && ln > 1 {                                   # RADlib16S records (after its header)
      k = $2 "/" $4
      if ((o "/vr/" k ".fa") in has && k in qc) next
      why = ((o "/vr/" k ".fa") in has) ? "no_qc_row" : "no_vr_file"
      if ($4 in failed) why = failed[$4]
      print $4 "\t" $2 "\t" why
    }' \
    <(echo "#STREAM"; find "${OUTROOT}/vr" -name '*.fa' -size +0 -printf '%p\n') \
    <(echo "#STREAM"; find "${OUTROOT}/qc" -name '*chunk_[0-9][0-9][0-9][0-9][0-9].tsv' -exec cat {} +) \
    <(echo "#STREAM"; find "${OUTROOT}/qc" -name '*.failed.tsv' -exec cat {} +) \
    <(echo "#STREAM"; cat "${RECORDS}")
} > "${POOL}"

declare -A N
total=0
for g in bacteria archaea; do
  N[$g]=$(awk -F'\t' -v g="${g}" 'NR > 1 && $2 == g' "${POOL}" | wc -l)
  total=$(( total + N[$g] ))
done
echo "unfinished: bacteria ${N[bacteria]}, archaea ${N[archaea]}"
if (( total == 0 )); then
  rm -f "${POOL}"
  echo "nothing to resubmit. (05_finalize_vr.sbatch can be run directly: sbatch --export=ALL,OUTROOT=${OUTROOT} 05_finalize_vr.sbatch)"
  exit 0
fi
echo "pool: ${POOL}"
awk -F'\t' 'NR > 1 { n[$3]++ } END { for (r in n) printf "  %-14s %d\n", r, n[r] }' "${POOL}"
awk -F'\t' 'NR > 1 && NR <= 11 { printf "  %s\t%s\t%s\n", $1, $2, $3 } END { if (NR > 11) print "  ..." }' "${POOL}"

# ---- 3-4. submit
LOGTSV="${OUTROOT}/pool/resubmissions.tsv"
(( DRY )) || [[ -s "${LOGTSV}" ]] || printf "submitted_at\tpool\tgroup\tjob_id\trecords\ttasks\tchunk\tmax_concurrent\tmxsize\tretry_mxsize\tmem\ttime\texclude\n" > "${LOGTSV}"
run() { if (( DRY )); then echo "DRY: $*" >&2; echo "DRYRUN"; else "$@"; fi; }
JOBS=()
for g in bacteria archaea; do
  (( N[$g] > 0 )) || continue
  nt=$(( (N[$g] + CHUNK - 1) / CHUNK ))
  jid=$(run sbatch --parsable --job-name=radlib_vr_pool --array=0-$(( nt - 1 ))%${THROTTLE} \
            --mem="${MEM}" --time="${TIME}" ${EXCLUDE:+--exclude="${EXCLUDE}"} \
            --export=ALL,GROUP="${g}",CHUNK="${CHUNK}",POOL="${POOL}",OUTROOT="${OUTROOT}",MXSIZE="${MXSIZE}",RETRY_MXSIZE="${RETRY_MXSIZE}" \
            04_cmalign_vr.sbatch)
  echo "${g}: ${N[$g]} records -> ${nt} task(s) of <=${CHUNK}; mem ${MEM}, mxsize ${MXSIZE}/${RETRY_MXSIZE}; array job ${jid}"
  JOBS+=("${jid}")
  (( DRY )) || printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$(date '+%F %T')" "${POOL}" "${g}" "${jid}" \
                 "${N[$g]}" "${nt}" "${CHUNK}" "${THROTTLE}" "${MXSIZE}" "${RETRY_MXSIZE}" "${MEM}" "${TIME}" "${EXCLUDE:--}" >> "${LOGTSV}"
done
if (( FINALIZE )); then
  dep="$(IFS=:; echo "${JOBS[*]}")"
  fin=$(run sbatch --parsable --dependency=afterany:${dep} ${EXCLUDE:+--exclude="${EXCLUDE}"} \
            --export=ALL,OUTROOT="${OUTROOT}" 05_finalize_vr.sbatch)
  echo "finalize: job ${fin} (after ${dep})"
  (( DRY )) || printf "%s\t%s\tfinalize\t%s\t-\t1\t-\t-\t-\t-\t-\t-\t%s\n" "$(date '+%F %T')" "${POOL}" "${fin}" "${EXCLUDE:--}" >> "${LOGTSV}"
fi
(( DRY )) && echo "dry run: pool written, nothing submitted"
exit 0
