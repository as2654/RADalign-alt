#!/usr/bin/env bash
# 04_submit_vr.sh -- submit the RADlibVR workflow (login node; only calls sbatch).
#   bacteria array  -> 04_cmalign_vr.sbatch  (GROUP=bacteria)
#   archaea  array  -> 04_cmalign_vr.sbatch  (GROUP=archaea)
#   finalize        -> 05_finalize_vr.sbatch (--dependency=afterany on both arrays)
# Everything runs under SLURM, so it continues if the submitting session ends.
#
# Usage: bash 04_submit_vr.sh [CHUNK] [MAX_CONCURRENT]     (defaults 500, 50)
# Writes RADlibVR/submission.tsv (job ids, array sizes, settings).

set -euo pipefail
cd /projects/f_wj183_1/data/2026_RADlib/data
CHUNK="${1:-500}"
THROTTLE="${2:-50}"
RECORDS=RADlib16S/RADlib16S_records.tsv
mkdir -p RADlibVR logs/vr

if compgen -G "RADlibVR/qc/*/chunk_*.done" > /dev/null; then
  echo "RADlibVR/qc already has .done markers from an earlier run; move RADlibVR aside first." >&2
  exit 1
fi

declare -A JOB NT
for g in bacteria archaea; do
  n=$(awk -F'\t' -v g="${g}" 'NR > 1 && $2 == g' "${RECORDS}" | wc -l)
  NT[$g]=$(( (n + CHUNK - 1) / CHUNK ))
  JOB[$g]=$(sbatch --parsable --array=0-$(( NT[$g] - 1 ))%${THROTTLE} \
                   --export=ALL,GROUP=${g},CHUNK=${CHUNK} 04_cmalign_vr.sbatch)
  echo "${g}: ${n} records -> ${NT[$g]} tasks of ${CHUNK}; array job ${JOB[$g]}"
done
FIN=$(sbatch --parsable --dependency=afterany:${JOB[bacteria]}:${JOB[archaea]} \
             --export=ALL,N_TASKS_bacteria=${NT[bacteria]},N_TASKS_archaea=${NT[archaea]} 05_finalize_vr.sbatch)
echo "finalize: job ${FIN} (runs after both arrays)"

{
  printf "submitted_at\tgroup\tjob_id\ttasks\tchunk\tmax_concurrent\n"
  for g in bacteria archaea; do printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$(date '+%F %T')" "${g}" "${JOB[$g]}" "${NT[$g]}" "${CHUNK}" "${THROTTLE}"; done
  printf "%s\tfinalize\t%s\t1\t-\t-\n" "$(date '+%F %T')" "${FIN}"
} > RADlibVR/submission.tsv
