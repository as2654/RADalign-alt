#!/bin/bash
#SBATCH --job-name=radlib_validation
#SBATCH --partition=main
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:45:00
#SBATCH --chdir=/projects/f_wj183_1/data/2026_RADlib/data
#SBATCH --output=/projects/f_wj183_1/data/2026_RADlib/data/logs/%x_%j.out
#SBATCH --error=/projects/f_wj183_1/data/2026_RADlib/data/logs/%x_%j.err
#
# run_validation.sbatch -- runs the post-build comparisons against the original RADlib
# and saves each report to validation/results/<script>.txt.
# Usage (from data/): sbatch validation/run_validation.sbatch
set -uo pipefail
cd /projects/f_wj183_1/data/2026_RADlib/data
mkdir -p validation/results
for s in compare_headers compare_taxids lost_species scan_n_runs; do
  echo "[$(date '+%F %T')] $s"
  { echo "# validation/$s.sh  $(date '+%F %T')  job ${SLURM_JOB_ID:-interactive}"; bash validation/$s.sh; } > validation/results/$s.txt 2>&1
  echo "  exit $?  -> validation/results/$s.txt"
done
