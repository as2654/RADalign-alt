#!/bin/bash
#SBATCH --job-name=radlib_smoke16S
#SBATCH --partition=main
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --chdir=/projects/f_wj183_1/data/2026_RADlib/smoke-test
#SBATCH --output=/projects/f_wj183_1/data/2026_RADlib/smoke-test/logs/%x_%j.out
#SBATCH --error=/projects/f_wj183_1/data/2026_RADlib/smoke-test/logs/%x_%j.err

# Run with: sbatch 02_compare_16s.sbatch [GROUP]   (archaea | bacteria; default archaea)
#   from smoke-test/; logs/ must exist.
# Uses system python3 in isolated mode (-I: no user site-packages, no CWD on
# sys.path); the script imports only the standard library.

set -euo pipefail
GROUP="${1:-archaea}"
echo "group: ${GROUP}  host: $(hostname)  start: $(date '+%F %T')  python: $(/usr/bin/python3 --version 2>&1)"
/usr/bin/python3 -I 02_compare_16s.py \
  --csv "smoke_test_genomes_${GROUP}.csv" \
  --outdir "results/${GROUP}" \
  || rc=$?
echo "end: $(date '+%F %T')  exit: ${rc:-0}"
exit "${rc:-0}"
