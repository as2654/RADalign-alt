#!/usr/bin/env bash
# 03_fetch_cms.sh
# Fetch, once, the covariance models and reference data used to cut V1-V9:
#   RDP Infernal 1.1 training set (Cole et al. 2014, NAR), built by RDP with
#   "cmbuild --hand --ere 0.85"; RDP recommends aligning with "cmalign -g --noprob":
#     bacteria_model.cm  (from genome_bacteria_062013_aligned_round1.stk)
#     archaea_model.cm   (from genome_archaea_062013_aligned.stk)
#   E. coli K-12 16S reference (variable regions are defined on its coordinates)
#   variable_regions.tsv (Yarza et al. 2014, Nat Rev Microbiol; E. coli numbering)
# Source: AlessioMilanese/extract_regions_16s at the commit pinned by RADLibCreator
# (2cbcf8b5ecbf7aa5c5e06fc5161e3957fbe50d42), i.e. the same files the original
# RADlibVR used. The original used only bacteria_model.cm; we use both.
# Each file is verified against the git blob SHA-1 that GitHub records for it.
#
# Usage: bash 03_fetch_cms.sh        Output: models/  (+ models/SOURCES.tsv)
# Runs on the login node (network only).

set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT="${HERE}/models"
GIT=/home/as2654/miniconda3/bin/git
REPO=AlessioMilanese/extract_regions_16s
COMMIT=2cbcf8b5ecbf7aa5c5e06fc5161e3957fbe50d42
FILES=(
  DATA/RDPinfernal1.1Traindata/bacteria_model.cm
  DATA/RDPinfernal1.1Traindata/archaea_model.cm
  DATA/RDPinfernal1.1Traindata/README
  DATA/reference_sequence.fasta
  DATA/variable_regions.tsv
)
mkdir -p "${OUT}"

# git blob SHAs recorded at that commit
TREE="$(curl -fsS --retry 3 "https://api.github.com/repos/${REPO}/git/trees/${COMMIT}?recursive=1")"

printf "file\tsource_url\tgit_blob_sha1\tmd5\tbytes\n" > "${OUT}/SOURCES.tsv"
for path in "${FILES[@]}"; do
  name="$(basename "${path}")"
  [[ "${name}" == README ]] && name=RDP_README.txt
  url="https://raw.githubusercontent.com/${REPO}/${COMMIT}/${path}"
  expected="$(python3 -I -c 'import sys,json; t=json.load(sys.stdin)["tree"]; print([x["sha"] for x in t if x["path"]==sys.argv[1]][0])' "${path}" <<< "${TREE}")"
  curl -fsS --retry 3 --retry-delay 5 -o "${OUT}/${name}" "${url}"
  got="$("${GIT}" hash-object "${OUT}/${name}")"
  if [[ "${got}" != "${expected}" ]]; then
    echo "SHA mismatch for ${path}: got ${got}, expected ${expected}" >&2; exit 1
  fi
  printf "%s\t%s\t%s\t%s\t%s\n" "${name}" "${url}" "${got}" "$(md5sum "${OUT}/${name}" | cut -d' ' -f1)" "$(stat -c %s "${OUT}/${name}")" >> "${OUT}/SOURCES.tsv"
  echo "ok  ${name}  (git blob ${got})"
done

for cm in bacteria_model.cm archaea_model.cm; do
  echo "== ${cm}: $(grep -m1 '^INFERNAL' "${OUT}/${cm}")  $(grep -m1 '^NAME' "${OUT}/${cm}" | tr -s ' ')  $(grep -m1 '^CLEN' "${OUT}/${cm}" | tr -s ' ')"
done
