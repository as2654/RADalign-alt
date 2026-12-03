#!/bin/bash
#SBATCH --job-name=radlib_vr
#SBATCH --partition=main
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:30:00
#SBATCH --chdir=/projects/f_wj183_1/data/2026_RADlib/data
#SBATCH --output=/projects/f_wj183_1/data/2026_RADlib/data/logs/vr/%x_%A_%a.out
#SBATCH --error=/projects/f_wj183_1/data/2026_RADlib/data/logs/vr/%x_%A_%a.err
#
# 04_cmalign_vr.sbatch -- one array task = one chunk of 16S records of one group.
# Cuts V1-V9 out of each RADlib16S record and writes, per locus tag,
#   RADlibVR/vr/<GROUP>/<LOCUS_TAG>.fa   (9 entries, V1..V9, in that order)
# with headers  >LOCUS_TAG taxid=N organism="Name" variable_region=K
# A region the sequence does not cover (partial copy) is written as an empty entry.
#
# Method (per chunk):
#   1. input = E. coli K-12 16S reference + the chunk's 16S records (named by locus tag)
#   2. cmalign -g --dnaout --noprob --outformat Pfam --cpu 0 --mxsize 512
#      (global, as RDP recommends for these models; truncated alignment stays ON
#      for partial copies; --dnaout so no U->T rewrite), model by group:
#        bacteria -> models/bacteria_model.cm, archaea -> models/archaea_model.cm
#   3. V regions (Yarza 2014, E. coli numbering, models/variable_regions.tsv):
#      region [s,e] = all alignment columns after the column of E. coli residue s-1
#      up to and including the column of residue e (same rule as extract_regions);
#      gaps removed, upper-cased.
#   If cmalign fails on the chunk, each record is retried alone (--mxsize RETRY_MXSIZE);
#   records that still fail are listed in RADlibVR/qc/<GROUP>/<TAG>.failed.tsv.
#
# Required env: GROUP (archaea|bacteria), CHUNK (records per task).
# Optional env:
#   OUTROOT       output root (default RADlibVR)
#   POOL          TSV "locus_tag<TAB>group" (with header) of records to (re)do. Task i
#                 takes the i-th CHUNK-sized slice of the pool's GROUP rows instead of
#                 the i-th slice of the whole group. Outputs are tagged <poolname>_chunk_<i>
#                 so the original chunk QC files are left untouched.
#   MXSIZE        cmalign --mxsize (Mb) for the chunk alignment   (default 512)
#   RETRY_MXSIZE  cmalign --mxsize (Mb) for single-record retries (default 768)
# Submitted by 04_submit_vr.sh (full run) or 04_resubmit_missing_vr.sh (unfinished pool).
# Re-running a task overwrites its outputs.

set -euo pipefail
export LC_ALL=C
HERE=/projects/f_wj183_1/data/2026_RADlib/data
cd "${HERE}"
CMALIGN=/projects/f_wj183_1/apps/conda_envs/RADbuild/bin/cmalign
: "${GROUP:?set GROUP}"; : "${CHUNK:?set CHUNK}"
TASK="${SLURM_ARRAY_TASK_ID:?must run as an array task}"
case "${GROUP}" in bacteria|archaea) ;; *) echo "bad GROUP ${GROUP}" >&2; exit 1;; esac
CM="models/${GROUP}_model.cm"
FA16S=RADlib16S/RADlib16S.fa
RECORDS=RADlib16S/RADlib16S_records.tsv
OUTROOT="${OUTROOT:-RADlibVR}"
MXSIZE="${MXSIZE:-512}"
RETRY_MXSIZE="${RETRY_MXSIZE:-768}"
VRDIR="${OUTROOT}/vr/${GROUP}"
QCDIR="${OUTROOT}/qc/${GROUP}"
if [[ -n "${POOL:-}" ]]; then
  [[ -s "${POOL}" ]] || { echo "POOL ${POOL} missing or empty" >&2; exit 1; }
  PNAME="$(basename "${POOL}" .tsv)"; SRC="${POOL}"; IDCOL=1      # pool: locus_tag, group
else
  PNAME="";                           SRC="${RECORDS}"; IDCOL=4   # records: order, group, accession, id, ...
fi
TAG="${PNAME:+${PNAME}_}chunk_$(printf %05d "${TASK}")"
WORK="${OUTROOT}/work/${GROUP}_${TAG}"
mkdir -p "${VRDIR}" "${QCDIR}" "${WORK}"
START=$(( TASK * CHUNK ))
echo "[$(date '+%F %T')] $(hostname) ${GROUP} ${TAG}: rows ${START}..$(( START + CHUNK - 1 )) of ${GROUP} in ${SRC}; mxsize ${MXSIZE}/${RETRY_MXSIZE}"

# ---- 1. chunk input: reference first, then this slice's records (in RADlib16S order)
awk -F'\t' -v G="${GROUP}" -v s="${START}" -v n="${CHUNK}" -v c="${IDCOL}" \
    'NR > 1 && $2 == G { k++; if (k > s && k <= s + n) print $c }' "${SRC}" > "${WORK}/ids.txt"
n_in=$(wc -l < "${WORK}/ids.txt")
if (( n_in == 0 )); then echo "no records in this slice"; rm -f "${WORK}/ids.txt"; rmdir "${WORK}" 2>/dev/null || true; touch "${QCDIR}/${TAG}.done"; exit 0; fi
{
  echo ">REFERENCE_Ecoli_K12"
  grep -v '^>' models/reference_sequence.fasta | tr -d '\n'; echo
} > "${WORK}/in.fa"
awk -v hdr="${WORK}/headers.tsv" -v fa="${WORK}/in.fa" '
  NR == FNR { want[$1] = 1; next }
  /^>/ { id = substr($1, 2); keep = (id in want)
         if (keep) { print ">" id >> fa; print id "\t" substr($0, 2) > hdr; seen[id] = 1 }
         next }
  keep { print >> fa }
  END { for (id in want) if (!(id in seen)) { print "locus tag not in RADlib16S: " id > "/dev/stderr"; bad = 1 }
        exit bad }
' "${WORK}/ids.txt" FS=' ' "${FA16S}"
if (( $(wc -l < "${WORK}/headers.tsv") != n_in )); then echo "selected $(wc -l < "${WORK}/headers.tsv") records, expected ${n_in}" >&2; exit 4; fi

# ---- 2. align
CMOPTS=(-g --dnaout --noprob --outformat Pfam --informat fasta --cpu 0)
# --mxsize caps the DP matrix (default 1024 Mb) to stay inside the 1G job;
# cmalign tightens its HMM bands to fit. Measured need: ~75 Mb per sequence.
: > "${QCDIR}/${TAG}.failed.tsv"
if ! "${CMALIGN}" "${CMOPTS[@]}" --mxsize "${MXSIZE}" --sfile "${WORK}/scores.txt" -o "${WORK}/aln.pfam" "${CM}" "${WORK}/in.fa" > "${WORK}/cmalign.log" 2>&1; then
  echo "chunk alignment failed; retrying records one at a time" >&2
  cat "${WORK}/cmalign.log" >&2
  : > "${WORK}/aln.pfam"; : > "${WORK}/scores.txt"
  ref="$(sed -n 2p "${WORK}/in.fa")"
  while IFS=$'\t' read -r id _; do
    awk -v id="${id}" '/^>/{k = (substr($1, 2) == id)} k' "${WORK}/in.fa" > "${WORK}/one.fa"
    printf ">REFERENCE_Ecoli_K12\n%s\n" "${ref}" | cat - "${WORK}/one.fa" > "${WORK}/one_in.fa"
    if "${CMALIGN}" "${CMOPTS[@]}" --mxsize "${RETRY_MXSIZE}" --sfile "${WORK}/one.sc" -o "${WORK}/one.pfam" "${CM}" "${WORK}/one_in.fa" > "${WORK}/one.log" 2>&1; then
      echo "##ALIGNMENT" >> "${WORK}/aln.pfam"; cat "${WORK}/one.pfam" >> "${WORK}/aln.pfam"; grep -v '^#' "${WORK}/one.sc" >> "${WORK}/scores.txt"
    else
      rc=$?
      cat "${WORK}/one.log" >&2
      why="$(grep -m1 '^Error' "${WORK}/one.log" | tr '\t' ' ' || true)"
      if [[ -z "${why}" ]]; then why="cmalign exit ${rc}"; (( rc == 137 )) && why+=" (killed: job memory too small for this --mxsize)"; fi
      printf "%s\tcmalign_failed\t%s\n" "${id}" "${why} (retry mxsize ${RETRY_MXSIZE})" >> "${QCDIR}/${TAG}.failed.tsv"
    fi
  done < "${WORK}/headers.tsv"
fi

# ---- 3. cut regions; one 9-entry FASTA per locus tag; per-chunk QC table
# aln.pfam holds one alignment (or several, separated by "##ALIGNMENT" in fallback
# mode); each starts with the reference row.
awk -v vrdir="${VRDIR}" -v qc="${QCDIR}/${TAG}.tsv" -v grp="${GROUP}" '
  FILENAME ~ /variable_regions.tsv$/ { if ($1 ~ /^V[1-9]$/) { nr++; RN[nr] = substr($1, 2); VS[nr] = $2; RE[nr] = $3 } ; next }
  FILENAME ~ /headers.tsv$/ { H[$1] = $2; next }
  FILENAME ~ /scores.txt$/ { if ($0 !~ /^#/ && NF >= 8) { SC[$2] = $7; TR[$2] = $6; CF[$2] = $4; CT[$2] = $5 } ; next }
  # alignment rows
  /^##ALIGNMENT/ { haveref = 0; next }
  /^#/ || /^\/\// || NF < 2 { next }
  {
    name = $1; aseq = $2
    if (name == "REFERENCE_Ecoli_K12") {        # map E. coli residue number -> column
      delete COL; p = 0
      for (c = 1; c <= length(aseq); c++) { ch = substr(aseq, c, 1); if (ch !~ /[-.~]/) { p++; COL[p] = c } }
      haveref = 1; next
    }
    if (!haveref) { print "no reference row before " name > "/dev/stderr"; exit 2 }
    out = vrdir "/" name ".fa"; lens = ""; nempty = 0
    for (r = 1; r <= nr; r++) {
      from = COL[VS[r] - 1] + 1; to = COL[RE[r]]
      s = substr(aseq, from, to - from + 1); gsub(/[-.~]/, "", s); s = toupper(s)
      print ">" H[name] " variable_region=" RN[r] > out
      print s > out
      lens = lens "\t" length(s); if (length(s) == 0) nempty++
    }
    close(out)
    printf "%s\t%s\t%s\t%s\t%s\t%s%s\t%d\n", name, grp, SC[name], TR[name], CF[name], CT[name], lens, nempty > qc
    done[name] = 1
  }
  END { for (id in H) if (!(id in done)) print id > "/dev/stderr" }
' FS='\t' models/variable_regions.tsv FS='\t' "${WORK}/headers.tsv" FS=' ' "${WORK}/scores.txt" FS=' ' "${WORK}/aln.pfam" 2> "${WORK}/not_written.txt"

while read -r id; do
  grep -q "^${id}	" "${QCDIR}/${TAG}.failed.tsv" || printf "%s\tnot_in_alignment\t-\n" "${id}" >> "${QCDIR}/${TAG}.failed.tsv"
done < "${WORK}/not_written.txt"

n_out=$(wc -l < "${QCDIR}/${TAG}.tsv")
n_fail=$(wc -l < "${QCDIR}/${TAG}.failed.tsv")
echo "[$(date '+%F %T')] records in: ${n_in}  written: ${n_out}  failed: ${n_fail}"
if (( n_out + n_fail != n_in )); then echo "ACCOUNTING ERROR" >&2; exit 3; fi

# keep the scores + log; drop bulky intermediates
cp "${WORK}/scores.txt" "${QCDIR}/${TAG}.scores.txt"
rm -f "${WORK}/in.fa" "${WORK}/aln.pfam" "${WORK}/one.fa" "${WORK}/one_in.fa" "${WORK}/one.pfam" "${WORK}/one.sc" "${WORK}/one.log" \
      "${WORK}/headers.tsv" "${WORK}/scores.txt" "${WORK}/cmalign.log" "${WORK}/not_written.txt" "${WORK}/ids.txt"
rmdir "${WORK}" 2>/dev/null || true
touch "${QCDIR}/${TAG}.done"
