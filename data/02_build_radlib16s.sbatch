#!/bin/bash
#SBATCH --job-name=radlib16s_build
#SBATCH --partition=main
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --chdir=/projects/f_wj183_1/data/2026_RADlib/data
#SBATCH --output=/projects/f_wj183_1/data/2026_RADlib/data/logs/%x_%j.out
#SBATCH --error=/projects/f_wj183_1/data/2026_RADlib/data/logs/%x_%j.err
#
# 02_build_radlib16s.sbatch  --  build RADlib16S.fa from rna_from_genomic files
# (pure bash + awk/sort/zcat/curl/md5sum).
#
# Order: an organism-name-sorted slice of each assembly_summary (reference
# genomes only: accession, taxid, organism_name, file prefix). All BACTERIA in
# alphabetical name order first, then all ARCHAEA in alphabetical name order.
# Names are sorted after cleaning, case-insensitively, ties broken by accession.
#
# Records: every 16S rRNA record (gbkey=rRNA, product contains "16S") of each
# genome, in file order, appended as
#     >LOCUS_TAG taxid=<assembly taxid> organism="<full organism name>"
#     <sequence on one line, unmodified>
# Name cleaning: '[' and ']' removed, whitespace runs collapsed; nothing else
# is truncated or rewritten.
#
# Origin-spanning genes: a record whose location is join(...), or whose
# sequence length differs from its coordinate span, has its genome's
# genomic.fna + genomic.gff downloaded (md5-verified) into ori_check_tmp/
# (throwaway) and re-extracted independently from the GFF coordinates,
# wrapping across the origin of circular replicons. N_CONTROLS random genomes
# get the same check as a positive control. Any mismatch fails the job.
#
# Usage (from data/):  sbatch 02_build_radlib16s.sbatch
#   env LIMIT_PER_GROUP=N  test mode: first N genomes per group (by name order)
#   env OUTDIR=dir         output dir (default RADlib16S, or RADlib16S_test_N in test mode)
#   env N_CONTROLS=5 SEED=20261202
# Compute nodes on 'main' have internet (verified 2026-12-02); the downloads are small.

set -euo pipefail
export LC_ALL=C

HERE=/projects/f_wj183_1/data/2026_RADlib/data
cd "${HERE}"
LIMIT="${LIMIT_PER_GROUP:-0}"
N_CONTROLS="${N_CONTROLS:-5}"
SEED="${SEED:-20261202}"
if (( LIMIT > 0 )); then OUTDIR="${OUTDIR:-RADlib16S_test_${LIMIT}}"; else OUTDIR="${OUTDIR:-RADlib16S}"; fi
ORI_DIR="${HERE}/ori_check_tmp"
mkdir -p "${OUTDIR}" "${ORI_DIR}" logs

MANIFEST="${OUTDIR}/RADlib16S_manifest.tsv"   # order of genomes
RECORDS="${OUTDIR}/RADlib16S_records.tsv"     # one row per 16S record written
FASTA="${OUTDIR}/RADlib16S.fa"
ORI_TSV="${OUTDIR}/ori_check.tsv"
REPORT="${OUTDIR}/build_report.txt"

log() { echo "[$(date '+%F %T')] $*"; }
log "host $(hostname); OUTDIR=${OUTDIR}; LIMIT_PER_GROUP=${LIMIT}"

# ------------------------------------------------------------------ 1. manifest
# assembly_summary columns: 1 accession, 5 refseq_category, 6 taxid,
# 8 organism_name, 11 version_status, 20 ftp_path (basename = file prefix)
printf "order\tgroup\taccession\ttaxid\torganism\torganism_raw\tfile_prefix\n" > "${MANIFEST}"
for grp in bacteria archaea; do
  awk -F'\t' -v g="${grp}" 'BEGIN{OFS="\t"}
    $0 !~ /^#/ && $5 == "reference genome" && $11 == "latest" && $20 != "na" {
      clean = $8; gsub(/\[|\]/, "", clean); gsub(/[ \t]+/, " ", clean)
      sub(/^ /, "", clean); sub(/ $/, "", clean)
      ftp = $20; sub(/\/+$/, "", ftp)                 # ftp_path ends with "/"
      n = split(ftp, p, "/")
      # sort key: lower-case, leading punctuation ignored (e.g. '\''Nostoc azollae'\'' 0708)
      key = tolower(clean); sub(/^[^a-z0-9]+/, "", key)
      print key, g, $1, $6, clean, $8, p[n]
    }' "assembly_summary_${grp}.txt" \
  | sort -t$'\t' -k1,1 -k3,3 \
  | cut -f2- \
  | { if (( LIMIT > 0 )); then awk -v n="${LIMIT}" 'NR <= n'; else cat; fi; }
done | awk 'BEGIN{OFS="\t"} {print NR, $0}' >> "${MANIFEST}"
n_genomes=$(( $(wc -l < "${MANIFEST}") - 1 ))
log "manifest: ${n_genomes} genomes"

# ------------------------------------------------------------------ 2. parse
# One awk process reads a single stream: a marker line per genome followed by
# that genome's rna_from_genomic records.
MISSING="${OUTDIR}/missing_rna_files.txt"; : > "${MISSING}"
printf "order\tgroup\taccession\tid\ttaxid\tseqid\tstrand\tlocation\tlength\tpartial\tjoin\tspan_ok\n" > "${RECORDS}"

tail -n +2 "${MANIFEST}" | while IFS=$'\t' read -r ord grp acc taxid name raw prefix; do
  f="anno-rna/${grp}/${prefix}_rna_from_genomic.fna.gz"
  if [[ ! -s "${f}" ]]; then echo "${acc}	${f}" >> "${MISSING}"; continue; fi
  printf '##RADLIB\t%s\t%s\t%s\t%s\t%s\n' "${acc}" "${taxid}" "${name}" "${grp}" "${ord}"
  zcat "${f}"
done | awk -v fasta="${FASTA}.tmp" -v rec="${RECORDS}" '
  function flush(   loc, strand, isjoin, partial, s, span, m, a, b, id, seqid) {
    if (!keep) return
    keep = 0
    loc = attr["location"]
    strand = (loc ~ /complement\(/) ? "-" : "+"
    isjoin = (loc ~ /join\(/) ? 1 : 0
    partial = (loc ~ /[<>]/) ? 1 : 0
    span = 0; s = loc
    while (match(s, /<?[0-9]+\.\.>?[0-9]+/)) {
      m = substr(s, RSTART, RLENGTH); gsub(/[<>]/, "", m)
      split(m, ab, /\.\./); span += ab[2] - ab[1] + 1
      s = substr(s, RSTART + RLENGTH)
    }
    id = (attr["locus_tag"] != "") ? attr["locus_tag"] : hid
    seqid = hid; sub(/^lcl\|/, "", seqid); sub(/_rrna_.*/, "", seqid)
    print ">" id " taxid=" taxid " organism=\"" name "\"" > fasta
    print seq > fasta
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%d\t%d\t%d\t%d\n", ord, grp, acc, id, taxid, seqid, strand, loc, length(seq), partial, isjoin, (span == length(seq)) >> rec   # >> : keep the header line written above
  }
  /^##RADLIB\t/ { flush(); split($0, f, "\t"); acc = f[2]; taxid = f[3]; name = f[4]; grp = f[5]; ord = f[6]; next }
  /^>/ {
    flush()
    hid = substr($1, 2); delete attr
    h = $0
    while (match(h, /\[[^]=]+=[^]]*\]/)) {
      kv = substr(h, RSTART + 1, RLENGTH - 2); h = substr(h, RSTART + RLENGTH)
      k = substr(kv, 1, index(kv, "=") - 1); attr[k] = substr(kv, index(kv, "=") + 1)
    }
    keep = (attr["gbkey"] == "rRNA" && attr["product"] ~ /16S/)
    seq = ""
    next
  }
  keep { seq = seq $0 }
  END { flush() }
'
mv -f "${FASTA}.tmp" "${FASTA}"
n_missing=$(wc -l < "${MISSING}")
log "parsed: $(( $(wc -l < "${RECORDS}") - 1 )) 16S records; missing rna files: ${n_missing}"

# ------------------------------------------------------------------ 3. origin-spanning confirmation
fetch_verified() {   # <url> <dest_dir> <md5checksums text>
  local url="$1" dest="$2" md5s="$3" fname exp got try
  fname="$(basename "${url}")"
  exp="$(awk -v f="./${fname}" '$2 == f {print $1}' <<< "${md5s}")"
  [[ -n "${exp}" ]] || return 1
  for (( try = 0; try <= 3; try++ )); do
    if [[ -f "${dest}/${fname}" ]]; then
      got="$(md5sum "${dest}/${fname}" | cut -d' ' -f1)"
      [[ "${got}" == "${exp}" ]] && return 0
    fi
    (( try == 3 )) && break
    curl -fsS --retry 3 --retry-delay 5 --max-time 900 -o "${dest}/${fname}" "${url}" || true
  done
  return 1
}

# Independent GFF-based extraction, compared with each rna_from_genomic 16S
# record. Inputs (in order): genomic.gff, genomic.fna, rna_from_genomic.
CONFIRM_AWK='
  function rc(s,   i, o, c) { o = ""; for (i = length(s); i > 0; i--) { c = substr(s, i, 1); o = o ((c in C) ? C[c] : c) } return o }
  function getsub(sid, a, b,   o, i, i1, i2, L, line, from, to) {   # 1-based inclusive, needs b <= len
    L = W[sid]; o = ""
    i1 = int((a - 1) / L) + 1; i2 = int((b - 1) / L) + 1
    for (i = i1; i <= i2; i++) {
      line = S[sid, i]
      from = (i == i1) ? a - (i - 1) * L : 1
      to   = (i == i2) ? b - (i - 1) * L : length(line)
      o = o substr(line, from, to - from + 1)
    }
    return o
  }
  function part(sid, a, b) {   # wraps past the end of a circular replicon
    if (b > LEN[sid] && (sid in CIRC)) return getsub(sid, a, LEN[sid]) getsub(sid, 1, b - LEN[sid])
    return getsub(sid, a, b)
  }
  function attrv(col9, k,   n, i, kv, x) { n = split(col9, kv, ";"); for (i = 1; i <= n; i++) if (index(kv[i], k "=") == 1) return substr(kv[i], length(k) + 2); return "" }
  BEGIN { FS = "\t"; split("A T C G R Y K M B V D H N a t c g r y k m b v d h n", x, " "); split("T A G C Y R M K V B H D N t a g c y r m k v b h d n", y, " "); for (i in x) C[x[i]] = y[i] }
  FNR == 1 { fi++ }
  fi == 1 {
    if ($0 ~ /^#/) next
    if ($3 == "region" && $9 ~ /Is_circular=true/) CIRC[$1] = 1
    if ($3 != "rRNA" || $9 !~ /16S/) next
    key = attrv($9, "locus_tag"); if (key == "") key = attrv($9, "ID")
    if (!(key in NP)) { KEYS[++NK] = key; STR[key] = $7; SID[key] = $1 }
    NP[key]++; PS[key, NP[key]] = $4 + 0; PE[key, NP[key]] = $5 + 0
    next
  }
  fi == 2 {
    if (/^>/) { split($0, hw, " "); cur = substr(hw[1], 2); nl[cur] = 0; next }
    nl[cur]++; S[cur, nl[cur]] = $0; LEN[cur] += length($0); if (nl[cur] == 1) W[cur] = length($0)
    next
  }
  fi == 3 {
    if (/^>/) {
      keep = ($0 ~ /\[gbkey=rRNA\]/ && $0 ~ /\[product=[^]]*16S/)
      if (keep) { k = $0; sub(/.*\[locus_tag=/, "", k); sub(/\].*/, "", k); if ($0 !~ /locus_tag=/) { split($0, hw, " "); k = substr(hw[1], 2) }; RK[++NR3] = k; RQ[k] = "" }
      next
    }
    if (keep) RQ[k] = RQ[k] $0
    next
  }
  END {
    for (j = 1; j <= NK; j++) {
      key = KEYS[j]; n = NP[key]; sid = SID[key]
      # sort parts by start (n is tiny)
      for (a = 1; a <= n; a++) for (b = a + 1; b <= n; b++) if (PS[key, b] < PS[key, a]) {
        t = PS[key, a]; PS[key, a] = PS[key, b]; PS[key, b] = t; t = PE[key, a]; PE[key, a] = PE[key, b]; PE[key, b] = t }
      start = 1
      if (n > 1 && PS[key, 1] == 1 && PE[key, n] == LEN[sid]) {   # split across the origin: rotate at the largest gap
        best = 0; for (a = 1; a < n; a++) if (PS[key, a + 1] - PE[key, a] > best) { best = PS[key, a + 1] - PE[key, a]; start = a + 1 }
      }
      plus = ""
      for (a = 0; a < n; a++) { i = ((start - 1 + a) % n) + 1; plus = plus part(sid, PS[key, i], PE[key, i]) }
      g = (STR[key] == "-") ? rc(plus) : plus
      wrap = (n > 1 || PE[key, 1] > LEN[sid]) ? "spans_origin_or_multipart" : "simple"
      if (!(key in RQ)) { st = "NOT_IN_RNA"; lr = 0 }
      else { lr = length(RQ[key]); st = (toupper(RQ[key]) == toupper(g)) ? "IDENTICAL" : "SEQ_DIFF"; seen[key] = 1 }
      printf "%s\t%s\t%s\t%s\t%d\t%d\t%d\t%s\n", acc, why, key, st, lr, length(g), n, wrap
    }
    for (j = 1; j <= NR3; j++) if (!(RK[j] in seen)) printf "%s\t%s\t%s\tNOT_IN_GFF\t%d\t0\t0\t-\n", acc, why, RK[j], length(RQ[RK[j]])
  }
'

printf "accession\treason\tid\tstatus\tlen_rna\tlen_gff\tn_gff_parts\tgeometry\n" > "${ORI_TSV}"
CONFIRM_LIST="${OUTDIR}/ori_check_list.tsv"
{
  awk -F'\t' 'NR > 1 && $11 == 1 {print $3 "\t" $2 "\tjoin"}' "${RECORDS}"
  awk -F'\t' 'NR > 1 && $12 == 0 {print $3 "\t" $2 "\tspan_mismatch"}' "${RECORDS}"
  # positive controls: random genomes with >= 2 copies (one archaeon if available)
  awk -F'\t' 'NR > 1 {n[$3] = $2; c[$3]++} END {for (a in c) if (c[a] >= 2) print a "\t" n[a]}' "${RECORDS}" \
    | sort | awk -F'\t' -v seed="${SEED}" 'BEGIN{srand(seed)} {print rand() "\t" $0}' | sort -k1,1g | cut -f2- \
    | awk -F'\t' -v n="${N_CONTROLS}" '$2 == "archaea" && !arc {arc = 1; print $1 "\t" $2 "\tcontrol"; k++; next}
                                        $2 == "bacteria" && b < n - 1 {b++; print $1 "\t" $2 "\tcontrol"}'
} | awk -F'\t' '!seen[$1]++' > "${CONFIRM_LIST}"
log "origin/span confirmation: $(awk -F'\t' '$3 != "control"' "${CONFIRM_LIST}" | wc -l) flagged genomes + $(awk -F'\t' '$3 == "control"' "${CONFIRM_LIST}" | wc -l) controls"

ori_fail=0
while IFS=$'\t' read -r acc grp why; do
  row="$(awk -F, -v a="${acc}" '$1 == a' "reference_genomes_${grp}.csv")"
  IFS=, read -r _ _ _ _ _ rna_url fna_url gff_url md5_url _ <<< "${row}"
  dest="${ORI_DIR}/${acc}"; mkdir -p "${dest}"
  if ! md5s="$(curl -fsS --retry 3 --retry-delay 5 --max-time 120 "${md5_url}")" \
     || ! fetch_verified "${fna_url}" "${dest}" "${md5s}" || ! fetch_verified "${gff_url}" "${dest}" "${md5s}"; then
    printf "%s\t%s\t-\tDOWNLOAD_FAILED\t0\t0\t0\t-\n" "${acc}" "${why}" >> "${ORI_TSV}"; ori_fail=1; continue
  fi
  prefix="$(basename "${rna_url}" _rna_from_genomic.fna.gz)"
  awk -v acc="${acc}" -v why="${why}" "${CONFIRM_AWK}" \
    <(zcat "${dest}/${prefix}_genomic.gff.gz") <(zcat "${dest}/${prefix}_genomic.fna.gz") \
    <(zcat "anno-rna/${grp}/${prefix}_rna_from_genomic.fna.gz") >> "${ORI_TSV}"
done < "${CONFIRM_LIST}"
n_ori_bad=$(awk -F'\t' 'NR > 1 && $4 != "IDENTICAL"' "${ORI_TSV}" | wc -l)
(( n_ori_bad == 0 )) || ori_fail=1
log "confirmation: $(awk -F'\t' 'NR > 1 && $4 == "IDENTICAL"' "${ORI_TSV}" | wc -l) identical, ${n_ori_bad} not identical"

# ------------------------------------------------------------------ 4. validation + report
bad_headers=$(grep '^>' "${FASTA}" | grep -cvE '^>[^ ]+ taxid=[0-9]+ organism="[^]["]+"$' || true)
dup_ids=$(grep '^>' "${FASTA}" | cut -d' ' -f1 | sort | uniq -d | wc -l)
bad_seq=$(awk '!/^>/ && (length($0) == 0 || $0 ~ /[^ACGTRYSWKMBDHVN]/)' "${FASTA}" | wc -l)
# organism order in the FASTA must equal manifest order (genomes with >= 1 record)
order_ok=$(diff -q <(awk -F'\t' 'NR > 1 {print $1}' "${RECORDS}" | uniq) \
                   <(awk -F'\t' 'NR > 1 {print $1}' "${RECORDS}" | sort -n | uniq) >/dev/null && echo yes || echo no)
grp_ok=$(awk -F'\t' 'NR > 1 {print $2}' "${RECORDS}" | uniq | paste -sd, -)

{
  echo "RADlib16S build report  $(date '+%F %T')  host $(hostname)  job ${SLURM_JOB_ID:-interactive}"
  echo "inputs: assembly_summary snapshots (see summary_provenance.tsv); rna_from_genomic files in anno-rna/"
  echo "LIMIT_PER_GROUP=${LIMIT}"
  echo
  echo "genomes in manifest:              ${n_genomes}"
  echo "missing rna_from_genomic files:   ${n_missing}"
  awk -F'\t' 'NR == FNR {if (FNR > 1) {g[$2]++; m[$3] = $2}; next}
              FNR > 1 {r[$2]++; has[$3] = 1}
              END {for (a in m) if (!(a in has)) z[m[a]]++
                   for (x in g) printf "%-9s genomes: %6d   with 16S: %6d   without 16S: %5d   16S records: %7d\n", x, g[x], g[x] - z[x], z[x], r[x]}' \
      "${MANIFEST}" "${RECORDS}" | sort
  echo "16S records total:                $(( $(wc -l < "${RECORDS}") - 1 ))"
  echo "distinct taxids / names:          $(awk -F'\t' 'NR > 1 {print $5}' "${RECORDS}" | sort -u | wc -l) / $(grep '^>' "${FASTA}" | sed 's/.*organism="//' | sort -u | wc -l)"
  echo "partial records (< or > in loc):  $(awk -F'\t' 'NR > 1 && $10 == 1' "${RECORDS}" | wc -l)"
  echo "records < 1000 bp:                $(awk -F'\t' 'NR > 1 && $9 < 1000' "${RECORDS}" | wc -l)"
  echo "join() records:                   $(awk -F'\t' 'NR > 1 && $11 == 1' "${RECORDS}" | wc -l)"
  echo "length != coordinate span:        $(awk -F'\t' 'NR > 1 && $12 == 0' "${RECORDS}" | wc -l)"
  echo "names with [] removed:            $(awk -F'\t' 'NR > 1 && $6 ~ /\[|\]/' "${MANIFEST}" | wc -l) genomes"
  echo
  echo "VALIDATION"
  echo "malformed headers:                ${bad_headers}"
  echo "duplicate record ids:             ${dup_ids}"
  echo "empty/non-IUPAC sequences:        ${bad_seq}"
  echo "records in manifest order:        ${order_ok}"
  echo "group order:                      ${grp_ok}"
  echo "origin/span confirmations:        $(awk -F'\t' 'NR > 1' "${ORI_TSV}" | wc -l) records checked, ${n_ori_bad} not identical (see ${ORI_TSV})"
  echo
  echo "genomes without any 16S record:"
  awk -F'\t' 'NR == FNR {if (FNR > 1) has[$3] = 1; next} FNR > 1 && !($3 in has) {print "  " $2 "\t" $3 "\t" $5}' "${RECORDS}" "${MANIFEST}"
} > "${REPORT}"
cat "${REPORT}"

status=0
(( n_missing == 0 && bad_headers == 0 && dup_ids == 0 && bad_seq == 0 )) || status=1
[[ "${order_ok}" == yes ]] || status=1
(( ori_fail == 0 )) || status=1
log "done, exit ${status}"
exit "${status}"
