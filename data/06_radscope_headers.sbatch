#!/bin/bash
#SBATCH --job-name=radlib_radscope_hdr
#SBATCH --partition=main
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --chdir=/projects/f_wj183_1/data/2026_RADlib/data
#SBATCH --output=/projects/f_wj183_1/data/2026_RADlib/data/logs/%x_%j.out
#SBATCH --error=/projects/f_wj183_1/data/2026_RADlib/data/logs/%x_%j.err
#
# 06_radscope_headers.sbatch -- RADscopeDB header table for the rebuilt RADlib16S.
#   06a_rad_taxonomy_headers.py   (verbatim copy of 2026_RADscopeDB_setup/01_rad_taxonomy_headers.py)
#       RADlib16S/RADlib16S.fa -> RADlib16S_headers.txt
#       each header + taxonomy="d__;k__;p__;c__;o__;f__;g__;s__" from taxonkit reformat
#   06b_collapse_taxid_headers.py (verbatim copy of 2026_RADscopeDB_setup/02_collapse_taxid_headers.py)
#       RADlib16S_headers.txt -> RADlib16S_headers_collapsed.txt
#       one line per taxid, its locus tags comma-joined, in order of first appearance
#   taxonomy_overrides.tsv (taxid, taxonomy, reason): MANUAL lineages, applied to both files
#       after 06b, only to taxids whose lineage came out blank (taxid not in the taxdump).
#       Currently 1 entry: taxid 3435891 Pasteurella paradagmatis (see README.md).
# Taxonomy: NCBI taxdump downloaded 2026-12-02 into taxdump/ (md5-verified; see taxdump/SOURCE.txt).
# taxonkit v0.20.0 from /projects/f_wj183_1/apps/conda_envs/RADbuild.
# Then validates the outputs (see the log).

set -euo pipefail
export LC_ALL=C
cd /projects/f_wj183_1/data/2026_RADlib/data
ENV=/projects/f_wj183_1/apps/conda_envs/RADbuild
PY="/usr/bin/python3 -I"
export PATH="${ENV}/bin:${PATH}"           # the scripts look up taxonkit on PATH
FA16S=RADlib16S/RADlib16S.fa
HDR=RADlib16S_headers.txt
COL=RADlib16S_headers_collapsed.txt
ORIG=/projects/f_wj183_1/work/Avi/2026_RADscopeDB_setup/RADlib16S_headers_collapsed.txt   # read only, for comparison
log() { echo "[$(date '+%F %T')] $*"; }
log "$(hostname) job ${SLURM_JOB_ID:-interactive}; $(taxonkit version); $(${PY} --version)"

# ---- taxdump (archive fetched on the login node; unpacked here)
if [[ ! -s taxdump/nodes.dmp ]]; then
  (cd taxdump && md5sum -c taxdump.tar.gz.md5)
  tar -xzf taxdump/taxdump.tar.gz -C taxdump nodes.dmp names.dmp merged.dmp delnodes.dmp
  rm -f taxdump/ranks.txt                  # taxonkit rank cache, rebuilt on first use
  {
    echo -e "file\ttaxdump.tar.gz"
    echo -e "url\thttps://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"
    echo -e "server_last_modified\tThu, 03 Dec 2026 02:29:41 GMT"
    echo -e "downloaded\t2026-12-02 (login node)"
    echo -e "md5\t$(cut -d' ' -f1 taxdump/taxdump.tar.gz.md5) (matches NCBI taxdump.tar.gz.md5)"
    echo -e "unpacked\tnodes.dmp names.dmp merged.dmp delnodes.dmp"
  } > taxdump/SOURCE.txt
fi

# ---- 1. headers + taxonomy ; 2. collapse by taxid
log "06a: taxonomy headers"
${PY} 06a_rad_taxonomy_headers.py "${FA16S}" "${HDR}" --taxdump-dir taxdump --threads "${SLURM_CPUS_PER_TASK:-4}" 2> logs/06a_stderr.txt || { cat logs/06a_stderr.txt >&2; exit 1; }
cat logs/06a_stderr.txt
log "06b: collapse by taxid"
${PY} 06b_collapse_taxid_headers.py "${HDR}" "${COL}" 2> logs/06b_stderr.txt || { cat logs/06b_stderr.txt >&2; exit 1; }
grep -v '^WARNING\|^  first:\|^  this:' logs/06b_stderr.txt || true
n_warn=$(grep -c '^WARNING' logs/06b_stderr.txt || true)

# ---- 2b. manual taxonomy overrides (blank lineages only; a lineage NCBI provides always wins)
OVR=taxonomy_overrides.tsv
if [[ -s "${OVR}" ]]; then
  log "applying ${OVR}"
  for f in "${HDR}" "${COL}"; do
    awk -F'\t' -v ovr="${OVR}" '
      BEGIN { while ((getline l < ovr) > 0) { split(l, a, "\t"); if (a[1] ~ /^[0-9]+$/) L[a[1]] = a[2] } }
      { t = $0; sub(/.* taxid=/, "", t); sub(/ .*/, "", t)
        if (t in L) {
          cur = $0; sub(/.*taxonomy="/, "", cur); sub(/"$/, "", cur)
          if (cur == "" || cur == ";;;;;;;") { sub(/taxonomy="[^"]*"$/, "taxonomy=\"" L[t] "\""); n[t]++ }
          else kept[t] = cur }
        print }
      END { for (t in L) printf "  override taxid %s: %s\n", t, (t in n) ? "applied to " n[t] " line(s) of " FILENAME : ((t in kept) ? "NOT applied, taxdump now gives: " kept[t] : "taxid not present") > "/dev/stderr" }
    ' "${f}" 2>&1 > "${f}.tmp" && mv -f "${f}.tmp" "${f}"
  done
fi

# ---- 3. validation
status=0
check() { if eval "$2"; then echo "  ok    $1"; else echo "  FAIL  $1"; status=1; fi; }
n16=$(grep -c '^>' "${FA16S}")
n_hdr=$(wc -l < "${HDR}")
n_tax=$(grep '^>' "${FA16S}" | awk '{print $2}' | sort -u | wc -l)
n_col=$(wc -l < "${COL}")
RE='^>[^ ]+ taxid=[0-9]+ organism="[^"]*" taxonomy="[^"]*"$'
n_hdr_bad=$(grep -cvE "${RE}" "${HDR}" || true)
n_col_bad=$(grep -cvE "${RE}" "${COL}" || true)
n_empty=$(grep -c 'taxonomy=""$' "${COL}" || true)
n_ranks_bad=$(awk '{ t = $0; sub(/.*taxonomy="/, "", t); sub(/"$/, "", t)
                     if (t != "" && t !~ /^(d__[^;]+)?;(k__[^;]+)?;(p__[^;]+)?;(c__[^;]+)?;(o__[^;]+)?;(f__[^;]+)?;(g__[^;]+)?;(s__[^;]+)?$/) n++ } END { print n + 0 }' "${COL}")
n_blank=$(grep -c 'taxonomy=";;;;;;;"$' "${COL}" || true)
# locus tags: every RADlib16S id appears exactly once across the collapsed lines, same order
ids_match=$(cmp -s <(grep '^>' "${FA16S}" | awk '{print substr($1, 2)}' | sort) \
                   <(awk '{ sub(/^>/, ""); n = split($1, a, ","); for (i = 1; i <= n; i++) print a[i] }' "${COL}" | sort) && echo yes || echo no)
echo
echo "validation:"
check "headers file: ${n_hdr} lines = ${n16} RADlib16S records"             "(( n_hdr == n16 ))"
check "headers file: ${n_hdr_bad} lines off the header grammar"              "(( n_hdr_bad == 0 ))"
check "collapsed: ${n_col} lines = ${n_tax} distinct taxids"                 "(( n_col == n_tax ))"
check "collapsed: ${n_col_bad} lines off the header grammar"                 "(( n_col_bad == 0 ))"
check "collapsed: every RADlib16S locus tag listed exactly once"             "[[ ${ids_match} == yes ]]"
check "collapsed: ${n_ranks_bad} lineages not in d;k;p;c;o;f;g;s slot form (a rank absent in NCBI = empty slot, as in the original)" "(( n_ranks_bad == 0 ))"
echo "  info  taxids with all 8 slots empty (taxid not in taxdump; 06a writes \";;;;;;;\"): ${n_blank}  $(grep 'taxonomy=";;;;;;;"$' "${COL}" | cut -d' ' -f2- | sed 's/ taxonomy=.*//' | tr '\n' ' ')"
echo "  info  taxids with empty taxonomy (no lineage in taxdump): ${n_empty}"
echo "  info  06b warnings (same taxid, different organism/taxonomy; first kept): ${n_warn}  (logs/06b_stderr.txt)"
echo "  info  lineages with >=1 empty rank slot: $(grep -cE 'taxonomy="[^"]*(;;|^;|="?;)' "${COL}" || true)"

# ---- 4. comparison with the original RADscopeDB file (taxids in both)
if [[ -r "${ORIG}" ]]; then
  echo
  echo "vs original ${ORIG}:"
  awk 'function tx(h) { sub(/.* taxid=/, "", h); sub(/ .*/, "", h); return h }
       function lin(h) { sub(/.*taxonomy="/, "", h); sub(/"$/, "", h); return h }
       NR == FNR { O[tx($0)] = lin($0); next }
       { t = tx($0); if (!(t in O)) { onlynew++; next }; both++; seen[t] = 1
         if (O[t] == lin($0)) same++; else { d++; if (d <= 5) ex = ex "\n      " t "\n        old " O[t] "\n        new " lin($0) } }
       END { for (t in O) if (!(t in seen)) onlyold++
             printf "  taxids in both %d | identical lineage %d | lineage differs %d | only in original %d | only in new %d%s\n", both, same, d, onlyold, onlynew, ex }' \
       "${ORIG}" "${COL}"
fi
md5sum "${HDR}" "${COL}"
log "done, exit ${status}"
exit "${status}"
