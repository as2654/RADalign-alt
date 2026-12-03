#!/usr/bin/env bash
# compare_taxids.sh -- taxid / species coverage of the rebuilt RADlib16S.fa vs the original.
#  - distinct taxids old / new / shared
#  - species level: each taxid mapped to its NCBI species ancestor (merged.dmp followed)
#  - every taxid found only in the original is classified:
#      A merged by NCBI into a taxid we have
#      B same locus tags, reassigned to another taxid
#      C genome not in the new reference set, species still present through another genome
#      D genome not in the new reference set, species absent from the new build
#      E taxid deleted by NCBI
#    and written to validation/results/old_only_taxids.tsv (read by lost_species.sh)
# Taxdump: data/taxdump (2026-12-02); override with env TAXDUMP=dir.
# Read-only except validation/results/. Run from data/ on a compute node (needs ~4 GB):
#   srun -p main -c1 --mem=8G -t 00:20:00 bash validation/compare_taxids.sh
set -uo pipefail
export LC_ALL=C
cd /projects/f_wj183_1/data/2026_RADlib/data
O=/projects/f_wj183_1/work/Avi/2026_RADscopeDB_setup     # original RADlib files (read only)
T="${TAXDUMP:-taxdump}"
R=validation/results
W=taxid_cmp_tmp                                          # throwaway, removed at the end
mkdir -p "$W" "$R"
hdr() { grep '^>' "$1" | awk '{ id = substr($1, 2); t = $2; sub(/taxid=/, "", t); o = $0; sub(/.*organism="/, "", o); sub(/"$/, "", o); print id "\t" t "\t" o }'; }
hdr "$O/RADlib16S.fa"      > "$W/old.tsv"
hdr RADlib16S/RADlib16S.fa > "$W/new.tsv"
echo "taxdump: $T"

gawk -F'\t' -v out="$R/old_only_taxids.tsv" '
  FILENAME ~ /merged.dmp$/   { M[$1] = $3; next }              # old_taxid -> current taxid
  FILENAME ~ /delnodes.dmp$/ { D[$1] = 1; next }
  FILENAME ~ /nodes.dmp$/    { P[$1] = $3; R[$1] = $5; next }  # parent, rank
  FILENAME ~ /old.tsv$/      { ot[$2]++; oname[$2] = $3; oid[$1] = $2; next }
  FILENAME ~ /new.tsv$/      { nt[$2]++; nid[$1] = $2; next }
  function cur(t) { return (t in M) ? M[t] : t }
  function sp(t,   x, g) { x = cur(t); g = 0
    while ((x in R) && R[x] != "species" && x != 1 && g++ < 60) x = P[x]
    return ((x in R) && R[x] == "species") ? x : "NA" }
  END {
    for (t in ot) n_old++; for (t in nt) n_new++
    for (t in ot) if (t in nt) both++
    for (t in nt) { s = sp(t); if (s != "NA") nsp[s] = 1 }
    for (t in ot) { s = sp(t); if (s != "NA") osp[s] = 1 }
    for (s in osp) { n_osp++; if (s in nsp) sp_both++ }
    for (s in nsp) n_nsp++
    printf "distinct taxids : old %d | new %d | shared %d | only in old %d | only in new %d\n", n_old, n_new, both, n_old - both, n_new - both
    printf "species-level   : old %d | new %d | old species present in new %d | old species absent from new %d\n", n_osp, n_nsp, sp_both, n_osp - sp_both
    printf "(species = taxdump species ancestor of each taxid, after following merged.dmp)\n\n"
    for (id in oid) { t = oid[id]; if (t in nt) continue
      if (id in nid) { if (!(t in moved)) moved[t] = nid[id] } }
    print "taxid\trecords_in_old\tclass\tclass_description\torganism_in_old\tnew_taxid_same_locus_tags" > out
    for (t in ot) { if (t in nt) continue
      s = sp(t)
      if ((t in M) && (M[t] in nt))     c = "A taxid merged by NCBI into one we have"
      else if (t in moved)              c = "B same locus tags, reassigned to another taxid"
      else if (s != "NA" && (s in nsp)) c = "C genome not in new set; species still present"
      else if (t in D)                  c = "E taxid deleted by NCBI"
      else                              c = "D genome not in new set; species absent from new"
      cat[c]++; rec[c] += ot[t]
      print t "\t" ot[t] "\t" substr(c, 1, 1) "\t" substr(c, 3) "\t" oname[t] "\t" ((t in moved) ? moved[t] : "-") > out
      line = sprintf("\n      %-9s %3d rec  %s", t, ot[t], oname[t]) ((t in moved) ? "  -> " moved[t] : "")
      if (c ~ /^[DE]/ || ++shown[c] <= 4) ex[c] = ex[c] line
    }
    n = asorti(cat, ks)
    for (i = 1; i <= n; i++) { c = ks[i]; printf "  %-52s taxids %4d  records %5d%s\n", c, cat[c], rec[c], ex[c] }
  }' "$T/merged.dmp" "$T/delnodes.dmp" "$T/nodes.dmp" "$W/old.tsv" "$W/new.tsv"
echo; echo "per-taxid table: $R/old_only_taxids.tsv"
rm -f "$W/old.tsv" "$W/new.tsv" && rmdir "$W"
