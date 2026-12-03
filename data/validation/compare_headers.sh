#!/usr/bin/env bash
# compare_headers.sh -- header FORMAT of the rebuilt RADlib16S.fa / RADlibVR.fa vs the
# original RADlib files (RADalign inst/extdata, local copies in 2026_RADscopeDB_setup).
#  1. structure + grammar of each file: >ID taxid=N organism="..." [variable_region=K],
#     one sequence line per entry, no CR, [] / odd spacing in names, V1..V9 order
#  2. exact header comparison for every locus tag (16S) / locus tag + region (VR) in both,
#     differences classified (taxid changed, [] removed, truncated name, other rename)
# Read-only. Run from data/ on a compute node (or via run_validation.sbatch):
#   srun -p main -c1 --mem=4G -t 00:20:00 bash validation/compare_headers.sh
set -uo pipefail
export LC_ALL=C
cd /projects/f_wj183_1/data/2026_RADlib/data
O=/projects/f_wj183_1/work/Avi/2026_RADscopeDB_setup   # original run (read only)

prof() {  # label vr file
  printf "%s: last byte = %s\n" "$1" "$(tail -c1 "$3" | od -An -c | tr -d ' ')"
  awk -v L="$1" -v VR="$2" '
  BEGIN { re = VR ? "^>[^ ]+ taxid=[0-9]+ organism=\"[^\"]*\" variable_region=[1-9]$" : "^>[^ ]+ taxid=[0-9]+ organism=\"[^\"]*\"$" }
  /\r/ { cr++ }
  /^>/ { if (h && sl != 1) { if (sl == 0) noseq++; else wrapped++ }
         h++; sl = 0
         if ($0 !~ re) { bad++; if (bad <= 5) badex[bad] = $0 }
         if ($0 ~ /[][]/) br++
         o = $0; sub(/.*organism="/, "", o); sub(/".*/, "", o); if (o ~ /  / || o ~ /^ | $/ || o == "") sp++
         if (h <= 2) ex[h] = $0
         if (VR) { r = $0; sub(/.*variable_region=/, "", r); id = $1; if (id != pid) { want = 1; pid = id }; if (r + 0 != want) order++; want++ }
         next }
  { sl++; if (length($0) > maxl) maxl = length($0); if (length($0) == 0) empty++
    s = $0; if (gsub(/[^ACGTN]/, "", s)) odd++; if ($0 ~ /[a-z]/) lower++ }
  END { if (sl != 1) { if (sl == 0) noseq++; else wrapped++ }
        printf "%s: headers %d | off-grammar %d | with [] %d | odd/empty name spacing %d | CR %d | entries with >1 seq line %d | with no seq line %d | empty seq lines %d | max seq line %d | lowercase seq lines %d | non-ACGTN seq lines %d", L, h, bad, br, sp, cr, wrapped, noseq, empty, maxl, lower, odd
        if (VR) printf " | region-order breaks %d", order
        print ""
        for (i = 1; i <= 2; i++) print "   e.g. " ex[i]
        for (i = 1; i <= bad && i <= 5; i++) print "   OFF " badex[i] }' "$3"
}
echo "== 1. structure and header grammar"
prof "old RADlib16S" 0 $O/RADlib16S.fa
prof "new RADlib16S" 0 RADlib16S/RADlib16S.fa
prof "old RADlibVR " 1 $O/RADlibVR.fa
prof "new RADlibVR " 1 RADlibVR/RADlibVR.fa

cmp_hdr() {  # label old new vr
  awk -v L="$1" -v VR="$4" '
  function key(h,   r) { k = substr(h, 2); sub(/ .*/, "", k); if (VR) { r = h; sub(/.*variable_region=/, "", r); k = k "|" r }; return k }
  function org(h) { sub(/.*organism="/, "", h); sub(/".*/, "", h); return h }
  function tax(h) { sub(/.* taxid=/, "", h); sub(/ .*/, "", h); return h }
  NR == FNR { if (/^>/) old[key($0)] = $0; next }
  /^>/ { k = key($0); if (!(k in old)) { onlynew++; next }
         n++; o = old[k]; seen[k] = 1
         if (o == $0) { same++; next }
         if (tax(o) != tax($0)) { c = "taxid differs" }
         else { a = org(o); b = org($0)
                if (a ~ /[][]/) c = "old name has [] (bracket removed in new)"
                else if (index(b, a) == 1) c = "old name is a truncated prefix of new"
                else c = "organism name differs otherwise" }
         cat[c]++; if (++shown[c] <= 3) exs[c] = exs[c] "\n      old " o "\n      new " $0 }
  END { for (k in old) if (!(k in seen)) onlyold++
        printf "%s: shared keys %d | identical %d (%.2f%%) | different %d | only in old %d | only in new %d\n", L, n, same, 100 * same / n, n - same, onlyold, onlynew
        for (c in cat) printf "   %-45s %d%s\n", c, cat[c], exs[c] }' "$2" "$3"
}
echo; echo "== 2. exact header comparison on shared locus tags"
cmp_hdr "RADlib16S" $O/RADlib16S.fa RADlib16S/RADlib16S.fa 0
cmp_hdr "RADlibVR " $O/RADlibVR.fa  RADlibVR/RADlibVR.fa  1
