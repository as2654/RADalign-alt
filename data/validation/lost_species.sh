#!/usr/bin/env bash
# lost_species.sh -- for each original-RADlib taxid whose species is absent from the
# rebuild (classes D/E in validation/results/old_only_taxids.tsv, from compare_taxids.sh),
# report why, from the full RefSeq assembly_summary_bacteria.txt snapshot:
#   - no RefSeq assembly under that taxid any more (suppressed/removed)
#   - RefSeq assemblies exist but none is a "reference genome" (the build uses reference genomes only)
#   - the current reference genome has no annotated 16S (listed in RADlib16S/build_report.txt)
# Read-only. Run from data/ after compare_taxids.sh:
#   srun -p main -c1 --mem=2G -t 00:10:00 bash validation/lost_species.sh
export LC_ALL=C
cd /projects/f_wj183_1/data/2026_RADlib/data
IN=validation/results/old_only_taxids.tsv
[[ -s "$IN" ]] || { echo "run validation/compare_taxids.sh first ($IN missing)" >&2; exit 1; }
L="$(awk -F'\t' 'NR > 1 && ($3 == "D" || $3 == "E") { printf "%s ", $1 }' "$IN")"
echo "old taxids whose species is absent from the rebuild: $(wc -w <<< "$L")"
awk -F'\t' -v L="$L" '
  BEGIN { n = split(L, a, " "); for (i = 1; i <= n; i++) W[a[i]] = 1 }
  FILENAME ~ /old_only_taxids.tsv$/ { name[$1] = $5; next }
  FILENAME ~ /records.tsv$/ { has16[$3] = 1; next }
  FILENAME ~ /reference_genomes/ { split($0, f, ","); ref[f[1]] = 1; next }
  /^#/ { next }
  { t = ($6 in W) ? $6 : (($7 in W) ? $7 : ""); if (t == "") next
    n_all[t]++
    if ($11 == "latest") n_latest[t]++
    if ($5 == "reference genome") { rg[t] = rg[t] " " $1 (($1 in has16) ? "(has 16S)" : "(no 16S annotated)") (($1 in ref) ? "" : "[not in our list]") }
    if ($11 == "latest" && !(t in ex)) ex[t] = $1 " " $12 }
  END { for (i = 1; i <= n; i++) { t = a[i]
          if (!(t in n_all)) st = "1 no RefSeq assembly under this taxid now (suppressed/removed)"
          else if (t in rg) st = "3 reference genome now:" rg[t]
          else st = sprintf("2 %d RefSeq assemblies (%d latest), none is a reference genome; e.g. %s", n_all[t], n_latest[t], ex[t])
          print t "\t" name[t] "\t" st } }' \
  "$IN" FS='\t' RADlib16S/RADlib16S_records.tsv FS=',' reference_genomes_bacteria.csv FS='\t' assembly_summary_bacteria.txt \
  | sort -t$'\t' -k3,3 -k2,2 | awk -F'\t' '{ c[substr($3, 1, 1)]++; printf "  %-9s %-45s %s\n", $1, $2, substr($3, 3) }
      END { printf "\nsummary: %d no RefSeq assembly | %d no reference genome | %d reference genome without annotated 16S\n", c[1], c[2], c[3] }'
