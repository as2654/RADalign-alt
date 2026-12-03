#!/usr/bin/env bash
# scan_n_runs.sh -- RADlib16S records containing runs of N (scaffold gaps in draft
# assemblies), joined with their RADlibVR QC rows. cmalign absorbs an N block into a
# single V region, so these records can have inflated regions (e.g. a 1,191 nt V6).
# They are KEPT in RADlibVR (decision 2026-12-02); RADscopeDB can filter them at download.
# Outputs (validation/results/):
#   nrun10.tsv     locus_tag, length, longest N run          (records with an N run >= 10)
#   nrun10_qc.tsv  locus_tag, length, longest N run, bit score, truncation, cm span, V1..V9 lengths
#                  (QC row = newest per locus tag, as in 05_finalize_vr.sbatch)
# Read-only except validation/results/. Run from data/ on a compute node:
#   srun -p main -c1 --mem=2G -t 00:10:00 bash validation/scan_n_runs.sh
export LC_ALL=C
cd /projects/f_wj183_1/data/2026_RADlib/data
R=validation/results; mkdir -p "$R"
awk '/^>/ { id = substr($1, 2); next }
     { m = 0; s = $0; while (match(s, /N+/)) { if (RLENGTH > m) m = RLENGTH; s = substr(s, RSTART + RLENGTH) }
       if (m >= 10) print id "\t" length($0) "\t" m }' RADlib16S/RADlib16S.fa > "$R/nrun10.tsv"
awk -F'\t' 'NR == FNR { L[$1] = $2; M[$1] = $3; next }
            ($1 in L) && NF >= 16 { row[$1] = $1 "\t" L[$1] "\t" M[$1] "\t" $3 "\t" $4 "\t" $5 "-" $6 "\t" $7 "\t" $8 "\t" $9 "\t" $10 "\t" $11 "\t" $12 "\t" $13 "\t" $14 "\t" $15 }
            END { print "locus_tag\tlength\tmax_N_run\tbit_score\ttrunc\tcm_span\tV1\tV2\tV3\tV4\tV5\tV6\tV7\tV8\tV9"
                  for (k in row) print row[k] | "sort -t\"\t\" -k3,3nr" }' \
    "$R/nrun10.tsv" $(ls -1tr RADlibVR/qc/*/*chunk_[0-9][0-9][0-9][0-9][0-9].tsv) > "$R/nrun10_qc.tsv"
n_any=$(grep -v '^>' RADlib16S/RADlib16S.fa | grep -c N)
echo "records with any N:              $n_any"
echo "records with an N run >= 10:     $(wc -l < "$R/nrun10.tsv")"
echo "records with an N run >= 100:    $(awk -F'\t' '$3 >= 100' "$R/nrun10.tsv" | wc -l)"
echo "QC rows found for them:          $(( $(wc -l < "$R/nrun10_qc.tsv") - 1 ))"
echo "of those, with a V region > 300 nt: $(awk -F'\t' 'NR > 1 { for (i = 7; i <= 15; i++) if ($i > 300) { c++; break } } END { print c + 0 }' "$R/nrun10_qc.tsv")"
echo "records with other IUPAC ambiguity codes (not ACGTN): $(grep -v '^>' RADlib16S/RADlib16S.fa | grep -c '[^ACGTN]')"
echo; echo "top 15 by longest N run:"; head -16 "$R/nrun10_qc.tsv" | column -t
