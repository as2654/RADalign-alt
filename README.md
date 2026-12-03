# RADalign-alt: updated RADlib databases (2026-12-02)

This repository builds an updated version of the **RADlib** reference databases used by RADSuite (RADalign / RADscopeDB). It is an alternative to the RADlib bundled with RADalign, with the same file names and header format, refreshed to the RefSeq reference genomes of 2 December 2026:

| Output | What it is | Size | md5 |
|---|---|---|---|
| `data/RADlib16S/RADlib16S.fa` | Every annotated 16S rRNA copy of every RefSeq **reference genome** (bacteria, then archaea, each sorted by organism name) | 69,074 records, 23,400 genomes, 23,398 taxids | `50000e4e59e0973409aca789cda3a4c6` |
| `data/RADlibVR/RADlibVR.fa` | V1–V9 cut out of each RADlib16S record (9 entries per record, V1…V9 in order) | 621,666 entries | `3a25f67f479916df3996323a4235c3e9` |
| `data/RADlib16S_headers_collapsed.txt` | RADscopeDB header table: one line per taxid, its locus tags comma-joined, with an 8-rank NCBI lineage | 23,398 lines | `341e30fb6d4d1bb828c2e5171b915bac` |

**What's different.** Genomes come straight from NCBI's FTP site (`assembly_summary.txt` plus each assembly's `rna_from_genomic` file, every file md5-verified) instead of the NCBI `datasets` tool, whose bulk downloads can be inconsistent. V regions are cut with the covariance model matched to each domain: archaeal for archaea, bacterial for bacteria. Every build step writes its own validation report. Compared with the bundled RADlib16S (58,347 records from 19,994 taxids), this version has 69,074 records from 23,398 taxids.

> **Manual edit (the only one in the build):** in `RADlib16S_headers_collapsed.txt` (and `RADlib16S_headers.txt`), the lineage for ***Pasteurella paradagmatis* (taxid 3435891)** was **added by hand**, not taken from NCBI Taxonomy. Details are in [Step 7](#step-7--radscopedb-header-table-06_radscope_headerssbatch).

---

## Contents
1. [Ground rules and software](#ground-rules-and-software)
2. [Folder layout](#folder-layout) and [what is in this repository](#what-is-in-this-repository)
3. [Rebuilding from scratch (command summary)](#rebuilding-from-scratch-command-summary)
4. [Step-by-step walkthrough](#step-by-step-walkthrough)
   - [Step 0: smoke test (`smoke-test/`)](#step-0--smoke-test-smoke-test)
   - [Step 1: assembly summaries (`00_fetch_summary.sh`)](#step-1--assembly-summaries-00_fetch_summarysh)
   - [Step 2: download rna_from_genomic (`01_fetch_sequences.sh`)](#step-2--download-rna_from_genomic-01_fetch_sequencessh)
   - [Step 3: build RADlib16S (`02_build_radlib16s.sbatch`)](#step-3--build-radlib16s-02_build_radlib16ssbatch)
   - [Step 4: covariance models (`03_fetch_cms.sh`)](#step-4--covariance-models-03_fetch_cmssh)
   - [Step 5: V regions with cmalign (`04_*`)](#step-5--v-regions-with-cmalign-04_)
   - [Step 6: finalize RADlibVR (`05_finalize_vr.sbatch`)](#step-6--finalize-radlibvr-05_finalize_vrsbatch)
   - [Step 7: RADscopeDB header table (`06_radscope_headers.sbatch`)](#step-7--radscopedb-header-table-06_radscope_headerssbatch)
5. [Validation scripts](#validation-scripts)
6. [Known quirks and decisions](#known-quirks-and-decisions)
7. [Differences from the original RADlib](#differences-from-the-original-radlib)
8. [Methods text](#methods-text)
9. [Provenance](#provenance)

---

## Ground rules and software

- **Cluster:** Rutgers Amarel. Analysis runs on compute nodes in the `main` partition (`sbatch`/`srun`). Downloads and `sbatch` submission run on the login node. Compute nodes on `main` have internet access, which steps 3 and 7 use for small downloads.
- **Downloads:** NCBI FTP (`assembly_summary.txt` plus per-assembly directories under `genomes/all/GCF/…`). NCBI `datasets` is **not** used. Every file is checked against NCBI's `md5checksums.txt`.
- **Conda env:** `/projects/f_wj183_1/apps/conda_envs/RADbuild` (built on the login node; channels conda-forge + bioconda, strict priority)
  - `infernal 1.1.5` (cmalign)
  - `taxonkit 0.20.0` (added for step 7)
  - Jobs call tools by absolute path (`…/RADbuild/bin/cmalign`) or put `…/RADbuild/bin` on `PATH`. Nothing calls `conda activate`.
- **Everything else:** bash, GNU awk/sort/coreutils, curl, and the system `python3` (3.9) run in isolated mode (`python3 -I`) with the **standard library only**.
- **Throttling:** Array jobs use at most 50 concurrent tasks (`%50`). Requests are minimal: 1 CPU and 1 GB per cmalign task.

## Folder layout

```
2026_RADlib/
├── README.md                     this file
├── smoke-test/                   step 0: does rna_from_genomic reproduce fna+gff extraction?
│   ├── 00_fetch_summary.sh  01_fetch_sequences.sh  02_compare_16s.py  02_compare_16s.sbatch
│   ├── assembly_summary_{archaea,bacteria}.txt  smoke_test_genomes_{archaea,bacteria}.csv
│   ├── anno-rna/  anno-fna/      downloaded test genomes
│   └── results/{archaea,bacteria}/per_genome.tsv, per_copy.tsv
└── data/                         the real build
    ├── 00_fetch_summary.sh       step 1
    ├── 01_fetch_sequences.sh     step 2
    ├── 02_build_radlib16s.sbatch step 3
    ├── 03_fetch_cms.sh           step 4
    ├── 04_submit_vr.sh  04_cmalign_vr.sbatch  04_resubmit_missing_vr.sh   step 5
    ├── 05_finalize_vr.sbatch     step 6
    ├── 06_radscope_headers.sbatch  06a_rad_taxonomy_headers.py  06b_collapse_taxid_headers.py
    ├── taxonomy_overrides.tsv    step 7 (manual lineage, see below)
    ├── assembly_summary_{archaea,bacteria}.txt  reference_genomes_{archaea,bacteria}.csv  summary_provenance.tsv
    ├── anno-rna/{archaea,bacteria}/   23,782 *_rna_from_genomic.fna.gz (unmodified, md5-verified)
    ├── models/                   covariance models + E. coli reference + V-region coordinates (+ SOURCES.tsv)
    ├── taxdump/                  NCBI taxdump 2026-12-02 (+ SOURCE.txt)
    ├── RADlib16S/                RADlib16S.fa + manifest, per-record table, origin check, build report
    ├── RADlibVR/                 RADlibVR.fa, vr/<group>/<LOCUS>.fa, qc/, pool/, vr_report.txt
    ├── RADlib16S_headers.txt  RADlib16S_headers_collapsed.txt
    ├── validation/               post-build comparisons with the original RADlib (+ results/)
    ├── logs/                     SLURM logs, download status tables
    └── (test / throwaway folders, deletable: RADlib16S_test_40/, RADlibVR_test/, RADlibVR_pooltest/, ori_check_tmp/)
```

## What is in this repository

The repository holds every script, the final databases, all reports, QC tables, logs and validation results. These are **not** committed (see `.gitignore`):

| Not committed | Why | How to get it back |
|---|---|---|
| `data/anno-rna/`, `smoke-test/anno-rna/`, `smoke-test/anno-fna/` | Raw downloaded genome files (≈800 MB) | `bash 00_fetch_summary.sh` then `bash 01_fetch_sequences.sh <group>`. NCBI changes over time, so a fresh download is a newer snapshot. |
| `data/RADlibVR/vr/`, `data/RADlibVR/work/` | Per-locus cmalign intermediates (69,074 small files), all concatenated into `RADlibVR.fa` | `bash 04_submit_vr.sh` |
| `data/RADlib16S_test_40/`, `data/RADlibVR_test/`, `data/RADlibVR_pooltest/`, `data/ori_check_tmp/` | Throwaway test outputs | Their scripts and commands are described below |
| `data/assembly_summary_bacteria.txt`, `smoke-test/assembly_summary_bacteria.txt` | Over GitHub's 100 MB limit | Committed gzipped as `*.txt.gz` (byte-identical after `gunzip -k`). Unzip before re-running step 3 or `validation/lost_species.sh`. |
| `data/taxdump/*.dmp` | Over 100 MB | Unpacked from the committed `data/taxdump/taxdump.tar.gz` by `06_radscope_headers.sbatch` |

GitHub warns about files over 50 MB but accepts them: `RADlib16S.fa` (84 MB), `RADlibVR.fa` (79 MB) and `taxdump.tar.gz` (77 MB) are committed as normal files.

## Rebuilding from scratch (command summary)

All commands run from `data/`. Run the `.sh` scripts on the **login node** and submit the `.sbatch` scripts with `sbatch`.

```bash
cd /projects/f_wj183_1/data/2026_RADlib/data
bash 00_fetch_summary.sh                      # step 1: assembly_summary snapshots + reference-genome CSVs
bash 01_fetch_sequences.sh archaea            # step 2: rna_from_genomic files (md5-verified)
bash 01_fetch_sequences.sh bacteria
sbatch 02_build_radlib16s.sbatch              # step 3: RADlib16S/RADlib16S.fa
bash 03_fetch_cms.sh                          # step 4: models/
bash 04_submit_vr.sh 500 50                   # step 5+6: cmalign arrays + finalize (afterany)
bash 04_resubmit_missing_vr.sh                # only if finalize reports missing/failed records
sbatch 06_radscope_headers.sbatch             # step 7: RADlib16S_headers_collapsed.txt
sbatch validation/run_validation.sbatch       # comparisons with the original RADlib
```

`06_radscope_headers.sbatch` expects `taxdump/taxdump.tar.gz` and `taxdump/taxdump.tar.gz.md5`, fetched on the login node:
```bash
mkdir -p taxdump
curl -fsS -o taxdump/taxdump.tar.gz     https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
curl -fsS -o taxdump/taxdump.tar.gz.md5 https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz.md5
```
NCBI updates these files constantly. A rebuild will therefore give somewhat different genome sets and names, but the same file formats.

---

## Step-by-step walkthrough

### Step 0 — smoke test (`smoke-test/`)

**Question:** do NCBI's per-assembly `*_rna_from_genomic.fna.gz` files contain exactly the 16S copies we would get by cutting them out of `genomic.fna` with `genomic.gff`, as RADLibCreator did? If they do, only that one small file is needed per genome.

| Script | Where | What it does |
|---|---|---|
| `00_fetch_summary.sh [GROUP] [N] [SEED] ["Organism prefix" …]` | login | Fetches `assembly_summary.txt` for the group and writes `smoke_test_genomes_<GROUP>.csv`: a seeded random sample of N reference genomes (default 25, seed 20261202) plus hand-picked organisms matched by name prefix (`pick=manual`). |
| `01_fetch_sequences.sh [GROUP]` | login | Downloads rna_from_genomic into `anno-rna/`, and genomic.fna + genomic.gff into `anno-fna/`. Each file is checked against the assembly's `md5checksums.txt`, with retries. |
| `02_compare_16s.py` (run by `02_compare_16s.sbatch [GROUP]`) | compute | Standard library only. Extracts 16S from fna + gff in two ways: "line", which reproduces RADLibCreator's `bedtools getfasta -s` per GFF line, and "feature", which joins multi-part features. Compares both with the rna_from_genomic 16S records on copy number, sequence identity (matched by locus tag and by coordinates), and the multiset of sequences. Writes `results/<group>/per_genome.tsv` and `per_copy.tsv`. |

**Result:** 25/25 random archaea and 28/28 bacteria (25 random plus the hand-picked *Staphylococcus aureus* NCTC 8325, *Streptococcus pneumoniae* and *Escherichia coli* O157:H7 Sakai) were **EXACT**. rna_from_genomic is positive-sense: copies on the minus strand are already reverse-complemented. The full build therefore downloads only rna_from_genomic.

### Step 1 — assembly summaries (`00_fetch_summary.sh`)

`bash 00_fetch_summary.sh [GROUP …]` (default: archaea bacteria). Login node.

- Fetches `genomes/refseq/<group>/assembly_summary.txt`. The snapshot is kept as `assembly_summary_<group>.txt`.
- Keeps rows with `refseq_category == "reference genome"`, `version_status == "latest"` and an FTP path.
- Writes `reference_genomes_<group>.csv`, with columns `accession,taxid,species_taxid,assembly_level,ftp_dir,rna_url,fna_url,gff_url,md5_url,organism_name`.
- Writes `summary_provenance.tsv`: fetch time, the server's Last-Modified, and row counts.

Snapshot used: **834 archaeal and 22,948 bacterial reference genomes** (summaries Last-Modified 2026-12-02 02:07 GMT).

### Step 2 — download rna_from_genomic (`01_fetch_sequences.sh`)

`bash 01_fetch_sequences.sh GROUP [JOBS]` (default 6 parallel downloads). Login node.

- Downloads `<prefix>_rna_from_genomic.fna.gz` for every reference genome into `anno-rna/<group>/`, **unmodified**.
- Checks each file against the assembly's `md5checksums.txt`.
- Options: `WITH_FNA_GFF=1` also fetches fna + gff; `ONLY_ACCESSIONS=file` restricts the run to listed accessions.
- Writes `logs/fetch_<group>_status.tsv` and exits non-zero unless every accession is complete. Re-runs skip files that already pass md5.

**Result:** all 23,782 files OK (≈723 MB).

### Step 3 — build RADlib16S (`02_build_radlib16s.sbatch`)

`sbatch 02_build_radlib16s.sbatch`. Pure bash + awk on `main`: 1 CPU, 8 GB.

- **Order.** Builds a manifest sorted by organism name, all bacteria first, then all archaea.
  - Names are cleaned first: `[` and `]` removed, whitespace runs collapsed.
  - Sorting is case-insensitive and ignores leading punctuation. Ties are broken by accession.
- **Records.** For each genome, in that order, writes every rna_from_genomic record with `gbkey=rRNA` and a product containing "16S", in file order, as:
  ```
  >LOCUS_TAG taxid=<assembly taxid> organism="<full organism name>"
  <sequence on one line, unmodified>
  ```
  This is the original RADlib header format. Names are never truncated.
- **Origin-spanning genes.** A record whose location is `join(…)`, or whose length differs from its coordinate span, triggers a check:
  - Its genome's fna + gff are downloaded into `ori_check_tmp/` (a throwaway folder).
  - The gene is re-extracted independently, wrapping across the origin of circular replicons.
  - The result must be identical to the record. Five random genomes go through the same check as positive controls.
- **Outputs (`RADlib16S/`):** `RADlib16S.fa`, `RADlib16S_manifest.tsv` (genome order), `RADlib16S_records.tsv` (one row per record: order, group, accession, id, taxid, seqid, strand, location, length, partial, join, span_ok), `ori_check.tsv`, `build_report.txt`.
- **Built-in validation (in `build_report.txt`):** malformed headers, duplicate ids, empty or non-IUPAC sequences, manifest order, group order, origin confirmations. The job fails on any problem.
- **Test mode:** `LIMIT_PER_GROUP=N` builds only the first N genomes per group (that is how `RADlib16S_test_40/` was made).

**Result:**
- 69,074 records.
  - Bacteria: 22,571 of 22,948 genomes have 16S, giving 67,592 records.
  - Archaea: 829 of 834 genomes have 16S, giving 1,482 records.
- 23,398 distinct taxids and names.
- 18,832 partial copies (`<`/`>` in the location); 16,491 records shorter than 1,000 bp.
- 0 join() records and 0 span mismatches: **no 16S gene in the current data spans an origin**.
- All 16 records from the 5 positive-control genomes were re-extracted identically. No real record needed confirmation.
- 382 genomes have no annotated 16S. They are listed in `build_report.txt` (e.g. *Staphylococcus coagulans* GCF_022557135.1).
- 11 records have unusual product names ("ribosomal RNA-16S" in *B. subtilis*, the *Coxiella* "Small Subunit Ribosomal RNA; ssuRNA; 16S ribosomal RNA") and are correctly included.

### Step 4 — covariance models (`03_fetch_cms.sh`)

`bash 03_fetch_cms.sh`. Login node. Fetches into `models/` the files the original RADlibVR used, from `AlessioMilanese/extract_regions_16s` at the commit RADLibCreator pins (`2cbcf8b5…`). Each file is checked against its git blob SHA-1 (recorded in `models/SOURCES.tsv`).
- `bacteria_model.cm` and `archaea_model.cm`: the RDP Infernal 1.1 training set (Cole et al. 2014), built with `cmbuild --hand --ere 0.85`; CLEN 1430 and 1445.
- `reference_sequence.fasta`: the *E. coli* K-12 16S that the region coordinates refer to.
- `variable_regions.tsv`: Yarza et al. 2014 V1–V9 in *E. coli* numbering (V1 69–99, V2 137–242, V3 433–497, V4 576–682, V5 822–879, V6 986–1043, V7 1117–1173, V8 1243–1294, V9 1435–1465).
- `RDP_README.txt`: RDP's recommendation to align with `cmalign -g --noprob`.

### Step 5 — V regions with cmalign (`04_*`)

**`04_submit_vr.sh [CHUNK] [MAX_CONCURRENT]`** (login node; defaults 500 and 50):
- Submits one array per group to `04_cmalign_vr.sbatch` (bacteria 136 tasks, archaea 3), then `05_finalize_vr.sbatch` with `--dependency=afterany` on both.
- Writes `RADlibVR/submission.tsv`.
- Refuses to run if `.done` markers from an earlier run exist.
- Everything runs under SLURM, so the workflow survives the submitting session ending.

**`04_cmalign_vr.sbatch`**: one array task is one slice of one group. Resources: 1 CPU, 1 GB, 30 min.
1. **Input:** the *E. coli* reference followed by the slice's records, named by locus tag.
2. **Alignment:** `cmalign -g --dnaout --noprob --outformat Pfam --informat fasta --cpu 0 --mxsize 512`.
   - **Archaea use `archaea_model.cm`; bacteria use `bacteria_model.cm`.**
   - `-g` is global alignment, as RDP recommends for these models.
   - Truncated alignment (cmalign's default) stays on, so partial copies align.
   - `--dnaout` writes T, not U.
   - `--cpu 0` runs serially; `--mxsize 512` keeps the job inside 1 GB.
3. **Fallback:** if the slice fails, each record is retried alone with `--mxsize 768` (`RETRY_MXSIZE`). Records that still fail go to `qc/<group>/<tag>.failed.tsv` with cmalign's error, or "killed: job memory too small".
4. **Region cutting:** region [s, e] is every alignment column after the column of *E. coli* residue s−1, up to and including the column of residue e (the same rule as `extract_regions`). Gaps (`-.~`) are removed and letters upper-cased.
5. **Output:** `RADlibVR/vr/<group>/<LOCUS_TAG>.fa`, nine entries per locus tag, with header `>LOCUS_TAG taxid=N organism="…" variable_region=K`.
   - A region the copy does not cover is written as an empty sequence line, as in the original.
   - One QC row per record goes to `qc/<group>/<tag>.tsv`: id, group, bit score, truncation, CM span, V1–V9 lengths, number of empty regions. The full cmalign score table goes to `<tag>.scores.txt`.
   - Each task checks its own accounting (in = written + failed) and touches `<tag>.done`.
6. **Optional env:**
   - `OUTROOT` (default `RADlibVR`).
   - `MXSIZE` / `RETRY_MXSIZE`.
   - `POOL`: a TSV `locus_tag<TAB>group` with a header. Task *i* takes the *i*-th slice of the pool's records instead of the *i*-th slice of the group, and its outputs are tagged `<poolname>_chunk_<i>`, so the original QC files stay untouched.

**`04_resubmit_missing_vr.sh [options]`** (login node) re-runs **only unfinished locus tags**.
- A locus tag is *finished* if its `vr/<group>/<id>.fa` exists, is non-empty, and has a QC row. The QC row is written only after the file is complete.
- The unfinished ones are written to `RADlibVR/pool/unfinished_<timestamp>.tsv`, with a reason: `no_vr_file`, `no_qc_row`, or `cmalign_failed`.
- The script submits a `POOL` array per group, then finalize. Each submission is logged in `RADlibVR/pool/resubmissions.tsv`.
- It refuses to run while any `radlib_vr*` array task is still queued or running.
- Options:
  - `-o OUTROOT`; `-c CHUNK` (default 50); `-t` throttle.
  - `-m` / `-r` `--mxsize` values, and `-M` memory (default 2 × max mxsize + 1 GB, because cmalign keeps several banded DP matrices).
  - `-T` time; `-x` exclude nodes; `-F` skip finalize; `-n` dry run; `-f` force.

**What happened in this build:**
- Bacteria array 64666870 (136 tasks) and archaea array 64666871 (3 tasks) ran on 2026-12-02 from 21:04.
- Tasks 39–49 died on node `halk0107` (a node fault) and were resubmitted with `--exclude=halk0107` as array 64667027.
- One record failed: **SSOG_RS19905** (*Streptomyces himastatinicus*). Its HMM bands needed about 1,013 MB, more than the 512 and 768 MB caps.
- `bash 04_resubmit_missing_vr.sh -m 1024 -r 1024 -x halk0107` re-ran just that record (pool `unfinished_20261202_212641.tsv`, job 64667171, 3 GB, peak 1.7 GB). The finalize run after it (job 64667172) exited 0.

### Step 6 — finalize RADlibVR (`05_finalize_vr.sbatch`)

Runs automatically after step 5 (or `sbatch --export=ALL,OUTROOT=RADlibVR 05_finalize_vr.sbatch`). 1 CPU, 2 GB. Completeness is judged **per locus tag**:
1. Every RADlib16S locus tag must have a non-empty per-locus file. Missing ones are listed in `missing_vr_files.txt`.
2. Assembles `RADlibVR/RADlibVR.fa` in RADlib16S order: bacteria by name, then archaea; V1…V9 within each record.
3. Compares **every header** with the expected header (the RADlib16S header + ` variable_region=1…9`, in order) and checks for exactly one sequence line per entry.
4. A failure counts only if it is still unresolved (listed in any `*.failed.tsv` and still without output).
5. Writes `RADlibVR/vr_report.txt`. QC rows are de-duplicated per locus tag, and the newest QC file wins, so a pool rerun supersedes the original chunk.
6. Exits 0 only if everything is complete and consistent.

**Final report:** 69,074 records → 621,666 entries (expected 621,666), 0 missing, 0 unresolved failures, 0 header differences.

| Group | Records | Negative bit score | Truncated alignment | ≥1 empty region |
|---|---|---|---|---|
| Bacteria | 67,592 | 10 | 18,710 | 17,984 |
| Archaea | 1,482 | 0 | 328 | 322 |

### Step 7 — RADscopeDB header table (`06_radscope_headers.sbatch`)

`sbatch 06_radscope_headers.sbatch`. 4 CPUs, 8 GB, about 5 s. RADscopeDB needs `RADlib16S_headers_collapsed.txt` to display entries.

1. **Taxdump.** Unpacks `taxdump/taxdump.tar.gz` (NCBI taxdump of 2026-12-02, md5-verified; see `taxdump/SOURCE.txt`).
2. **`06a_rad_taxonomy_headers.py`** (verbatim copy of `2026_RADscopeDB_setup/01_rad_taxonomy_headers.py`) → `RADlib16S_headers.txt`.
   - Takes every RADlib16S header and adds `taxonomy="d__…;k__…;p__…;c__…;o__…;f__…;g__…;s__…"`.
   - The lineage comes from `taxonkit reformat -I 1 -f "{d};{K};{p};{c};{o};{f};{g};{s}" -P --prefix-K k__`.
   - A rank NCBI does not assign is an **empty slot without a prefix** (e.g. `…;c__Negativicutes;;f__…`), as in the original file: 479 lineages here, 436 in the original.
3. **`06b_collapse_taxid_headers.py`** (verbatim copy of `2026_RADscopeDB_setup/02_collapse_taxid_headers.py`) → `RADlib16S_headers_collapsed.txt`.
   - Writes one line per taxid: `>TAG1,TAG2,… taxid=N organism="…" taxonomy="…"`.
   - Lines are in order of first appearance, and the rest of the header comes from the first record.
4. **Manual taxonomy overrides (`taxonomy_overrides.tsv`).** These are applied to both files after 06b, and **only** where the lineage came out blank (`""` or `;;;;;;;`). If NCBI later provides a lineage, NCBI's wins and the log says the override was not applied.
5. **Validation (in the job log):**
   - Every one of the 69,074 locus tags appears exactly once.
   - One line per distinct taxid (23,398).
   - Header grammar and lineage slot form are correct.
   - 0 blank lineages after overrides.
   - 06b printed no "same taxid, different header" warnings.
   - Lineages are compared with the original RADscopeDB file: 19,820 shared taxids, all identical.

> #### ⚠ Manually implanted lineage: *Pasteurella paradagmatis* (taxid 3435891)
> - **The record:** RefSeq's reference genome for *Pasteurella paradagmatis* (GCF_062099289.1) has one 16S copy, `ADCU2W_RS11225`. It carries taxid **3435891**, but that taxid is in `delnodes.dmp`, and neither the 2026-12-02 nor the 2026-11-30 taxdump has any node or name for it. `taxonkit` therefore returned no lineage, and 06a wrote `taxonomy=";;;;;;;"`.
>   - 06a's own "no lineage" check looks for `d__;k__;…`, so it does not catch taxonkit's bare `;;;;;;;`.
> - **The fill:** on 2026-12-02 the lineage was **reconstructed manually** and recorded in `data/taxonomy_overrides.tsv`:
>   ```
>   d__Bacteria;k__Pseudomonadati;p__Pseudomonadota;c__Gammaproteobacteria;o__Pasteurellales;f__Pasteurellaceae;g__Pasteurella;s__Pasteurella paradagmatis
>   ```
>   - Everything up to `g__Pasteurella` is the genus *Pasteurella* (taxid 745) lineage, identical in the file for all eight other *Pasteurella* species.
>   - The species slot uses the full binomial, like every other line, spelled as NCBI's `organism_name` spells it (*paradagmatis*, from "para-" + *P. dagmatis*).
> - **Status:** this is the only lineage in the file that does not come straight from NCBI Taxonomy. To drop it, delete its row from `taxonomy_overrides.tsv` and re-run step 7.

---

## Validation scripts

**Built into the build steps** (a failure stops the step or makes it exit non-zero):

| Step | Check |
|---|---|
| 1–2 | md5 of every downloaded file; `logs/fetch_<group>_status.tsv`; non-zero exit unless all are complete |
| 3 | `RADlib16S/build_report.txt`: headers, duplicates, alphabet, order, origin/span confirmations (`ori_check.tsv`) |
| 4 | git blob SHA-1 of every model file (`models/SOURCES.tsv`) |
| 5 | per-task accounting (records in = written + failed); failures listed with cmalign's error |
| 6 | `RADlibVR/vr_report.txt`: per-locus completeness, header-by-header diff against RADlib16S, line structure, unresolved failures, region statistics |
| 7 | job log: locus-tag coverage, one line per taxid, grammar, blank lineages, comparison with the original RADscopeDB file |

**Standalone validation and test scripts:**

| Script | What it checks | Result |
|---|---|---|
| `smoke-test/02_compare_16s.py` + `.sbatch` | rna_from_genomic vs fna+gff extraction (step 0) | 53/53 genomes exact |
| `data/ori_check_tmp/synthetic_test/run_test.sh` | The origin-spanning confirmation logic of step 3, on a synthetic 100 bp circular contig. Covers plus/minus strand, one-line wrap-around and two-part joins, plus one deliberately wrong copy. | A–D IDENTICAL; E SEQ_DIFF, as expected |
| `data/RADlibVR_test/checks/check.sh` | Memory and time for the longest records (2,667 nt bacterial, 2,213 nt archaeal); test-run regions vs the published RADlibVR; region-length summary | ≈160 MB peak; 689/693 region pairs identical. The 4 differences are V2–V4 of EDX97_RS11935, a 1,805 nt copy with an insert that global and local alignment place differently, and the V1 boundary of HNR37_RS11030 |
| `RADlibVR_pooltest/` (commands, below) | The `POOL` path and the original chunk path of `04_cmalign_vr.sbatch`, after the pool feature was added | 12/12 files byte-identical to the main run; the out-of-memory failure was recorded correctly |
| `data/validation/compare_headers.sh` | Header **format** of the new vs the original RADlib16S and RADlibVR: grammar, one line per sequence, brackets, spacing, region order; exact header comparison on shared locus tags | Same format; 98.8% of shared headers byte-identical; every difference is a content update (below) |
| `data/validation/compare_taxids.sh` | Taxid and species coverage vs the original; every taxid only in the original classified (A–E); writes `results/old_only_taxids.tsv` | 174 old-only taxids; 33 old species absent |
| `data/validation/lost_species.sh` | Why each absent species is gone, from the full RefSeq summary (needs `compare_taxids.sh` first) | 15 suppressed/removed; 10 with no reference genome; 9 whose reference genome has no annotated 16S |
| `data/validation/scan_n_runs.sh` | Records containing runs of N (scaffold gaps), joined with their QC rows; writes `results/nrun10.tsv`, `results/nrun10_qc.tsv` | 127 records with an N run ≥ 10 (46 with ≥ 100) |
| `data/validation/run_validation.sbatch` | Runs the four `validation/*.sh` scripts and saves each report to `validation/results/<script>.txt` | `sbatch validation/run_validation.sbatch` (≈20 s) |

The pool test was run like this (from `data/`, into a scratch output folder):
```bash
# pool of 6 bacterial + 2 archaeal records, CHUNK=2 -> 3 + 1 tasks; SSOG_RS19905 exercises the retry path
sbatch --array=0-2 --mem=3G --export=ALL,GROUP=bacteria,CHUNK=2,POOL=RADlibVR_pooltest/pool/testpool.tsv,OUTROOT=RADlibVR_pooltest,MXSIZE=512,RETRY_MXSIZE=2048 04_cmalign_vr.sbatch
sbatch --array=0   --mem=1G --export=ALL,GROUP=archaea,CHUNK=2,POOL=RADlibVR_pooltest/pool/testpool.tsv,OUTROOT=RADlibVR_pooltest 04_cmalign_vr.sbatch
sbatch --array=0   --mem=1G --export=ALL,GROUP=archaea,CHUNK=5,OUTROOT=RADlibVR_pooltest 04_cmalign_vr.sbatch    # original chunk mode
# then: cmp every RADlibVR_pooltest/vr/*/*.fa against RADlibVR/vr/*/ (identical)
```

---

## Known quirks and decisions

- **Partial 16S copies and missing V regions are kept on purpose.** RADscopeDB was built around the original database's quirks.
  - 18,832 records are partial copies.
  - In RADlibVR, a region a copy does not cover is an empty entry: 123,812 empty sequence lines, 1,918 of them archaeal.
- **Records with N gaps are kept (decision 2026-12-02).**
  - 127 records contain N runs of ≥ 10 (46 with runs of ≥ 100): scaffold gaps inside annotated 16S genes of draft assemblies.
  - cmalign absorbs the N block into a single V region. For example, BTO11_RS16545 has a 1,191 nt V6 and TCEL_RS14470 a 948 nt V7.
  - SSOG_RS19905 (a 902 nt N run) gets a low-score (19.5 bit), 5′-truncated alignment.
  - RADscopeDB can filter these when it serves subsets of the database. The list is in `validation/results/nrun10_qc.tsv`.
- **Reference genomes only, no fallback (decision 2026-12-02).** 33 species that were in the original RADlib are not in the rebuild, because NCBI has changed since the original build (see `validation/results/lost_species.txt`):
  - 15 have had their assembly suppressed or removed.
  - 10 no longer have any reference genome.
  - 9 have a reference genome with no annotated 16S.
- **No origin-spanning 16S genes exist in the current data.** The handling is in place and was tested on synthetic data.
- **Taxids are the assembly's taxid** (from `assembly_summary`, column 6), sometimes at strain level, as in the original. 23,398 distinct taxids, one per genome name.
- **Organism names** come from `assembly_summary`, with `[]` removed and whitespace collapsed. They can contain `:` and `( )`, e.g. `Escherichia coli O157:H7 str. Sakai` and `Rhodococcus (subgen. Prescottella) equi`. Parsers must read the quoted field, not split on `:`.
- **Sequence alphabet:** sequences are unmodified from NCBI, all upper case. 354 records contain N, and 178 contain other IUPAC ambiguity codes; both are kept.

## Differences from the original RADlib

The original was built by RADLibCreator: NCBI `datasets` downloads, then GFF + `bedtools getfasta` extraction, then `extract_regions_16s` for V regions.

| | Original | Rebuild |
|---|---|---|
| Genome source | NCBI `datasets` (lost data; e.g. *Shigella boydii* … *Tepidibacillus* missing) | RefSeq FTP; every file md5-verified |
| 16S extraction | GFF lines + `bedtools getfasta`, one sequence per GFF line (an origin-spanning gene would split) | NCBI's own `rna_from_genomic` (proved exact in step 0); origin spans detected and confirmed |
| Order | unordered | bacteria by name, then archaea by name |
| Headers | `>ID taxid=N organism="Name"`, with 12 broken names (e.g. `organism="Escherichia coli O157.1`, no closing quote), 30 empty or oddly spaced names, `[]` kept | same format; 0 malformed; `[]` removed; full names |
| V-region alignment | `extract_regions`: `cmalign --mxsize 4000 --outformat Pfam --cpu N` with **`bacteria_model.cm` for all genomes**, local mode (no `-g`), RNA output converted with `sed U→T`; failing genomes silently skipped (Nextflow `errorStrategy 'ignore'`) | `cmalign -g --dnaout --noprob`, **archaeal model for archaea, bacterial for bacteria**; every record accounted for; failures retried and resubmitted |
| Validation / provenance | none recorded | per-step reports, snapshot dates, checksums (this README) |

Header-level comparison (`validation/results/compare_headers.txt`):
- 56,887 locus tags appear in both RADlib16S versions, and 98.8% of their headers are byte-identical.
- The 687 that differ change only in content:
  - 435 NCBI renames, e.g. *Pseudonocardia* → *Actinospineispora*;
  - 181 names with `[]` removed;
  - 54 taxids reassigned, e.g. *Bordetella petrii* → *B. saccharivorans*;
  - 17 names that were empty or truncated in the original.
- 12,187 locus tags are new.
- 1,460 are gone, mostly because NCBI replaced or dropped the assembly.
- Taxids: 19,820 shared, 3,578 new, 174 only in the original (`validation/results/compare_taxids.txt`).

## Methods text

> 16S rRNA gene sequences were obtained from all RefSeq reference genomes (snapshot of 2 December 2026; 22,948 bacterial and 834 archaeal assemblies) using NCBI's per-assembly `rna_from_genomic` files, keeping every record annotated as 16S rRNA (69,074 sequences from 23,400 genomes). Variable regions V1–V9 (Yarza et al. 2014; *E. coli* K-12 numbering) were extracted by aligning each sequence together with the *E. coli* K-12 reference to the RDP Infernal 1.1 covariance models (Cole et al. 2014) with Infernal 1.1.5 `cmalign` in global mode (`-g`, truncated alignment enabled). **Archaeal sequences were aligned to the archaeal model and bacterial sequences to the bacterial model.** Each region was cut as the alignment columns spanning the corresponding *E. coli* reference positions, with gaps removed. Taxonomic lineages were assigned from the NCBI Taxonomy database (2 December 2026) with TaxonKit 0.20.0; one taxid absent from NCBI Taxonomy (*Pasteurella paradagmatis*, 3435891) was assigned its genus lineage manually.

## Provenance

| Item | Value |
|---|---|
| RefSeq assembly summaries | fetched 2026-12-02 18:02 EST; Last-Modified 2026-12-02 02:07 GMT (`data/summary_provenance.tsv`) |
| rna_from_genomic files | 23,782, md5-verified against NCBI `md5checksums.txt` |
| Covariance models | `AlessioMilanese/extract_regions_16s@2cbcf8b5ecbf7aa5c5e06fc5161e3957fbe50d42`; SHA-1 in `data/models/SOURCES.tsv` |
| NCBI taxdump | downloaded 2026-12-02; server Last-Modified 2026-12-03 02:29 GMT; md5 `79dfcab5a5ed362d85fe000fc2899fee` (`data/taxdump/SOURCE.txt`) |
| Software | Infernal 1.1.5, TaxonKit 0.20.0 (bioconda, env `RADbuild`); Python 3.9.21 (system, stdlib only); GNU bash/awk |
| Original RADlib for comparison | `/projects/f_wj183_1/work/Avi/2026_RADscopeDB_setup/` (RADlib16S.fa, RADlibVR.fa, RADlib16S_headers_collapsed.txt; read only) |
| SLURM jobs | RADlib16S build 64665849; VR arrays 64666870 / 64666871 (+ rerun 64667027, pool 64667171); finalize 64667172; RADscopeDB headers 64667423; validation 64667442 |
