# Changelog - PTATO 2.0.0

Changes compared with PTATO v2 (branch `main`, 2026-09-23). Newest first. Every entry says whether it changes
**results** (the calls PTATO reports), why, how it was checked, and the commit. Before/after comparisons on real data
use batch 02 (10 cells + 1 normal) unless stated otherwise; reported numbers are aggregate (no sample names).
Design notes and the full reasoning behind the decisions: `docs/PTATO_2.0.0_PLAN.md`.

How to keep this file: add an entry with every change that is merged; say "Results: unchanged" when that is so.

## [Unreleased] - 2.0.0-dev

### Fix: sample names of digits only, e.g. batch 10 (2026-12-15)
- nf-schema reads a samplesheet value of digits only as a number, so the VCF row of batch `10` (= run_id) failed
  validation: "Value is [integer] but should be [string]". `01`-`09` passed (a leading zero keeps it text). The schema
  now accepts both, and `workflows/PTATO.nf` turns the name back into text as written.
- Results: unchanged. Checked: stub runs with run_id `10` (failed before the fix) and `01`, the test profile, and
  `tests/run_id_check.config`. New `tests/numeric_run_id.config`.

### Fix: signature_set from run.config was ignored (2026-12-13)
- `signature_set` set in run.config did not reach Dioscuri and the PostQC: the closures `params.signature_names` /
  `params.signature_floor` read `params.signature_set` themselves, and a closure stored in params sees params as they
  were before run.config (the default, `blood`). Only a command-line `--signature_set` worked. They now take the set
  as an argument. Found in PFLG batch 01 on GCP (brain in run.config, blood used: report only, calls unaffected).
- New `tests/config/test_signature_set.sh`: the set comes from a run.config file and the Dioscuri / PostQC arguments
  are checked (fails on the previous code).

### CNV on by default; run template trimmed (2026-12-12)
- `run.CNV` defaults to `true` (nextflow.config and the run template): Dioscuri gets the copy-number / LOH regions it
  needs without a setting. `false` turns it off as before (Dioscuri then warns that it runs without them).
- Run template: the commented `shapeit5_sif` / `gatk4_sif` lines are gone (the hpc profiles set `shapeit5_sif`; GATK
  comes from Seqera Wave). Both parameters still exist in containers.config.
- New `publish_cobalt` (default `false`): COBALT's files (read-count ratios, ~110 MB a cell, 1.1 GB for 10 cells) are
  no longer copied to cnv/<cell>/; the CNV caller reads them inside the run. Published with `publish_cobalt = true`
  or `publish_intermediate = true` (needed to re-run bin/ptato_cnv.py outside the pipeline).
- Signature floor per tissue: `[Signatures] blood_floor` / `brain_floor` (both 0.04), picked with `signature_set`
  (a set without one, or a list: no floor line); replaces `[Dioscuri] signature_floor` (still read from an older
  thresholds file). brain provisional, from PFLG batch 01 (shared candidates, brain set: 0.039 pooled).
- `[Dioscuri] signature_floor` 0.17 -> 0.04: re-measured with the new blood set on PQD6 (all candidate SNVs shared
  within the related lineage, 8 cells, Dioscuri's refit: 0.043 pooled, 0.03-0.06 per cell; the old set gives 0.11).
- tools/compare_outputs.py skips a work/ folder inside the out_dir.
- PQD6 A (`germline_filter = 'snpsift'`) vs B (bcftools), HPC: the germline VCF has the same records (QUAL written
  50.0 vs 50). SHAPEIT (1 thread, fixed seed) phased 5 of 22 chromosomes differently between the runs, and everything
  downstream of phasing differs slightly (PASS counts by 1-30 a cell): run-to-run variation, not the germline step.
- tests/tools/test_germline_hets.sh: mktemp template with 6 X and a /tmp fallback, for the BusyBox bcftools image and
  a host TMPDIR that the container does not see.

### Generalising beyond blood: CNV sex, focal amplifications, signature sets (2026-12-12)
Found in the first non-blood batch (PFLG, DMG brain cells: 9 tumour cells + 1 non-tumour).
- **CNV sex from the normal** (`bin/ptato_cnv.py` 0.3.1). The sex comes from the normal's X het-site density alone
  (normal filters only, not the cell's coverage), so all cells of a donor get the same sex. The cell's X depth no
  longer plays a part: before, a male cell with a gained X (PFLG GL56, X at 1.9 copies) became `unknown` and its X / Y
  were left out. Now male, with the X gain called (136 Mb). `unknown` remains for a ratio between the limits, too few
  sites, no X depth, or fewer than 100 X records in the site input (an autosome-only input).
- **Focal amplifications need confirmation** (`bin/ptato_cnv_batch.py`; new column `call` in `cnv_focal.tsv`): at
  least `--focal-min-cells` (2) passing cells, or in fewer cells an amplification target at `--focal-target-keep`
  (3) copies above the local level (extrachromosomal amplifications such as PDGFRA / MYCN can differ between cells).
  Others are `unconfirmed`: kept in `cnv_focal.tsv` but not in the QC column, plots or log. PFLG: all 5 calls (single
  cells, no target, one in the GTF2I segmental duplication) become unconfirmed.
- **Signature sets per tissue** (`params.signature_set` = `blood` (default) / `brain` / `generic`, or a list;
  `thresholds.ini [Signatures]`, replaces `[Dioscuri] signature_check`). Used by the Dioscuri QC signature check and
  the PostQC refit; report only, no call changes. Sets with input from a DMG colleague, checked on pooled shared,
  private and not-PASS spectra of PQD6 and PFLG:
  blood = SBS1, SBSblood, SBS5, SBS40, SBS19, SBS18, SBS9, SBS17a/b, SBS86, SBS87 (PQD6: shared SNVs 2% artefact share,
  8% with the old set; private / not-PASS unchanged); brain = SBS1, SBS5, SBS8, SBS18, SBS39, SBS40,
  Temozolomide_Kucab; generic = SBS1, SBS5, SBS40, SBS18. SBS37 out of all sets; SBS11 (cosine 0.80 to the PTA
  signature) and SBS2 / SBS13 (5% of the PQD6 artefact profile) only by list. Invalid names stop the run at the start.
- **Temozolomide signature** (`Temozolomide_Kucab`): Kucab et al. 2019 (Cell), human iPSCs, sample MSM0.11 at 200 uM,
  from the authors' repository (xqzou/Cell_MutagenSig; local copy ~/PTATO/resources/signatures); rebuilt from the
  subclone counts minus 35 control subclones (cosine 0.999), second sample MSM0.75 cosine 0.97. 85% T>C, unlike SBS11.
  PFLG (DMG, treated): it explains 52% of the private PASS SNVs; their refit cosine goes from 0.64 to 0.98, and the T>C
  that was counted as artefact (or taken by SBS5 / SBS54) is treatment. Per-cell fits 0.91-0.99; private artefact
  share 11-38%, shared 0-6%.
- **Signatures file in the pipeline**: `assets/signatures/ptato_signatures.tsv` (the Dioscuri file + COSMIC v3.2 GRCh38
  SBS2, SBS8, SBS11, SBS13, SBS19, SBS39, SBS40, SBS54, SBS57 + Temozolomide_Kucab; the existing columns checked equal
  to COSMIC v3.2) is the default `dioscuri_signatures`: no resource upload needed.
- **PostQC** (`bin/ptato_postqc.py` 0.2.0): candidate artefact signatures SBS54 / SBS57 (`[Signatures]
  extra_artefacts`) added to the artefact signature in turn: combined share in the shared / private table and
  `artefact_share_all_with_*` columns. Refit cosine per share (`artefact_fit_cosine_*`); shares with a cosine below 0.9
  are hatched and listed. PFLG with the brain set: no hatched shares; SBS54 / SBS57 add 0-3%.
- Tests: male cell with a gained X; focal call in one cell with / without a target; extra artefact signatures.

### Germline het selection in one bcftools pass, inside the annotation step (2026-12-12)
- **`bin/germline_hets.sh`** selects the germline het SNVs (biallelic SNVs; known population SNP het in the normal, or
  normal VAF > 0.3, het in the normal and a variant genotype in all samples but one) in one `bcftools view`, bgzipped
  and indexed. **ANNOTATE_BATCH_VCF** (the default annotation path) now writes this VCF in its own task, so the three
  tasks GERMLINE_BIALLELIC_SNVS -> SnpSift -> bgzip/tabix (~10 min on Google Batch, most of it VM start-up, on the
  critical path) are gone. Without that step (`annotate_single_pass = false`, or nothing to annotate) a single
  `GERMLINE_HETS` task does it. `germline_filter = 'snpsift'` keeps the old three steps.
- Same records as the SnpSift filter. Two SnpSift semantics are kept on purpose: half-missing genotypes (`./1`,
  `0/.`, ...) count as het (SnpSift's `isHet()`), and half-missing genotypes with an ALT allele count as variant
  (`countVariant()`). Text differences only: SnpSift wrote QUAL as a decimal (`50.0`) and added three header lines.
- Results: unchanged. Checked against SnpSift 4.3.1t (the pipeline's version) on synthetic VCFs with every genotype /
  AD edge case (half-missing, haploid, missing / short / zero AD, VAF at 0.3, GNOMAD_COMMON 1 / 0 / absent / no
  header, variant counts at the threshold, two normals, a normal in a middle column, mode `all`): 6 sets, ~90,000
  biallelic SNVs, identical records. Kept as `tests/tools/test_germline_hets.sh`. Stub test 59 -> 56 tasks; same
  published files with all three settings. To do: the same comparison on a real batch (HPC).

### Fewer tasks and smaller memory requests for Google Batch (2026-12-11)
The first cloud run (3 cells + normal, `-profile gcp`) took 1 h 28 min for 239 tasks: every task waited ~2 min for
its VM (8.2 h in all against 7.4 h of task run time), and about 25 steps run one after the other. Tasks: 53 per cell
+ 80 per batch -> 13 per cell + 57 per batch (3 cells: 239 -> 96; 10 cells: ~610 -> ~190; stub test 102 -> 59). The
chain of dependent steps loses ~4 links (~8 min); most of the gain is in VM starts, i.e. cost.
- **bgzip + tabix in the step that writes the VCF** (new `bin/bgzip_tabix.py`, pysam, in the SMuRF and Dioscuri
  images; `bin/bgzip_tabix.R`, Rsamtools, in the ptato_r image): smurf (per-cell VCFs), dioscuri, excludeIndels,
  test_snv_rf, ptatoFilter, ptatoIndelFilter, PTATO_CLONAL_RESCUE, PTATO_DONOR_VCF; SHAPEIT5_VCF indexes with
  `bcftools index --tbi`. Nine `*_bgziptabix` tasks per cell and the tabix task per chromosome are gone. SnpSift and
  intersectPTATO keep theirs (no htslib in their images); SHAPEIT4 keeps its tabix step.
- **Genomic features in one task per cell** (`contextFeatures`, replaces sort, closest, groupby1/2, intersect,
  intersectAll, groupbyAll): same commands and arguments (now in the module script, no longer in modules.config).
  The order of the feature names in the output is fixed (intersect features, then closest features, each by file
  name), where it used to follow task completion.
- **Allelic-balance tables in one task per cell** (`createABtable`, all chromosomes, 4 at a time, merged in the same
  task; was 22 tasks per cell + mergeABtable). Same per-chromosome command and merge order. A chromosome killed for
  memory fails the task with 137, so the memory retry still applies.
- **Memory**: smurf 30 -> 23.5 GB (SMuRF 5.0.0 peak 12.2 GB, 12 cells); CountBamLinesApplication 4 CPU / 30 ->
  15.5 GB (peak 10.1 GB; Java heap 11 GB); dioscuri 7 -> 3.5 GB (peak 1.3 GB); ANNOTATE_BATCH_VCF 2 CPU / 3.5 GB;
  GERMLINE_BIALLELIC_SNVS, SnpSift, PTATO_CLONAL_RESCUE, PTATO_DONOR_VCF, PTATO_SUMMARY, DIOSCURI_BATCH_REPORT
  2 CPU / 7 GB -> 1 CPU / 3.5 GB (peaks <= 0.4 GB). Peaks from the GCP run (3 cells) and the PQD6 HPC run (12 cells):
  they hardly grow with the number of cells. An out-of-memory failure doubles the memory as before.
- Published files: same names and folders. The compressed bytes can differ (another htslib), the content does not.
- Results: unchanged. Checked: `bgzip_tabix.py` / `.R` give the same decompressed content and region queries as
  bgzip + tabix (a PQD6 SMuRF VCF and a header-only VCF); `contextFeatures` on a PQD6 cell gives the published
  sorted BED byte for byte and the same feature values for all 2,149 SNVs (`get_feature_table()` names the columns
  from the row itself); createABtable with a stand-in ABscript.R merges in the old order and exits 137 when a
  chromosome is killed; stub test 59 tasks, the same published files as before (also with `--clonal_rescue false`).
- Fix (2026-12-12, after the first 10-cell GCP run failed): createABtable passed `phased/phased/<vcf>` to
  ABscript.R - a staged input's name already holds its stage folder. Now the staged path itself. The local check had
  missed it because its stand-in ABscript.R never opened the file; it now fails on a missing or mismatched input.

### Fixes from the ultrareview of the pipeline (2026-12-11)
All ten findings of the review of the Nextflow code, configs and Python scripts (`rv4-ptato-pipeline`).
- **SnpSift: the normal's column by exact name** (`modules/local/ShortVariants/SnpSift`). The column was found by
  substring: with a cell whose name contains the normal's (normal `D1`, cell `D1C1` before it) the cell was taken as
  the normal, and the germline het set (SHAPEIT, AB tables, Dioscuri gHets, CNV BAF) came from it. Now an exact match
  on the `#CHROM` fields; a normal missing from the VCF, or present twice, stops the task.
- **PostQC germline indel recovery** was always 0 sites / NaN: PostQC read the germline path's VCF, which holds only
  biallelic SNVs (`germline_biallelic_snvs`). It now reads the annotated batch VCF. SNV recovery unchanged (same
  biallelic SNV records).
- **Multi-sample SMuRF VCF not published** when `run_id` was set in run.config (the publish pattern was filled in
  before run.config was read): now chosen inside `saveAs`.
- **`resource_dir` in run.config** had no effect (the resource paths are built before run.config is read). The run
  now stops at start-up with how to set it (`--resource_dir` or a profile); the template says so.
- **Samplesheet `file_type`**: only `bam` and `vcf` are accepted (schema); other types (cram, fastq, ...) were
  accepted and their rows silently dropped. `checkSamplesheet` checks it too.
- **One-cell batches**: intersectPTATO (and intersectAll) build their `-b` list from `[ x ].flatten()`, as the other
  batch modules.
- **PostQC file matching**: a cell's files are matched on the exact stem (`<sample>.`, `<cell>.`, `<run>.<cell>.`);
  cell `B` got the files of cell `A_B` before.
- **Cloud disk for Picard**: the disk selectors use the aliases the processes run under (`ALIGN_SUMMARY_METRICS`,
  `COLLECT_WGSMETRICS`); the BAM-size disk never applied before.
- **Bounded retries** (`base.config`): exit 139 (segfault) no longer counts as out of memory (memory was doubled up to
  800 GB on every retry). Retries per task and kind of failure: memory / time / disk escalations `max_escalations` (4),
  other signal exits `max_same_retries` (2), Google Batch infrastructure codes `max_infra_retries` (6); was up to 10
  for every signal. Checked with a local test process: 139 and 134 now 3 attempts, 137 5 attempts (all were 11).
- **Grouped inputs sorted** (`subworkflows/grouping.nf`, `sortedGroup`): SMuRF BAMs, AB tables, feature beds, the
  intersect / summary / donor-VCF inputs, ResolveOME tables and the PreQC metrics are sorted by sample or file name, so
  `-resume` finds the tasks again (their order followed task completion).
- Results: unchanged for calls, except with colliding sample names (SnpSift); the merged AB table rows are now in file
  name order. PostQC: germline indel recovery now reported. Checked: Python tests (`test_postqc.py` new suffix-name
  case), stub runs (102 tasks; `-resume` all 102 cached), new `tests/run_id_check.config` (fails on the old config),
  SnpSift script with a stand-in SnpSift (`D1C1` before `D1`: column 1, was 0).

### Dioscuri 1.1.2: fixes from the ultrareview (2026-12-11)
- Image and module switched from 1.1.1 to 1.1.2 (module folder `Dioscuri/1.1.2`, label `dioscuri_1_1_2`). Details:
  Dioscuri `CHANGELOG.md`. Dioscuri now stops when a BAM or VCF has no index, or when the somatic VCF already holds
  Dioscuri FORMAT fields: PTATO stages the `.bai` / `.tbi` files and the SMuRF VCF has no such fields, so neither stop
  applies. The batch report gets the NOISE / MODEL flag fixes; the QC tables two new columns
  (`noise_model_requested`, `artefact_model_enabled`).
- **Needs the `dioscuri:1.1.2` image** (also runs the CNV and PostQC steps).
- Results: unchanged, except indel classes in cells without an artefact model (now from the DS thresholds, were NA).

### SMuRF 5.0.0 (2026-12-11)
- `containers.smurf` = `smurf:5.0.0`: the code of 5.0.0-rc2 with the version set to v5.0.0 (VCF header
  `##SMuRFVersion=v5.0.0`). **Needs the `smurf:5.0.0` image** (HPC and Artifact Registry).
- Results: unchanged from 5.0.0-rc2.

### CNV calls on X and Y (ptato_cnv 0.3.0, 2026-12-11)
- X and Y were left out of the CNV calls (the model assumed two copies, the PTA panel of normals is male). Now per
  donor, new parameter `cnv_sex` (default `auto`; `female` / `male` set it; `none` = autosomes only, as before):
  - sex from the normal: het sites per Mb on X outside the PARs relative to the autosomes (female >= 0.3, about 0.6
    seen; male <= 0.1 and the cell's X depth below 1.5 copies). Anything else, or no X data: unknown, X / Y left out with
    a warning. Column `sex` (and `x_het_ratio`, `x_depth_cn`, `y_depth_cn`, `sexchrom_*_mb`) in the QC tables.
  - female: X modelled like an autosome (depth and BAF, cnLOH possible); Y left out. X is not phased (SHAPEIT runs on
    the autosomes), so X uses the unphased BAF.
  - male: X and Y depth only, one copy expected; runs of 0 copies are losses (e.g. loss of Y), of 2 or more gains, at
    least 5 Mb (`--min-haploid-mb`). No cnLOH can be seen. Rows have `loh = yes` (one haplotype), so Dioscuri marks
    the candidates there (DSR); normal male X / Y gives no rows, as before.
  - The pseudo-autosomal regions are left out. The panel's X / Y counts are doubled (male panel), as v1's `/2`.
- Levels, noise and cell QC still come from the autosomes only; the batch noise metrics too. The share of genome altered
  (`pct_*`) now includes X / Y. Karyograms have a row for X and Y (dotted line at the expected copy number); focal
  amplifications on male X / Y use one copy as baseline.
- Results: autosomal calls unchanged (checked on the 14 v1 cells of the 12-cell batch's donor, v1 depth + BAF input,
  and two of them from COBALT + panel: identical autosomal tables, filtered tables, focal loci and noise metrics). All 14
  cells get the same sex, consistent with their X depth; their X calls are short (none >= 10 Mb). The other sex was
  checked on synthetic cells only (no false calls; loss of Y and a 30 Mb X gain found): **needs a batch of a donor of
  the other sex before trusting those X / Y calls**. 5 new synthetic tests (`tests/tools/test_cnv_caller.py`, 25 pass);
  stub run 102 tasks.

### Dioscuri 1.1.1: bug fixes (2026-12-10)
- Image and module switched from 1.1.0 to 1.1.1 (single-number AD, CNV-table checks, multi-allelic somatic records,
  low-quality inserted bases and adjacent insertion + deletion, warning for signatures without a reference). Details:
  Dioscuri `CHANGELOG.md`. No options, outputs or VCF fields changed.
- **Needs the `dioscuri:1.1.1` image** (also runs the CNV and PostQC steps).
- Results: unchanged for biallelic records except some indel candidates (Dioscuri changelog).

### Documentation (2026-12-10)
- `docs/PTATO_SNV_VCF_fields.pdf`: fields and flags of the complete SNV VCF (`docs/make_vcf_fields_pdf.py`).

### PostQC report: readability changes (2026-12-10)
- Square heatmaps; cluster boundaries on the cutoff cosine heatmap; the cluster panel also shows the range of the noisy
  repeats, the noise-free cluster 3 mean and the linked-read cutoff; legends name the cutoff line.
- Overview table: gHet-linked share of PASS SNVs, clonal rescue count, germline het indel recovery, footnotes on what is
  and is not corrected for callability. `.txt`: `rescued` / `removed` renamed `dioscuri_rescued` / `dioscuri_removed`.
- Spectrum titles give the cosine to PASS, Not PASS and the PTA artefact signature.

### Clonal rescue of SNVs confirmed in other cells of the batch (2026-12-10)
- New step `PTATO_CLONAL_RESCUE` (`bin/ptato_clonal_rescue.py`), run config `clonal_rescue` (default true), settings in thresholds.ini `[PTATO] clonal_rescue_*`. A SNV
  that is PASS in >= 2 cells is marked `INFO/PTATO_CLONAL_RESCUE` (+ `PTATO_RESCUE_ANCHORS`) in every other cell with >= 2
  variant reads whose only problem is PTAprob above the cutoff, LowGQ or LowCov. Never: Dioscuri contradicted, known, fail flag.
- Only the complete VCFs (`<cell>.snvs.ptato.vcf.gz`) change: cells that were no candidate get the record added
  (`PTATO_STATUS=Not_a_candidate_<filter>`). Filtered VCFs, summary and donor VCF are unchanged; the PostQC report counts the rescued calls. New
  `ptato/snvs/<run>.clonal_rescue.tsv`. Select calls by `PTATO_STATUS` (not FILTER): rescued = the flag, lower confidence.
- Evidence (12-cell batch, offline): ~3,250 calls (~+9%), cell tree suggests < 1% false; with one anchor ~11%, not used.
- Checked: `tests/clonal_rescue/check.py` (synthetic), stub run with the step on and off. Not yet run on real data.

### COBALT: no JVM performance file (2026-12-10)
- `CountBamLinesApplication` runs Java with `-XX:-UsePerfData`. Some first attempts crashed within milliseconds (exit 139,
  SIGBUS in libc during JVM start, on different nodes). The crash is Java zeroing a new 32 KB mapping, the size of its
  memory-mapped hsperfdata file: most likely the node's temporary folder was full (inferred from the crash registers). The option only switches off JVM statistics. Results: unchanged.

### COBALT starts on 4 CPUs; SHAPEIT5 CPUs follow `shapeit_threads` (2026-12-09)
- `CountBamLinesApplication`: one ladder step up (4 CPU / 30 GB; was 2 CPU / 14.5 GB). On the 12-cell batch: 2 CPU 38-68 min, 4 CPU 24 min (retries), peak 10 GB.
  The exit-139 failures seen on the first attempt are unrelated (the process died within milliseconds). Results: unchanged.
- `shapeit5`: `cpus` = `params.shapeit_threads` (was fixed 1). Default stays 1 (reproducible); more threads are faster but not bit-reproducible: to be tested before changing the default.

### BAM QC report: whole-library row of the alignment summary (2026-12-09)
- `bin/PTA_QC_report.R` read the first data row of Picard's alignment summary (FIRST_OF_PAIR, read 1 only: half of the
  reads) for the read counts and error rates. It now takes the `PAIR` row (`UNPAIRED` for single-end data) and stops if
  that does not give exactly one row. Fix taken from the corrected script found in ASAP-side QC work (audit/BAM_QC).
  Results: only the QC report changes (read counts ~2x); no calls change. Not run on real data here.

### One-pass annotation (gnomAD + exclude lists), now the default (2026-12-09)
- Checked on the 12-cell run (6,380,271 records): records and header identical to the two steps (`tools/compare_annotation.sh`);
  the annotation took 27 min instead of about 1 h, the run 1 h 37 min instead of 2 h 37 min. Switch back with `annotate_single_pass = false`.
- `params.annotate_single_pass` (default true): `ANNOTATE_BATCH_VCF` builds both key tables from the sites in parallel and
  writes the gnomAD marker and the exclude-list flags in one pass over the genotypes (`bin/annotate_batch_vcf.sh`, with
  `bin/gnomad_keys.sh`; `KEYS_ONLY` mode in `annotate_exclude_lists.sh`). Expected: same output as the two steps
  (`tests/annotate_batch/check.sh` on synthetic data: identical; `tools/compare_annotation.sh` for real data), less time.
- Switches in `run-template.config` (advanced section): `annotate_single_pass`, and the new `indel_exclude_lists` (default true; false = the Middelkamp / CriticalMass
  flags are not set, so no indel is excluded by them). With `gnomad_annotation` and `gatk_pon_annotation` each part of the annotation can be left out; with all off no step runs.
- `annotate_exclude_lists.sh`: bcftools threads for its output (THREADS), as the gnomAD step.
- Timestamps per stage in `.command.err`. Results: unchanged (checked on synthetic data only).
- Key tables from a sites-only copy: `annotate_batch_vcf.sh` writes `sites.bcf` (no genotypes) once and both key steps read that,
  not the full genotype VCF several times (first 12-cell measurement: keys 20 of 27 min). Expected: same output; speed-up not yet measured.

### PreQC off by default (2026-12-09)
- `run.PreQC = false` (default and in `run-template.config`): ASAP runs the same Picard BAM metrics. Set `PreQC = true` to
  run them in PTATO (`qc/pre/`, QC report). On the 5 Dec batch they were 21 of 44 task hours (not on the critical path).
- Results: unchanged for the calls; `qc/pre/` is no longer in the output unless switched on.

### Output folder is out_dir; versions in VCF headers (2026-12-09)
- Results are published directly in `<out_dir>/` (`qc/`, `ptato/`, `cnv/`, ...), as in ASAP: the `<run_id>` (donor) folder is
  gone, and so is `params.donor_id`. `log/` and `work/` were already in `<out_dir>/`. Consumers (ASAP's re-genotyping
  script, comparison tools) read `<out_dir>/ptato/snvs/<cell>/...`. File names still start with `<run_id>.`.
- `##PTATO_version=<version>` in the filtered SNV and indel VCFs and in the donor VCF (every task gets the env variable
  `PTATO_VERSION`, set in `nextflow.config`: keep it equal to `manifest.version`). SMuRF writes `##SMuRFVersion` itself
  (SMuRF >= 5.0.0; it was missing before, only `##SMuRFCmd`), which the final VCFs inherit.
- Results: unchanged (paths and header lines only).

### SMuRF 5.0.0-rc1: cell counts from GATK's AD (2026-12-09)
- `[SMuRF] cell_counts_snv / cell_counts_indel = AD` (default): the cells' ALT/REF reads (CAD, VAF) come from FORMAT/AD
  instead of a BAM recount; the normal is still counted in the BAM. An SNV cell with exactly `min_alt_reads` reads is
  counted in the BAM by fragments; an indel cell then is no carrier. New FORMAT/CS (AD or BAM). `BAM` gives the 4.x counts.
- SMuRF step 20x faster on the 5 Dec batch (about 10 min instead of 3 h 24 min).
- Testing: two runs, indel cell GQ 99 (`assets/thresholds.ini`) and 20 (a copy with `indel_gq_heterozygous = 20` and `indel_gq_homozygous = 10`, as in the SMuRF test run).
- **Needs the `smurf:5.0.0-rc2` image** (`configs/containers.config`; rc1 plus the `##SMuRFVersion` header, calls unchanged).
- Results: **change** (about +1% SNV sites, about +26% indel sites before PTATO's filters, mostly longer indels).

### SMuRF 4.2.0: counts per DNA fragment, compressed VCF (2026-12-07)
- `[SMuRF] count_fragments = True`: the two mates of a pair count once, so one molecule can no longer satisfy
  `min_alt_reads = 2`; mates that disagree count as neither. A read with the site at its first base is now counted.
- SMuRF's all-records VCF is `<run_id>.SMuRF.vcf.gz` + `.tbi` (germline, published only with `publish_germline`).
- Speed: only contigs with records are processed (the header has 2411), each with only its own blacklist positions;
  `SMuRF timing:` lines in the task's `.command.err`.
- **Needs the `smurf:4.2.0` image.**
- Results: **change** (CAD, VAF, and calls that depend on them); size of the change not yet measured. Checked with
  SMuRF's synthetic tests only; not yet run on the HPC.

### Dioscuri 1.1.0: separate artefact priors for C>T (2026-12-07)
- Linked-read artefact probability: one prior per cell for C>T at CpG, other C>T and all other SNVs, because PTA
  artefacts are mostly C>T. New `[Dioscuri] artefact_prior = context` (default); `single` gives the 1.0.0 behaviour.
- Annotated VCFs carry both: `DIOSCURI_DSP_SINGLE`, `DIOSCURI_CLASS_SINGLE`, `DIOSCURI_DSP_CONTEXT`,
  `DIOSCURI_CLASS_CONTEXT`. PASS and the PTAprob cutoff use the one set by `artefact_prior`.
- **Needs the `dioscuri:1.1.0` image.**
- Results: **change, slightly.** First 12-cell run refitted and re-filtered with both priors: 35,409 -> 35,228 PASS
  SNVs; among 8 related cells, 2 fewer calls shared by >= 4 cells and 118 fewer private calls. `single` reproduced
  that run's classes exactly. Not yet run through the pipeline on the HPC.

### CollectWgsMetrics memory 3 -> 4 GB (2026-12-07)
- Peak 2.5 GB in the second 12-cell run. Results: unchanged.

### Artefact signature renamed to PTA_schweigkofler (2026-12-05)
- The column `PTA_f_proposed` of the signatures files is now `PTA_schweigkofler` (the same values), also in
  `[Dioscuri] signature_check`. Outputs of earlier runs keep the old name.
- **Update the code and `resources/hg38/signatures/dioscuri_signatures.tsv` together:** Dioscuri stops if
  `signature_check` names a column the file does not have.
- Results: unchanged (names only).

### PTAprob cutoff: linked-read precision threshold 0.7 (2026-12-05)
- `[PTATO] dioscuri_min_precision` 0.5 -> 0.7, as in Middelkamp et al. 2023. The linked-read half of the cutoff is used
  only if its precision reaches this value; otherwise the cosine-similarity half alone sets the cutoff.
- **Results: change** where the precision lies between 0.5 and 0.7. Checked on the 12 cells of the 2026-12-04 run:
  one low-burden cell (precision 0.55) moves from cutoff 0.409 to 0.438 and its PASS SNVs change (263 now); the other
  11 cells have identical PASS SNV sets, and all 12 identical PASS indel sets.

### One complete annotated VCF per cell, plus the filtered subset (2026-12-05)
- `<cell>.snvs.ptato.vcf.gz` and `<cell>.indels.ptato.vcf.gz` now hold every candidate with INFO: PTATO_STATUS (PASS
  or the first reason not to), PTATO_PTAPROB (and the model it came from), PTATO_CUTOFF, PTATO_PASS_PTAPROB,
  PTATO_CONTEXT (SNVs), PASS_BASIS, DIOSCURI_CLASS / _CNV / _DS / _DSP / _DSN / _DSB / _DSF / _DSD. The earlier
  annotations stay. The `.filtered.vcf.gz` files keep their names and are the PASS subset (they carry the same INFO).
- Not included: random-forest and allele-balance features; the CNV region of calls Dioscuri did not score.
- Results: unchanged (annotation only). Checked: synthetic test; on the 12 real cells the PASS sets match the earlier
  run (except the threshold change above).

### PostQC report (2026-12-05)
- New step `PTATO_POSTQC` (`params.run.PostQC`, default true): `qc/post/<run>.post.qcreport.pdf` and `.txt`. A batch
  overview, then two pages per cell: PTAprob and Dioscuri, the cutoff (precision / recall, and the cosine-similarity
  clustering, now saved as `<cell>.ptatocosine.tsv`), burden against cutoff, 96-channel spectra, signature refit, VAF,
  status counts, stratification regions, germline and gnomAD SNP recovery, allele-balance correlation between cells.
  Nothing assumes that cells are related.
- Germline recovery uses the normal's heterozygous SNVs of the annotated input VCF (GT 0/1, VAF > 0.3, depth >= 10),
  not the germline VCF of the phasing path, whose private sites are selected for being called in the cells.
- Results: unchanged. Checked: synthetic test (`tests/tools/test_postqc.py`), stub run (102 tasks), rendered on the 12
  real cells **without germline recovery** (the germline VCF is not local) - first real test of that part is the next run.
- Added: relatedness between cells (from the calls alone: >= 50 autosomal SNVs PASS in both and >= 5% of the smaller
  cell's; `[PostQC]` in `thresholds.ini`), the PTA artefact signature share of each cell (all, shared, private PASS
  SNVs), and one page per related group with >= 100 shared SNVs: shared and private spectra, signature refit, and the
  share under each `PTA_*` signature. The artefact signature is the first of `[Dioscuri] signature_check`
  (PTA_schweigkofler). Checked: synthetic test (two related cells, one unrelated); on the 12 real cells one group of 8,
  the other 4 unrelated (related pairs share 39-73% of the smaller cell, unrelated at most 2%).

### Resource requests cut to measured use; faster AB tables (2026-12-05)
- Requests set from the first 12-cell HPC run, for the HPC and Google Batch alike (`configs/base.config`, section 5):
  alignment metrics 1 CPU / 7 GB (was 8 / 62), dioscuri 4 / 7 (8 / 62), SMuRF 8 / 30 (8 / 62), SHAPEIT5 1 / 3.5
  (1 / 14.5), AB tables and the small R and bedtools steps 1 / 3.5 (2 / 14.5), SplitVcfs 1 / 7, WGS metrics 1 / 3
  (1 / 1.5). A memory failure doubles the memory; CPUs stay. Checked: stub run (97 tasks) requests these values; a
  toy task failing with exit 137 got 7, 14, then 28 GB. Not yet run on real data.
- AB tables (`bin/functions/AB_somatic.R`): the germline and phased VCFs are read once per 5 Mb block, not once per
  somatic variant, and handled as plain vectors. Results: the same - byte-identical to the old code on three synthetic
  datasets, cell and normal phase (about 4x faster there; real data not yet timed). New test across block edges. To
  confirm on real data: compare the next run's `intermediate/ab` tables with those of the 2026-12-04 run.

### CNV batch step: less memory; note on phased BAF (2026-12-05)
- The first real run's `PTATO_CNV_BATCH` ran out of memory twice (7 and 14.5 GB) and used 15 GB on the third try. The
  cause was rasterised points in the karyogram and overview PDFs. They are now drawn as vectors: 7.4 GB -> 0.3 GB on 14
  cells locally (the overview PDF grows from about 5 to 10 MB).
- Results: unchanged (plots only). Checked: 20 synthetic tests; a karyogram page looked at.
- New `docs/PHASED_BAF.md`: what the phased BAF in the CNV plots means.

### SHAPEIT5 writes BCF; new conversion step (2026-12-04)
- `phase_common` 5.1.1 refuses a `.vcf.gz` output name ("Filename extension ... not recognized"), so every SHAPEIT5
  task of the first real run failed. It now writes `<sample>.<chrom>.phased.bcf`, and the new `SHAPEIT5_VCF` (bcftools
  image) makes the `.phased.vcf.gz` the later steps read. Published names are unchanged.
- Results: unchanged (the earlier module never produced output). Stub runs had not caught it: they do not run the tool.
- Checked: stub runs; the conversion step run for real on a synthetic BCF, read by the CNV caller. SHAPEIT5 itself not
  run locally.

### Copy-number / LOH calling, wired in before Dioscuri (2026-12-04)
- With `run.CNV`: COBALT counts, then per cell `bin/ptato_cnv.py` and per batch `bin/ptato_cnv_batch.py`, after SHAPEIT
  and before Dioscuri, which gets the batch table (`cnv/<run>.cnv_regions.tsv`). A `dioscuri_cnv_table` given by hand is
  used instead. Needs no SV calls. Replaces `filter_cobalt.R`, `filter_baf.R` and the CNV part of
  `integrate_sv_files.R` (files still present, not called). Both steps run in the Dioscuri image.
- Caller (0.2.0): hidden Markov models on depth and BAF separately, so an LOH region is no longer lost when a low-depth
  stretch touches it. Depth normalisation as in v1. Cytoband centromeres excluded.
- Uses SHAPEIT's phasing: per 100 kb the share of reads on one haplotype. It is averaged with the unphased BAF in the
  LOH model and added to the copy-number model. A gain with balanced haplotypes and depth below 3.5 copies is not
  called (`high_depth_unconfirmed`). Without phased data the calls are as without this step.
- Outputs: all regions (for Dioscuri), regions of at least 10 Mb or shared by 3 cells (reports, plots), QC table with
  noise class, focal amplifications, overview and karyogram PDFs. A cell failing CNV QC keeps only regions that 3
  passing cells support.
- New resources (`configs/resources.config`, `cnv`): cytoband centromere CSV and gene BED (required); cancer gene and
  amplified-gene tables (optional, labels only; not shipped, licensed lists).
- Results: with `run.CNV`, Dioscuri's artefact model and classes change in cells with copy-number changes or LOH (that
  is the purpose). With `run.CNV = false` (default) unchanged.
- Checked: `tests/tools/test_cnv_caller.py` (20 synthetic tests); stub runs (95 tasks; 90 with CNV off); on 14 real
  cells COBALT + panel and v1's 1 kb depth give the same calls, and unphased calls did not change with the phasing code.
  **Not checked:** real SHAPEIT phasing, the cell QC limits with phased data, a full run on the HPC.

### Dioscuri replaces Walker; Dioscuri decides the calls it scores (2026-12-02)
- **Linked-read step: Dioscuri 1.0.0** (`modules/local/ShortVariants/Dioscuri/1.0.0`, image `dioscuri:1.0.0`, built
  from the Dioscuri repository's Dockerfile) replaces Walker 3.0.0. Same inputs and placement (per cell, its own
  BAM, gHets from the normal, SHAPEIT phased VCFs). New per variant: DS (phred P(artefact)), DSP (posterior P(artefact)
  from the cell's learned artefact model with purity), DSC (class supported / intermediate / contradicted at the
  cell's expected FDR `[Dioscuri] max_fdr` 0.1), DSR (copy-number / LOH region). The Walker modules are removed.
- **PASS decision ("option 3", decided with the group 2026-12-02; `bin/functions/dioscuri.R`):** for the calls
  Dioscuri scores, DSC supported -> PASS and contradicted -> not PASS, whatever PTAprob says; intermediate, unscored
  (no linked-read evidence) and calls in a DSR region -> PTAprob <= the cell's cutoff, as before. Known population
  variants and fail flags are never PASS. Indels: contradicted -> not PASS; supported cannot override PTAprob 1 (indel
  exclude lists, homopolymer rule). `[PTATO] dioscuri_override = False` restores PTAprob-only PASS.
  Safeguards: DSR regions (`params.dioscuri_cnv_table`, until the CNV branch writes it) are left to PTAprob; a cell
  with Dioscuri purity >= `[PTATO] dioscuri_purity_warn` (0.03) gets a warning (filtered VCF header, summary, donor
  VCF, log); weak regions (segdups, high GC) are annotated elsewhere, not by this step.
  Start-up warning when `dioscuri_cnv_table` is not set (2026-12-03): in the Dioscuri test cells, missing copy-number
  / LOH regions biased the whole cell's artefact model, not only the calls inside them, so the CNV branch must feed
  Dioscuri before option 3 is used on cells with copy-number changes (details in the Dioscuri README).
- **Cutoff (`ptatoCutoff.R`):** the linked-read half uses DSC as labels (supported = true, contradicted = false;
  DSR-region calls left out; matched on CHROM:POS:REF:ALT, Walker was matched on CHROM:POS).
  `[PTATO] walker_min_precision` -> `dioscuri_min_precision` (0.5); `walker_supported_ws` / `walker_contradicted_ws`
  removed (the classes come from Dioscuri). The cutoff now decides only the calls Dioscuri does not.
- **Outputs:** filtered VCFs: INFO `DIOSCURI_CLASS`, `DIOSCURI_CNV`, `PASS_BASIS` (Dioscuri / PTAprob; replaces the
  flag `WalkerContradicted`), header `##PTATO_DioscuriOverride/Rescued/Removed/CNV/Purity`. Summary: `cutoff_dioscuri`
  (was `cutoff_walker`), `pass_*_dioscuri`, `pass_*_ptaprob`, `pass_*_rescued`, `dioscuri_removed_*`,
  `dioscuri_cnv_*`, `dioscuri_purity`, `purity_warning` (`pass_snv_walker_contradicted` removed). Donor VCF: FORMAT
  DS / DSP / DSC / DSR (were WS / WC), `##PTATO_dioscuri=<ID,Purity,PurityWarning>`, `##PTATO_cutoff` key `Dioscuri`.
  QC report: `qc/dioscuri/<cell>/`.
- **thresholds.ini:** `[Walker]` -> `[Dioscuri]` (+ `max_fdr`, `max_call_p`, `purity`, `qc_ds_low`, `qc_ds_high`,
  `signature_check`, `signature_floor`). **`signatures_exclude = SBSblood` removed:** SBSblood is a true (blood)
  signature, not an artefact. Params: `walker_*` -> `dioscuri_phased_qc`, `dioscuri_ghet_from_normal`,
  `dioscuri_signatures` (`resources/hg38/signatures/dioscuri_signatures.tsv`), new `dioscuri_cnv_table`.
- **Indel review:** in 2.0.0 the indel PASS decision never used linked reads (PTAprob 0 / 1 from the exclude lists,
  fixed cutoff 0.5; `ptatoCutoff.R`'s indel branch is not wired). Dioscuri's contradicted class is now the only
  per-cell evidence against an indel. Open: `HANDOVER.md` section 5, item 12.
- Results: changed - PASS calls now include Dioscuri-supported calls above the PTAprob cutoff and exclude contradicted
  calls below it (in the first 8-cell test, 44-57% of old PASS SNVs in B cells and 20-28% in blasts were contradicted).
  Not yet run end to end: needs the `dioscuri:1.0.0` image. Tests: `tests/run_R_tests.sh` (filter: 15 cases incl.
  override off, CN regions, admixture warning, known / fail flags over supported calls; cutoff: DSC labels, DSR left
  out; indels: removal, no rescue over PTAprob 1), `tests/tools/test_summary_donor_vcf.py` (new), `nextflow lint`,
  stub runs (91 tasks, with and without the run-config check).
- **Dioscuri batch report** (2026-12-02): `DIOSCURI_BATCH_REPORT` (`dioscuri_batch.py` in the Dioscuri image) writes
  one summary for all cells of the run from the per-cell qc.tsv files: `qc/dioscuri/<run>.dioscuri.batch.pdf`
  (overview with flagged cells and reasons, metric panels, per-cell table), `.tsv` (one row per cell, flags),
  `.metrics.tsv` (all metrics). Per-cell reports unchanged. Results: unchanged. Stub run: 92 tasks.

### Exclude-list flags, left-aligned matching, GATK panel of normals (2026-11-27)
- **New step on the batch VCF (after gnomAD): `ANNOTATE_EXCLUDE_LISTS` / `bin/annotate_exclude_lists.sh`.** Every
  record is split into its ALT alleles and left-aligned against the reference (`bcftools norm -f -m -any`), then
  matched; a hit sets a record-level INFO flag (SMuRF passes only biallelic records on, so for a candidate the record
  is the allele):
  - `MIDDELKAMP_RECURRENT_INDEL`: indel position in `PTA_Indel_ExcludeList_positions_Middelkamp_v2.bed.gz` (new: indel
    alleles only, left-aligned, 2,977,382 positions; v1 also held 4,401 positions of SNV records and ~2,830 of '*'
    records; `tools/excludelist_to_bed.py --v2`).
  - `CRITICAL_MASS_RECURRENT_INDEL`: indel position in `PTA_Indel_ExcludeList_nonexonic_criticalMass_v1.bed.gz`
    (26,897 positions, in >= 2 individuals, outside exons; 1,972 not in Middelkamp).
  - `GATK_1000G_PON`: GATK's 1000G panel of normals - SNV by allele, indel by left-aligned position
    (`params.gatk_pon`, `params.gatk_pon_annotation = true`).
  Contig names may differ from the lists by `chr`; a list without autosomes stops the run.
- **Indels (`excludeIndels.R`):** PTAprob 1 for the two list flags (was: positions looked up in one list file, as
  written, not left-aligned) and for C/T insertions in 5+ homopolymers, now flagged `PTA_HOMOPOLYMER_INSERTION`. A
  named list flag missing from the VCF header stops the step.
- **Fail flags (`[PTATO] fail_info_flags = GATK_1000G_PON`):** never PASS (SNVs and indels), left out of the cutoff
  calibration; the calls stay in the scored VCFs with the flag. Counted: `##PTATO_FailFlagExcluded`, summary columns
  `pass_snv_flag_excluded` / `pass_indel_flag_excluded`. The donor VCF copies all four flags per site.
- **SBS57 candidates (SNVs):** `test_randomforest.R` (+ `bin/functions/homopolymer.R`, BSgenome = `params.ref_genome`)
  writes `INFO/HOMOPOLYMER_LEN` on every SNV (reference run of the REF base containing it; 1 = none; max 101) and
  `INFO/SBS57_CANDIDATE` for a T / A substitution in a poly-T / poly-A of >= `[PTATO] sbs57_min_homopolymer` (10).
  SBS57 (COSMIC: possible sequencing artefact) is 34% T>C/T>G/T>A at TTT. Flag only (still PASS; add it to
  `fail_info_flags` to fail it); copied to the donor VCF. ~0.54% of chr1 bases are in A/T runs >= 10.
- **Not done:** no SNV exclude list (criticalMass: 124 recurrent alleles left after gnomAD and cell QC - recurrent PTA
  SNV artefacts look random).
- Results: changed - fewer PASS indels (criticalMass list; left-aligned matching) and fewer PASS SNVs / indels (PON);
  slightly more PASS indels at the ~7k positions dropped from the Middelkamp list. To be measured in the test run.
  Tests: `tests/tools/test_annotate_exclude_lists.sh` (synthetic contig: right-aligned insertion, padded multi-allelic,
  `chr`-named lists and panel), R tests indels / filter / cutoff, stub run; the whole Middelkamp VCF annotated as a
  check (every indel record flagged, no SNV record; 2:44 for 5.27M records).

### Known population variants: flag, not filter; germline hets from gnomAD instead of dbSNP (2026-11-20)
- **gnomAD annotation moved first** (on the batch VCF); both branches use `INFO/GNOMAD_COMMON`.
- **Somatic: flag instead of remove.** SMuRF's `KnownVariant` filter is off (`[SMuRF] known_variant_info =` empty; no
  SMuRF code change), so common gnomAD alleles stay among the candidates. PTATO (`[PTATO] known_variant_info =
  GNOMAD_COMMON`, `bin/functions/known_variant.R`): left out of the cutoff calibration (`ptatoCutoff.R`) and of
  Walker's QC classes / burden (`--known-info`), never PASS (`ptatoFilter.R`, `ptatoIndelFilter.R`), and counted:
  `##PTATO_KnownVariantExcluded` in the filtered VCFs, summary columns `pass_snv_known_excluded` /
  `pass_indel_known_excluded` (calls that would have passed: an estimate of germline leakage), INFO/KNOWN in the
  donor VCF. Results: PASS calls unchanged in principle (they were removed in SMuRF before); the calibration sees the
  same candidates; leakage becomes measurable. Tests: cutoff (known records left out = same cutoff as without them),
  SNV filter, indel filter; Walker `test_known_variants`.
- **Germline hets (SnpSift): known population SNPs = het in the normal + `GNOMAD_COMMON`**, replacing the dbSNP rsID
  rule. ASAP writes no rsIDs, so that rule selected nothing and the germline set rested on "called in (almost) every
  sample", biased towards regions covered in all cells. Results: changed (more germline hets -> phasing, AB tables,
  Walker's gHets); closer to the v1 setup (dbSNP hets) the random forest was trained with. To be measured in the test
  run. Without the annotation (`gnomad_annotation = false`) only the all-samples rule applies (warning).
- Note (SMuRF history): SMuRF v3 never applied its population-frequency filter - the production ini spells the key
  `know_variant_flag_values`, while the code reads `known_variant_flag_values` (documented in SMuRF 4, `SMuRF.py:355`).

### Indel exclude list: the full Middelkamp et al. list (2026-11-20)
- **The exclude list in use was not the published one.** `PTA_Indel_ExcludeIndellist_normNoGTrenamed.vcf.gz`
  (227,223 records, 213,665 positions; identical to the file in the PTATO v1 GitHub repository, md5 ed705469...) is a
  different, smaller build (2022-02-16, from SMuRF-filtered indel calls of a set of PTA projects). The recovered list
  of the publication, `PTA_Indel_ExcludeList_Middelkamp.vcf`, has 5,267,416 records at 2,984,613 positions (every record
  in >= 2 individuals; 97% of the old positions are among them).
- PTATO matches the exclude list on **CHROM:POS only**, so it now uses a position BED:
  `resources/hg38/indels/excludeindellist/PTA_Indel_ExcludeList_positions_Middelkamp.bed.gz` (+ `.tbi`; md5
  cfa87c90...), built with `tools/excludelist_to_bed.py` (all records kept, incl. 73,589 SNV and 117,612 '*' records;
  BED 0-based). `excludeIndels.R` queries the BED only at the candidate positions (tabix; ~0.4 s per 5,000 positions)
  instead of loading the list; a VCF still works. Summary: `docs/PTA_Indel_ExcludeList_Middelkamp_summary.pdf`.
- Results: **changed** - ~14x more excluded positions, so more candidate indels get PTAprob 1 (FAIL); to be measured
  in the test run. Test: `tests/R/test_indels.R` (BED and VCF give identical PTAprob).

### Phasing: SHAPEIT5, reproducible (2026-11-20; branch `dev/ptato-2.0-takeover`)
- **SHAPEIT4 4.2.2 -> SHAPEIT5 5.1.1 `phase_common`** (`params.shapeit_tool = 'shapeit5'`; module
  `modules/local/ShortVariants/ShapeIt_5_1_1/`, based on the nf-core `shapeit5/phasecommon` module and its Seqera Wave
  image). Results: changed (phasing feeds the AB tables, Walker's block joining and phase QC); to be measured in the
  test run. SHAPEIT4 stays selectable (`shapeit_tool = 'shapeit4'`) for the comparison.
- **Reproducible phasing (HANDOVER item 1).** SHAPEIT5's source shares one random-number generator across threads; the
  tool itself warns that multi-threading prevents reproducing a run with `--seed`. PTATO now runs `phase_common`
  single-threaded with a fixed seed (`params.shapeit_threads = 1`, `params.shapeit_seed = 15052011`; a warning if
  threads != 1). Chromosomes still run in parallel. This removes the cause of the run-to-run differences measured at
  the handover (~20% of scores, 6 of 10 cutoffs, -2.3% PASS).
- **Per-chromosome resources:** each SHAPEIT5 task stages only its chromosome's genetic map and reference panel (+
  index), found by name for "1" and "chr1" alike (`filesForChrom`); before, every task received all chromosomes' files
  (a full copy of the panel set per task on GCP). A missing or ambiguous file stops the run at start with a message.
- Notes from the SHAPEIT5 source: input sites absent from the reference panel are not phased (removed from the
  output, counted in the task's `.shapeit5.log`); at least 50 samples incl. the panel are required (fine with the
  1000G panel); the output format follows the file name (`.vcf.gz`).
- **AB tables: phase source selectable** (`params.ab_phase_source`): `'cell'` (default; each cell's own phased
  genotypes, as random forest v1.0.0 was trained - results unchanged) or `'normal'` (the normal's haplotypes for every
  cell: more sites, no cell genotype noise, independent of the other cells in the batch). Switch to `'normal'` together
  with a retrained random forest. New test `tests/R/test_ab_table.R`.

### Walker 3.0.0 (2026-11-18; branch `dev/ptato-2.0-takeover`)
- **Walker 2.2.0 -> 3.0.0** (`ToolsVanBox/Walker`, branch `dev/walker-3.0.0`; image `walker:3.0.0`, not built yet).
  Results: **changed** - Walker scores are on a new scale and use mate pairs, so the Walker half of the per-cell
  cutoff and the WalkerContradicted flags change; not yet measured. What changed in Walker: mate-pair linkage
  (2.x skipped the mate, unintended - confirmed with Walker's author), fragments counted once, read filters (proper
  pairs, MAPQ/BQ >= 20), symmetric scoring with a per-cell background discordance estimated from gHet pairs, bug fixes
  (likelihood underflow, records lost at bin boundaries, indel branches, shared file handles), QC report. See the
  Walker CHANGELOG.
- New module `modules/local/ShortVariants/Walker/3.0.0/` (2.2.0 kept). Walker now also gets the reference FASTA (96-channel
  profiles by Walker class in its QC report) and, with `params.walker_phased_qc` (default true), SHAPEIT's phased VCFs
  of the donor (QC only: read-based vs statistical phase; Walker then starts after SHAPEIT). Walker options in
  `thresholds.ini [Walker]`.
- **Walker score classes in `thresholds.ini [PTATO]`**: `walker_supported_ws` / `walker_contradicted_ws`, used by
  `ptatoCutoff.R` (was hard-coded 1000 / 1), `ptatoFilter.R` (WS < 1), `ptato_donor_vcf.py` (WC) and the Walker QC
  report. Set to 10 / 1 for Walker 3.0.0 (supported 10 decided 2026-11-20, first 15) - to be adapted after the first
  test run. Without the keys the
  scripts use 1000 / 1 (2.x scale). Tests: `tests/R/test_ptato_cutoff.R` (1000 / 1 given explicitly = default; an
  unreachable supported threshold -> cosine half only) and `test_ptato_filter.R` (threshold 15 flags WS 10).
- Published: `qc/walker/<cell>/<run>.<cell>.walker.qc.{pdf,tsv}` (always); the gHet pair table and the burden table
  with the intermediate Walker files.
- **gHets defined by the normal** (`params.walker_ghet_from_normal = true`, decided 2026-11-20): Walker uses the germline
  SNVs het in the normal, not only those het in the cell's own genotype; at 10-12x many true hets are genotyped hom in
  the cell and were lost. The normal's phased genotypes join Walker's read-backed haplotype blocks. Results: changed
  (more candidates scored); to be measured in the test run.
- Walker pools the linked-read evidence per haplotype block (read-backed phase; SHAPEIT joins blocks no read connects).
- Walker 3.0.0 scores only the mutated haplotype's fragments (LiRA's logic); WS gives less support than the 2.x / draft
  model, which counted the other haplotype's REF reads.
- Walker QC compares the Walker classes with proposed PTA artefact signatures (`params.walker_signatures`, resource
  `resources/hg38/signatures/extra_signatures.tsv`; optional; `[Walker] signatures_exclude = SBSblood`).
- Walker's LiRA-style mutation-rate estimate is on (`[Walker] burden = True`): an independent, linked-read-based burden
  per cell in the QC report, to compare with ASAP's burden (not a replacement; it excludes losses before Walker).

### Callable genome moves to ASAP (decided 2026-11-04)
- **CallableLoci removed from PTATO.** Results: unchanged (PTATO 2.0.0 never ran CallableLoci). Removed: the
  `[CallableLoci]` section of `thresholds.ini`, `bin/AutosomalCallableLoci.R`, the GATK 3 CallableLoci arguments in
  `modules.config` and the unused `plotCallableLoci()` in `bin/functions/PTATOplus.R`. Why: ASAP already writes a gVCF
  per sample, which holds HaplotypeCaller's depth (the depth SMuRF checks) for every base; ASAP will derive the
  callable fraction per cell from it (`bcftools query`), so PTATO need not read the BAMs again (v1: GATK 3, up to 8 h
  per cell). The mosdepth version (branch `phase-D-callable`) is not merged. The mutation burden (PASS calls / callable
  fraction) is not computed in PTATO either: it is a downstream summary over finished results and moves to ASAP
  (decided 2026-11-04; see `20261104_TRANSFER2ASAP.md` in the work folder). PTATO keeps publishing what it needs:
  the PASS calls per cell (`ptato_summary.tsv`, filtered VCFs) and the Walker precision / recall table
  (`*.ptatotable.txt`). `bin/PostPTATO_QC_report.R` (v1 copy, not yet ported) still reads v1's callable files; its
  port leaves out the callable bar plot and the `CallableLoci` / `SNV_burden` columns.

### Known issue: run-to-run differences (found 2026-11-09)
- Two runs of the same data with the same code (phase C, batch 02) differ: ~20% of SNV scores slightly, 6 of 10
  cutoffs (<= 0.025), PASS SNVs -2.3%. Calls, indels and Walker identical. Cause by elimination: SHAPEIT
  (`--thread ${task.cpus}`, all samples phased together; the result depends on the thread count). Same in v1.
  Proposed: fixed seed and thread count (not yet changed).

### Phase C - speed (branch `phase-C`)
- **Walker per cell with only that cell's BAM.** Results: unchanged (checked 2026-11-09, batch 02: Walker VCFs
  identical in all 10 cells, against B3 and between two phase C runs). Walker reads only the BAM whose read-group sample is the cell - it opened every BAM
  of the batch for every variant and skipped the others - so each Walker task now gets one BAM instead of all. Faster
  (no other BAMs opened per variant) and, on GCP, ~1/11 of the input copied to each task VM.
- **RF scores stay with their own variant** (`test_randomforest.R`). Results: unchanged unless a cell's SNV VCF has
  variants without a feature row; then changed for those cells (corrected). The scores were matched to the features
  with `merge()`, which moves VCF variants without a feature row (multi-allelic, or a contig missing from the
  reference: `get_context.R` drops them) to the end, and were then written back by row position - so every variant
  after such a variant got its neighbour's PTAprob (v1 bug, same kind as the B1 indel-type fix). Now put back in VCF
  order; such variants get no PTAprob (as intended) and are counted in the task log ("variant(s) without a feature
  row"). Shown by `tests/R/test_randomforest.R` (fails on the old script). Batch 02 (2026-11-09): one cell has 7
  such SNVs (logged by both runs), yet no score changed in any cell - they were the last records, so nothing shifted.

### Tests
- **Local R test suite** `tests/run_R_tests.sh` (synthetic data; hg38 positions from BSgenome): ptatoCutoff
  (both halves, B1/B4 rules, fixed seed, N context, no / few variants, indel file), ptatoFilter (cutoff, model 2/3
  fallback, Walker flag, NA cutoff), excludeIndels + ptatoIndelFilter, get_context (strand, context, chr names),
  test_randomforest, plus the existing indel-type and ResolveOME tests. About 2 minutes; runs in the R image too.

### Phase B4 - robust cutoff (branch `phase-B4`)
- **Cosine cutoff: median of 25 computations per cell** (`90993ad`). **Results: changed** (cells whose single
  cosine computation was unstable).
  - What: `ptatoCutoff.R` computes the cosine-similarity half of each cell's cutoff 25 times, each time on the
    cell's PTAprob plus normal noise (sd 0.005, fixed seed - reproducible), and takes the median. Per computation the
    v1 method is unchanged (mutation profiles at cutoffs 0.1-0.8 by 0.025, cosine clustering, mean of cluster 3).
    The Walker half and the final rule (mean of both halves if the Walker precision is >= 0.5, otherwise the cosine
    half alone) are unchanged. Still one cutoff per cell; nothing is pooled over the batch.
  - Why: in batch 02 one cell (Cell_03, passes QC) had an unstable cutoff: under noise of sd 0.005, far below any
    real score change, a single computation gave 0.3625 (3 of 20; the value PTATO reported), 0.375 (4/20) or 0.3875
    (13/20). Its scores are dense there (~430 calls per 0.0125), so a small input change (B3) moved the cutoff to
    0.4 and added 1,423 borderline calls (Walker-flagged 9.4% vs 5.6% for the cell's other calls).
  - Speed: each variant's 96 mutation type is determined once; profiles are counted per cutoff. A self-check
    against MutationalPatterns' `mut_matrix()` falls back to the v1 route if the counts differ. 25 computations take
    about as long as one v1 computation.
  - Checked: synthetic cells (local R): with 1 computation and no noise the cutoff equals the v1 value exactly; the
    real process command run locally. Real data (batch 02, 2026-11-09, B3 phasing reused, so identical scores): 7 of
    10 cutoffs move by <= 0.025; PASS SNVs 19,550 -> 19,304 (-1.3%; Cell_03 0.4 -> 0.3875, -574; Cell_07 0.3625 ->
    0.3875, +523); PASS indels identical; gained calls Walker-flagged 7.7% vs 3.8%. Cell_03 keeps 0.3875 in a rerun
    with re-executed phasing; Cell_07 flips back to 0.3625 there (see "Known issue: run-to-run differences").
  - Settings: `thresholds.ini [PTATO] cutoff_replicates = 25`, `cutoff_noise_sd = 0.005`; **1 and 0 = v1 behaviour**.

### GCP
- **All resource files checked at start-up** (indel exclude list and random-forest model moved from hard-coded
  paths in `short_variants.nf` to `resources.config`: `params.indels.excludeindellist`, `params.snvs.randomforest`;
  feature BED files, SHAPEIT maps / references / chromosome list checked too). Results: unchanged. On GCP a missing
  exclude list only failed when its task started, as a Docker mount error (exit 126, 'permission denied').
- **Images without ENTRYPOINT** (smurf:4.0.1). Results: unchanged. With Docker (Google Batch), an image's
  ENTRYPOINT gets Nextflow's task command appended, so SMuRF received `/bin/bash ...` as its arguments and stopped
  with exit 2. SMuRF v4.0.1 = v4.0.0 code without ENTRYPOINT; `walker:2.2.0` in the Artifact Registry rebuilt
  without ENTRYPOINT (same tag; Docker Hub and the HPC unchanged - Singularity ignores entrypoints).
- **Disk sized from the input files** (`b96f36f`). Results: unchanged.
  - On Google Batch every input is copied to the task VM. SMuRF and Walker read every BAM of the batch; SMuRF had a
    fixed 100 GB (from PTATO v2) and the first GCP run failed with exit 1 and no `.command.err` (a full disk also
    prevents writing it). Now `params.input_disk`: input size + 10% + a margin, for SMuRF (+50 GB), Walker and the
    ResolveOME pile-up (+30 GB), CNV read counting and the PreQC Picard steps (+20 GB), still raised by the
    disk-retry rule. No effect on the HPC (BAMs read in place). Checked: stub run with a disk trace.

### Tools (no effect on pipeline results)
- `tools/rf_fix_check.py`: old vs new `test_randomforest.R` output on the same inputs (scores changed, PASS changed).
- `tools/score_diagnostics.py`: why two runs of a batch differ in PASS counts - score change vs cutoff change
  (PASS at the other run's cutoff), SNVs without any score, indel exclusions, context lines. Counts only.
- `tools/compare_ptaprob.py`, `tools/cutoff_stability.R` (`37fdb34`): why a cell's cutoff moves (which half, how much
  the scores changed, stability under noise). `tools/gained_lost.py` (`7879c31`): PASS calls gained / lost between two
  runs with the Walker flag share. `tools/compare_runs.py` (`f3bf032`, `c4f06fc`): two runs per cell.
  `tools/multiallelic_step0.py` (`bf75ca5`): multi-allelic records per rescue class. All print counts only.

### Phase B3 - structure (branch `phase-B3`)
- **Annotated donor VCF** `ptato/<run>.ptato.donor.vcf.gz` (`e3d3e18`). Results: unchanged (new output). Every
  variant PTATO scored in any cell; per cell `GT`, `PTA` (PTAprob used), `PTP` (1 = PASS / 0 = FAIL), `WS` (Walker
  score), `WC` (1 = Walker contradicts); INFO `TYPE`, `NCALLED`, `NPASS`; each cell's cutoff in `##PTATO_cutoff`.
  (`PTA`/`PTP`, not the VCF-reserved `PP`/`PS`.)
- **Summary table** `ptato/<run>.ptato_summary.tsv` (`ed0e261`). Results: unchanged (new output). Per cell: SMuRF
  SNV/indel calls, cutoff with its Walker and cosine halves, cutoff used, PASS SNVs (of which Walker-flagged), PASS
  indels. Checked on real data: totals equal those of `compare_runs.py`.
- **Germline path on biallelic SNVs only** (`62f9a63`). **Results: changed.** `bcftools view -m2 -M2 -v snps` before
  SnpSift, so SHAPEIT, the allelic-balance tables and Walker get biallelic SNVs only (SnpSift's het/VAF test read the
  first ALT allele only; Walker compared multi-allelic anchors with their first ALT only). Real data (with B1): PASS
  indels identical in every cell; PASS SNVs +8.7% (+1.3% without Cell_03, see B4). Switch:
  `params.germline_biallelic_snvs` (**false = v1 behaviour**).
- **IDs from the data** (`7f6e45d`). Results: unchanged. Per-cell SMuRF files checked against the samplesheet's cells
  (was a regex on the file name); SHAPEIT's chromosome carried in the channel (was parsed from the file name).

### Phase B2 - multi-allelic sites
- **Step 0 measurement only; rule R1 parked** (`bf75ca5`). Results: unchanged. Batch 02 (PASS, QUAL >= 100): 333,947
  multi-allelic vs 5,019,088 biallelic records; 92% germline-involved (never rescued); at most ~7,000 cell-variant
  pairs could be added (~+7% before PTATO); 13,806 sites with >= 2 alleles carried in cells (artefact hotspots).
  Decided 2026-10-27: not built now; if ever, only sites with exactly one carried allele. SMuRF's
  `multiallelic_rescue` stays off.

### Phase B1 - R correctness fixes (`a9ccae0`)
- **Results: unchanged on batch 02** (cutoffs and PASS identical in all 10 cells; old vs new scripts on the same files).
  - `excludeIndels.R`: indel types looked up per variant; `merge(sort = FALSE)` moved indels without a context row to
    the end, so PTAprob = 1 for C/T insertions of 5+ bases could land on another indel.
  - `ptatoCutoff.R` (2x), `ptatoFilter.R`, `ptatoCluster.R`: only a missing PTAprob falls back to model 2/3; v1 also
    replaced a real score of 0.
  - `ptatoFilter.R`: v1's line meant to remove Walker-contradicted calls was never assigned (no effect). Now flag
    only (decided): INFO `WalkerContradicted` on PASS calls with WS < 1 (5.9% of PASS SNVs in batch 02).
  - `ptatoCutoff.R`: cosine clustering in `tryCatch` (cells with few variants); then the Walker cutoff alone if
    usable, else NA (0.5 in `ptatoFilter.R`). The Walker precision threshold compared as a number (v1: as text).

### ResolveOME artefact pre-filter (branch `resolveome`)
- **New optional stage** (`9e81fdd`, `44bcad9`, `4a39a19`). Results: unchanged unless `params.run.ResolveomeFilter =
  true` (default false). Port of BCN_Nadeu_CustomPTAFiltering: per BAM two `samtools mpileup` calls and the original
  conversion script (unchanged), the filter rules in base R, `bcftools isec -C -w1`; the filtered VCF replaces the
  input. Germline sites are filtered too (decided). `[ResolveOME]` in thresholds.ini: median VAF 0.15 (original 0.16;
  `median_vaf_inclusive`), `sd_bpstart_min` 20 = kit v2 (10 = v1), min 2 ALT reads per strand, quality 30.
  REDIportal table under `resource_dir/resources/hg38/RNAediting/`. Fix vs the original: sites on contigs other than
  1-22/X/Y (decoys) are removed (the original wrote them as 'NA').
  Checked: the original filter script on the port's own pile-up tables (11 samples): 1,420,533 removed sites in both;
  the only differences are the 79 'NA' rows of the original = the same 79 decoy sites in the port.

### SMuRF v4, gnomAD, thresholds (branch `smurf-v4`)
- **Cell het GQ 20** (was 99) (`5e2a2cd`). **Results: changed.** From the GQ comparison (batch 02): +23% PASS SNVs
  with a lower Walker-contradicted share (0.29 vs 0.35); 96% of true cell hets kept (germline-het truth set) vs 60%.
  Equal to ASAP's `GT_LowGQ`. **More conservative option: 40** (same quality within the 95% intervals, ~7% fewer
  calls) - documented in thresholds.ini.
- **SMuRF v4 and gnomAD** (`f573f84`). **Results: changed** (new thresholds; SMuRF itself equals v3 at v3 settings).
  - SMuRF v4.0.0 (pysam; SMuRF repository, tag `v4.0.0`): checked equal to the production image on a real batch at
    the v3 settings (full VCF 7,149,401 records, PASS VCF 99,121 records and all 10 per-cell VCFs identical).
    Settings from `thresholds.ini [SMuRF]` (`-c`), blacklist via `--blacklist` (fetal + MSC merged into one file,
    15,724,566 positions, none lost), per-cell VCFs by SMuRF (`--split_samples`, exact names).
  - New thresholds: site QUAL `110 - 10 x log10(N samples)` (`qual_ref`), at least 2 variant reads per carrier cell
    (`min_alt_reads`), KnownVariant from gnomAD (`known_variant_info = GNOMAD_COMMON`), multi-allelic rescue off.
  - gnomAD common-allele annotation (ASAP's module and resource) on the VCF that goes into SMuRF; switch
    `params.gnomad_annotation` (**false = no gnomAD filter**).
- **Publish switches from run.config** (`ff82108`). Results: unchanged. `publish_intermediate` / `publish_germline` set
  in run.config were ignored (evaluated before run.config was read): intermediate files were never published that
  way (germline data never published unasked). Command-line booleans (`--x false`) were read as true; fixed for all
  switches.

### Phase A - foundation (on `dev/ptato-2.0`, `1cf1219` ... `08fe3bc`)
- Results: unchanged compared with PTATO v2 (except the fixes marked "fix").
- Configuration in the ASAP style (root `nextflow.config`, `containers.config`, retry ladder, run template, test
  profile); one `thresholds.ini`; R scripts versioned in `bin/`; outputs in the agreed structure with the batch name
  in every file name; stub blocks and a synthetic stub test; start-up samplesheet check; ASAP's tabix and GATK
  4.7.0.0 images; the v1 indel PTATO filter restored (filtered indel VCFs for stage 3).
- Fixes: channel wiring at the end of ShortVariants (`f259849`); SnpSift SIGPIPE (exit 141, `5b4e5cd`); publish paths
  and thresholds taken from run.config (`0ecf84d`, regression check `d58c93b`); cells without somatic variants in
  the indel and PTATO R steps (`08fe3bc`).

## Switches that restore earlier behaviour (for before/after comparisons)
| Change | Setting | Earlier behaviour |
|---|---|---|
| B4 robust cutoff | `thresholds.ini [PTATO] cutoff_replicates`, `cutoff_noise_sd` | `1`, `0` |
| B3 biallelic germline | `params.germline_biallelic_snvs` | `false` |
| Cell het GQ | `thresholds.ini [SMuRF] sample_gq_heterozygous` | `99` |
| Site QUAL | remove `qual_ref` from `[SMuRF]` | fixed `qual = 100` |
| Minimum variant reads | `[SMuRF] min_alt_reads` | `0` |
| gnomAD filter | `params.gnomad_annotation` / remove `known_variant_info` | `false` / no gnomAD filter |
| ResolveOME pre-filter | `params.run.ResolveomeFilter` | `false` (default) |
