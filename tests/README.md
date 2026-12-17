# Tests (synthetic data only)

## R scripts: `tests/run_R_tests.sh`
Runs every `tests/R/test_*.R` and `tests/resolveome/test_*.R` (~2 min); each builds small synthetic VCFs / tables
(genome positions and contexts from the public hg38 BSgenome), runs the real `bin/` script and checks the result.
Needs Rscript with VariantAnnotation, MutationalPatterns, BSgenome.Hsapiens.UCSC.hg38 and randomForest - locally the
project `.Rlib` (see CLAUDE.md), on the HPC the pipeline's R image (`singularity exec <ptato_r image>
tests/run_R_tests.sh`). `tests/run_R_tests.sh cutoff filter` runs only the matching tests. Shared helpers:
`tests/R/helpers.R`. Run it before handing over any change to an R script.

## Summary table and donor VCF: `python3 tests/tools/test_summary_donor_vcf.py`
Two synthetic cells with filtered VCFs as the R filters write them (Dioscuri header counts, INFO/PASS_BASIS) and
Dioscuri VCFs with a normal column before the cell; checks the summary columns (Dioscuri counts, purity warning,
totals) and the donor VCF (FORMAT DS / DSP / DSC / DSR, the cell's column, purity header). Standard library only.

Local note (macOS sandbox only): if `parallel::detectCores()` returns NA, NMF (loaded by MutationalPatterns) fails to
attach and `test_ptato_cutoff.R` stops. Not a code problem; run outside the sandbox or in the `ptato_r` image.

## Exclude-list annotation: `bash tests/tools/test_annotate_exclude_lists.sh`
Builds a 300-bp synthetic contig, candidates (a right-aligned insertion, a padded multi-allelic record), two position
BEDs (one with `chr` names) and a `chr`-named panel of normals, runs `bin/annotate_exclude_lists.sh` and checks every
flag; also: a header-only flag without matches, a list without autosomes and a BED given as panel must fail. Needs
bcftools, tabix, bgzip and python3.

## Germline het selection: `bash tests/tools/test_germline_hets.sh`
Synthetic VCFs (`tests/tools/germline_hets/`, made by its `make_vcf.py`) with the genotype / AD edge cases; checks
that `bin/germline_hets.sh` keeps exactly the records the old SnpSift filter kept (`expected_*.txt`: CHROM POS REF ALT,
made once with SnpSift 4.3.1t from bioconda, applying the SnpSift module's filter expression), for one normal, two
normals, a normal in a middle column, mode `all` and a VCF without the GNOMAD_COMMON header; and that a missing normal
stops the script. Needs bcftools.

## Copy-number / LOH caller: `python3 tests/tools/test_cnv_caller.py`
Synthetic cells on two short chromosomes for `bin/ptato_cnv.py`: diploid; copy-neutral LOH without and with a deletion
inside; loss; gain; low depth without allele loss; depth re-centring; `chr` names; a noisy cell (QC FAIL, header-only
table); raw BAF values kept for the plots; sites not heterozygous in the normal; COBALT + panel normalisation; the 10 Mb filtered table; and
`bin/ptato_cnv_batch.py` (a failed cell keeps only batch-supported regions; a short region shared by 3 cells stays in
the filtered table, a private one does not; both PDFs are written; a focal amplification is found and labelled while a
broad gain is not; a focal call in one cell is confirmed only at an amplification target; noise metrics and class). With phased data (column `alt_hap`, or a germline VCF plus a phased VCF): a gain that depth alone misses is found; a
depth step with balanced haplotypes is not called; LOH with phase switch errors; VCF input with the phase taken from the
normal; reading a table of amplified genes. Sex chromosomes (full-length X / Y): female X called like an autosome (PAR left
out); male X / Y at one copy, loss of Y and an X gain found from depth; a male cell with the whole X gained stays male (sex from the normal); unclear sex or no X data leaves X / Y out; `--sex`
sets it and `none` keeps the autosomes unchanged; the batch warns when cells disagree on sex. Needs numpy and matplotlib.

## Pipeline wiring: stub-test data

Everything under `tests/` is synthetic: empty placeholder files and a header-only VCF with the sample names
NORMAL, CELL_1 and CELL_2. It only exercises the pipeline wiring with `-stub-run` (no tool runs, no containers).
File endings like `.bam_stub` are deliberate: the content is never read.

Stub checks (run from anywhere):
- `nextflow run main.nf -profile test -stub-run` - the whole pipeline wiring.
- `nextflow run main.nf -profile test -stub-run -c tests/run_config_check.config` - the same, with out_dir / run_id /
  thresholds_ini and the publish switches set like a real run.config; results must land in
  `tests/output_runconfig/` (no run_id folder), no "null value" warning may appear, and
  `find tests/output_runconfig/intermediate -type f | wc -l` must be 0 (the run.config switches win).
- `nextflow run main.nf -profile test -stub-run -c tests/run_id_check.config` - run_id OTHERRUN set in the -c file and a
  batch with one cell (65 tasks): `tests/output_runid/intermediate/smurf/OTHERRUN.SMuRF.filtered.vcf` must exist.
  Adding `params.resource_dir = '/elsewhere'` to a -c file must stop the run at start-up; `--resource_dir` on the
  command line must not. A samplesheet row with `file_type cram` must fail the samplesheet validation.
- `--gnomad_annotation false` on the command line: 96 tasks instead of 97 (95 since the CNV calling steps, 97 since SHAPEIT5_VCF, 2026-12-04) (no BCFTOOLS_ANNOTATE_GNOMAD; 2026-11-27, with ANNOTATE_EXCLUDE_LISTS). `--gatk_pon_annotation false`: ANNOTATE_EXCLUDE_LISTS stages the two indel lists only.

## Signature set from run.config: `bash tests/config/test_signature_set.sh`
Sets `signature_set` in a run.config file (blood, brain, generic, a list) and checks the signature arguments that
Dioscuri (`ext.args2`) and the PostQC get, with the set's floor. Needs nextflow.
