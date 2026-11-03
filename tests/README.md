# Tests (synthetic data only)

## R scripts: `tests/run_R_tests.sh`
Runs every `tests/R/test_*.R` and `tests/resolveome/test_*.R` (~2 min); each builds small synthetic VCFs / tables
(genome positions and contexts from the public hg38 BSgenome), runs the real `bin/` script and checks the result.
Needs Rscript with VariantAnnotation, MutationalPatterns, BSgenome.Hsapiens.UCSC.hg38 and randomForest - locally the
project `.Rlib` (see CLAUDE.md), on the HPC the pipeline's R image (`singularity exec <ptato_r image>
tests/run_R_tests.sh`). `tests/run_R_tests.sh cutoff filter` runs only the matching tests. Shared helpers:
`tests/R/helpers.R`. Run it before handing over any change to an R script.

## Pipeline wiring: stub-test data

Everything under `tests/` is synthetic: empty placeholder files and a header-only VCF with the sample names
NORMAL, CELL_1 and CELL_2. It only exercises the pipeline wiring with `-stub-run` (no tool runs, no containers).
File endings like `.bam_stub` are deliberate: the content is never read.

Two stub checks (run from anywhere):
- `nextflow run main.nf -profile test -stub-run` - the whole pipeline wiring.
- `nextflow run main.nf -profile test -stub-run -c tests/run_config_check.config` - the same, with out_dir / run_id /
  thresholds_ini and the publish switches set like a real run.config; results must land in
  `tests/output_runconfig/TESTRUN/`, no "null value" warning may appear, and
  `find tests/output_runconfig/TESTRUN/intermediate -type f | wc -l` must be 0 (the run.config switches win).
- `--gnomad_annotation false` on the command line: 76 tasks instead of 77 (no BCFTOOLS_ANNOTATE_GNOMAD).
