# Synthetic stub-test data (no real data)

Everything under `tests/` is synthetic: empty placeholder files and a header-only VCF with the sample names
NORMAL, CELL_1 and CELL_2. It only exercises the pipeline wiring with `-stub-run` (no tool runs, no containers).
File endings like `.bam_stub` are deliberate: the content is never read.

Two stub checks (run from anywhere):
- `nextflow run main.nf -profile test -stub-run` - the whole pipeline wiring.
- `nextflow run main.nf -profile test -stub-run -c tests/run_config_check.config` - the same, with out_dir / run_id /
  thresholds_ini set like a real run.config; results must land in `tests/output_runconfig/TESTRUN/` and no
  "null value" warning may appear.
