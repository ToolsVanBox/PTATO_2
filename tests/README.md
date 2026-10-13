# Synthetic stub-test data (no real data)

Everything under `tests/` is synthetic: empty placeholder files and a header-only VCF with the sample names
NORMAL, CELL_1 and CELL_2. It only exercises the pipeline wiring with `-stub-run` (no tool runs, no containers).
File endings like `.bam_stub` are deliberate: the content is never read.
