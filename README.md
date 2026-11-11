# PTATO 2.0.0

PTA Analysis Toolkit: filters somatic SNVs and indels of PTA-amplified single cells (SMuRF candidate selection,
random-forest PTAprob score, per-cell cutoff from linked reads and mutation profiles). Nextflow (DSL2, strict syntax),
for the lab HPC (SLURM + Singularity) and Google Cloud (Google Batch + Docker).

- Start here: `HANDOVER.md` (status, how to run and test, open items).
- Changes vs PTATO v1: `CHANGELOG.md`; explained for the group: `docs/v1_vs_v2_changes_explained.md`.
- Run: copy `configs/run-template.config` to `run.config`, edit it, then
  `nextflow run main.nf -c run.config -profile hpc` (or `-profile gcp`).
