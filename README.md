# PTATO 2.0.0

PTA Analysis Toolkit: finds the somatic SNVs and indels of PTA-amplified single cells. Nextflow (DSL2, strict syntax),
for the lab HPC (SLURM + Singularity) and Google Cloud (Google Batch + Docker). Status: **2.0.0dev** (in use; not yet
released).

One batch = the cells of one donor + one bulk normal, from ASAP Discovery (BAMs and the joint VCF). Per batch:
1. **Annotation** of the joint VCF in one pass: common gnomAD alleles, indel exclude lists, GATK panel of normals; the
   germline heterozygous SNVs are written in the same step.
2. **Candidates:** [SMuRF](https://github.com/ToolsVanBox/SMuRF) v5.0.0 re-checks every site in the BAMs, the normal as
   control, and writes one candidate VCF per cell.
3. **Germline reference points:** SHAPEIT5 phases the germline het SNVs; an allelic-imbalance table per cell.
4. **Copy number / LOH** per cell (COBALT depth + phased germline BAF), combined per batch.
5. **Linked reads:** [Dioscuri](https://github.com/ToolsVanBox/Dioscuri) (successor of
   [Walker](https://github.com/ToolsVanBox/Walker)) classifies candidates as supported / intermediate / contradicted.
6. **SNVs:** random forest score (PTAprob) and a cutoff per cell; Dioscuri decides the calls it scores, PTAprob the rest;
   clonal rescue flags SNVs that pass in other cells of the batch.
7. **Indels:** exclude lists, homopolymer rule and Dioscuri.
8. **Outputs and reports:** PASS VCFs per cell, a summary table, a donor VCF, CNV tables and plots, Dioscuri and PostQC
   reports.

Diagrams: `docs/diagrams/` (one-page metro map, part by part with thresholds, the interface with ASAP).

## Run

Copy `configs/run-template.config` to `run.config`, edit section 1 (run_id, samplesheet, out_dir, ...), then
```bash
nextflow run main.nf -c run.config -profile hpc     # or -profile gcp
```
All thresholds are in `assets/thresholds.ini`; resources in `configs/resources.config`; images in
`configs/containers.config`. Tests: `tests/README.md`.

## Documentation

| What | Where |
|---|---|
| Every change since v1: what, why, how checked | `CHANGELOG.md` (newest first; last table = switches that restore earlier behaviour) |
| v1 vs 2.0 for the group | `docs/v1_vs_v2_summary_short.md`, `docs/v1_vs_v2_changes_explained.md`, `docs/v1_vs_v2_changes_technical.md` |
| Why 2.0 is faster | `docs/efficiency_lessons.md` |
| SNV VCF fields | `docs/PTATO_SNV_VCF_fields.pdf` |
| Phased BAF (CNV) | `docs/PHASED_BAF.md` |
| What moved to ASAP (callable genome, burden) | `docs/TRANSFER2ASAP_callable_burden_sensitivity.md` |
| Handover of 11 Nov 2026 (state then, pitfalls) | `HANDOVER.md` |
| Full reasoning and measurements (long) | `docs/PTATO_2.0.0_PLAN.md` |
