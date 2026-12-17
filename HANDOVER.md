# PTATO 2.0.0 - handover (2026-11-11)

> **Dated document (state of 11 Nov 2026).** Since then: SMuRF v5.0.0, SHAPEIT5, Dioscuri (replaces Walker), CNV / LOH
> calling, clonal rescue and PostQC were added, and the GCP runs were confirmed. Current state: `README.md` and
> `CHANGELOG.md`. Sections 2 (running) and 7 (pitfalls) are still useful; image versions and open items here are outdated.

State of the PTATO 2.0.0 rewrite at handover:
- what is done and how it was checked;
- what is still open;
- how to run and test it.

No data or identifiers in this repository. Test data is synthetic.

## 1. Where everything is

| What | Where |
|---|---|
| PTATO 2.0.0 code | this repository (`ToolsVanBox/PTATO_2`), branch `dev/ptato-2.0` (= the former working branch `phase-C`) |
| SMuRF v4 (used by PTATO 2.0.0) | `ToolsVanBox/SMuRF`, branch `pysam-port`, tags `v4.0.0` and `v4.0.1` (4.0.1 = 4.0.0 code; image without ENTRYPOINT for Google Cloud) |
| Every change: what, why, result, how checked, commit | `CHANGELOG.md` (newest first; last table = switches that restore the old behaviour) |
| Full reasoning, all measurements, decisions | `docs/PTATO_2.0.0_PLAN.md` (working document; long) |
| v1 vs 2.0.0 for the group | `docs/v1_vs_v2_summary_short.md` (1 page), `docs/v1_vs_v2_changes_explained.md` (per change, for non-specialists), `docs/v1_vs_v2_changes_technical.md` (technical) |
| What moves to ASAP (callable genome, burden, sensitivity) | `docs/TRANSFER2ASAP_callable_burden_sensitivity.md` |
| Tests | `tests/README.md` |

Branches:
- **Development history:** the working branches `smurf-v4`, `resolveome`, `phase-B1` ... `phase-B4`, `phase-C` were
  stacked. `dev/ptato-2.0` contains all of them, so nothing else needs to be merged.
- **Not merged, on purpose:** `phase-D-callable`, a mosdepth-based callable genome. It was dropped because the
  callable genome moves to ASAP (see section 4).

## 2. Running and testing

**Real runs** (HPC: SLURM + Singularity; GCP: Google Batch + Docker):
```bash
cp configs/run-template.config /path/to/run/run.config     # edit section 1 (run_id, input, out_dir, ...)
nextflow run /path/to/PTATO_2.0.0/main.nf -c run.config -profile hpc     # or -profile gcp
```
- **Input:** a samplesheet (`assets/schema_input.json`). One row per BAM, with exactly one `sample_type normal`, and
  one VCF row whose sample name equals `run_id`. The BAM sample names must be the VCF columns.
- **Settings:** all thresholds are in `assets/thresholds.ini` (SMuRF's settings too). Use another copy with
  `params.thresholds_ini`; the copy used is written to `<out_dir>/log/`.
- **Resources:** under `resource_dir` (set by the profile), paths in `configs/resources.config`. Every file is checked
  at start-up.
- **Images:** one per tool, in `configs/containers.config`. On GCP the lab images (`ptato_r:1.3.3`, `smurf:4.2.0`,
  `dioscuri:1.0.0` (since 2026-12-02; was `walker`), `gatk4-lite`) must be in the Artifact Registry
  (`artifact_registry_path`), **without ENTRYPOINT**.
- **Outputs:** `<out_dir>/` (the output folder itself, as in ASAP; since 2026-12-09 there is no `<run_id>` folder):
  - `qc/pre`;
  - `ptato/`: summary table, donor VCF, intersect;
  - `ptato/snvs/<cell>/`, `ptato/indels/<cell>/`;
  - `intermediate/` and `intermediate/germline/`: only with `publish_intermediate` / `publish_germline`. Germline
    data needs consent.

**Tests** (no real data):
- **Nextflow wiring:** `nextflow lint .` and the stub run, with and without `-c tests/run_config_check.config`
  (see `tests/README.md`). Every module has a `stub:` block.
- **R scripts:** `tests/run_R_tests.sh`, ~2 min. It needs VariantAnnotation, MutationalPatterns, BSgenome hg38 and
  randomForest, e.g. inside the `ptato_r` image.
- **Python tools:** `python3 tests/tools/test_*.py`.
- **SMuRF:** `pytest tests` in the SMuRF repository (synthetic equivalence tests against v3).

**Comparing two runs** (counts only, no variant positions):
- `tools/compare_runs.py`: per cell PASS calls, cutoffs, Walker.
- `tools/gained_lost.py`.
- `tools/score_diagnostics.py`: score change vs cutoff change.
- `tools/compare_ptaprob.py`.
- `tools/rf_fix_check.py`.
- `tools/cutoff_stability.R`.

## 3. Status: done

**Done and checked on real data** (one test batch: 10 cells + 1 normal, ~15x):

| Change | Result | Check |
|---|---|---|
| Rewrite in current Nextflow (strict syntax, ASAP layout, start-up checks, outputs with batch name) | none | full runs on HPC |
| SMuRF v4 (pysam) | none at old settings | identical to production: 7.1 M records, all 10 per-cell VCFs |
| Cell heterozygous GQ 99 -> 20 | +23% PASS SNVs, lower Walker-contradicted share | GQ comparison 99/60/40/20 + germline truth set |
| Site QUAL batch-adjusted, min. 2 variant reads, gnomAD common variants removed | none / -0.1% / not measured on its own | as part of the end-to-end comparison |
| Germline path on biallelic SNVs only | +8.7% PASS SNVs | before/after |
| Robust cutoff (median of 25) | -1.3% PASS SNVs; the unstable cell is now stable | before/after + rerun |
| RF scores matched by position (v1 bug) | none on this batch | log + identical scores |
| R correctness fixes (indel types, PTAprob 0, cutoff fallbacks) | none on this batch | old vs new scripts on the same files |
| Walker per cell with one BAM | none | identical Walker VCFs in all cells |
| Walker-contradicted calls flagged (`INFO/WalkerContradicted`) | flag only | 5.9% of PASS SNVs |
| ResolveOME pre-filter (optional, off by default) | only when switched on | identical removed sites vs the original filter |
| New outputs: donor VCF, summary table | new files | totals match `compare_runs.py` |

**End to end** (v1 settings vs 2.0.0, same batch):
- PASS SNVs 14,429 -> 19,304 / 18,853 (two runs; +31-34%);
- PASS indels 3,587 -> 3,444 (-4%);
- Walker-contradicted share about equal (0.318 -> 0.30).

**Done, checked on synthetic data / stub runs only:**
- **GCP-specific:**
  - disk sizing from the input files;
  - images without ENTRYPOINT;
  - start-up resource checks.

  A complete GCP run with the final code has **not yet been confirmed**. On GCP, SMuRF and the exclude list were
  fixed, but the final run result was not reported back.
- **`walker:2.2.0` in the Artifact Registry** must be the rebuilt image without ENTRYPOINT (same tag). Check this
  before the first GCP run.

## 4. Decided, but done elsewhere (ASAP)
- **Callable genome, mutation burden and its sensitivity correction:** removed from PTATO. ASAP computes them
  downstream from its per-sample gVCFs. Six questions for the ASAP owner are open; see
  `docs/TRANSFER2ASAP_callable_burden_sensitivity.md`.
- **ASAP's re-genotyping script:** it reads PTATO's filtered VCFs, so it needs a path pattern for the 2.0.0 folder
  layout (`<out_dir>/ptato/snvs/<cell>/*.snvs.ptato.filtered.vcf.gz`). To agree in ASAP's `INTERFACE.md`.

## 5. Open: to do (in order of priority)

| # | Item | Why | Notes |
|---|---|---|---|
| 1 | **Reproducible phasing** | Two runs of the same data differ (~20% of scores slightly, 6 of 10 cutoffs, -2.3% PASS SNVs). Cause by elimination: SHAPEIT (`--thread ${task.cpus}`, all samples together; result depends on the thread count) | Give SHAPEIT a fixed `--seed` and a fixed thread count (`modules/local/ShortVariants/ShapeIt_4_2_2/main.nf`). Test first: one chromosome phased repeatedly at 1 and 4 threads, compare md5. Then two pipeline runs must be identical |
| 2 | **Second test batch** | All real-data results come from one batch | Confirm GQ 20 (fallback 40) and the cutoff change on a batch with another burden / quality profile |
| 3 | **A complete GCP run** with the final code | See section 3 | Verify the Walker image (no ENTRYPOINT) first |
| 4 | **Merge to `main` and release** | After 1-3 | Tag a version; update the images |
| 5 | **Post-QC report** | Not yet ported (`bin/PostPTATO_QC_report.R` is the v1 copy) | Port without the callable plot and burden columns (they move to ASAP) |
| 6 | **CNV** | Rebuild; image versions differ between HPC and GCP | Fix `FilterCobalt` argument quoting; align versions |
| 7 | **SV (GRIDSS)** | Not yet in 2.0.0 | Resources are already in `resources.config` |
| 8 | gnomAD filter effect on its own (optional) | The only change not measured separately | One extra run with `gnomad_annotation = false` |
| 9 | Speed | | SMuRF chunked like ASAP; allelic-imbalance script reading the germline VCF once per chromosome. Outputs must stay identical |
| 10 | Chromosome naming (`1` vs `chr1`) | The lab uses `1`; other users may use `chr1` | Feature tables drop "chr" while the VCF keeps it, so the RF matching fails silently on chr-named data; also the ResolveOME filter. Make every step name-agnostic, with a test |
| 11 | **Dioscuri: image and first run** (switched 2026-12-02, see `CHANGELOG.md`) | Not yet run end to end | Build and push `dioscuri:1.0.0` (Dioscuri repository Dockerfile; Docker Hub + Artifact Registry). First run: per cell `pass_*_rescued`, `dioscuri_removed_*`, purity warnings; compare PASS, burden and signatures with the Walker-era run; report the two error rates (Dioscuri-decided calls ~10% expected FDR; the rest by the PTAprob cutoff) |
| 12 | **Indel PASS rule** | Indels never had a per-cell cutoff: PTAprob is 0/1 (exclude lists), fixed 0.5; only Dioscuri's contradicted class now removes indels | Measure the contradicted share of PASS indels in the first run; decide whether unscored / intermediate indels need more (e.g. homopolymer context) until an indel model exists |
| 13 | **Walker leftovers** | Not wired, still read Walker output | `bin/PostPTATO_QC_report.R` + `bin/functions/PTATOplus.R` (Post-QC port, item 5), `tools/compare_runs.py`, `tools/gained_lost.py`, `tools/cutoff_stability.R`, `tools/compare_ptaprob.py`: switch to DSC / PASS_BASIS |
| 14 | Later | | random-forest retraining subworkflow; indel model; SHAPEIT5 / bedtools upgrades; multi-allelic rescue (measured, parked: at most ~7% more pairs, many artefact hotspots); a per-cell contamination QC on gnomAD sites (designed) |

Small cleanups:
- The `gcp` profile has the resources bucket as its default `resource_dir`: better set it in run.config only. It
  was there from the first commit, so it is not newly exposed.
- `SMuRF/config.ini` still has the old defaults and old blacklist paths. PTATO passes its own settings
  (`thresholds.ini [SMuRF]`) and the merged blacklist, so this is cosmetic.
- The indel genotype-quality thresholds and the normal's thresholds were not tested; they are unchanged (99).

## 6. Decisions still open for the group
(see `docs/v1_vs_v2_changes_explained.md`, section 6)
1. Cell genotype quality: 20 (chosen) or the more conservative 40?
2. gnomAD threshold (0.1% in some population group) and a contamination check?
3. ~~Walker-contradicted calls: keep flagged, remove, or leave out of the burden?~~ Decided 2026-12-02: Dioscuri
   decides the calls it scores (supported PASS, contradicted not PASS; `[PTATO] dioscuri_override`).
4. Cells whose cutoff flips between two values: flag as "cutoff uncertain", or choose a rule?
5. Normal's minimum depth for the callable genome (5 now, 10 before) and a sensitivity-corrected burden (ASAP)?
6. Release criterion: a second batch first?

## 7. Pitfalls we ran into (read before changing or comparing)
- **Config read order.** A value or closure in `params` inside `modules.config` is evaluated when that file is
  read, i.e. before `run.config`.
  - Read run.config switches inside a closure (`saveAs`, task directives), not in `enabled:`.
  - Command-line booleans arrive as strings: use `.toString().toBoolean()`.
- **Every task runs with `set -euo pipefail`.** Pipes that stop reading early (`grep -m1`, `head`) need
  `(cmd || true) |`.
- **`bin/` scripts must be committed executable** (git mode 100755). A stub run does not catch a missing bit; a
  real run fails with exit 126.
- **Stub runs never execute script blocks.** Test a changed command for real (a throwaway `main.nf` without
  containers works for R / Python steps).
- **Google Batch:**
  - every input is copied to the task VM, so `disk` must be sized from the inputs;
  - a full disk leaves no `.command.err`; look at the Batch job events instead;
  - an image ENTRYPOINT breaks the task command.
- **`-resume` and comparisons.**
  - `-resume` without a name uses the latest run in that launch directory; give the run name to reuse a specific
    cache (`nextflow log` lists them).
  - Changing `thresholds.ini` re-runs SMuRF and everything after it. Changed `bin/` scripts are detected
    (Nextflow >= 26.04).
- **Comparing runs.**
  - Always publish into a **fresh `out_dir`**: files left over from an earlier run in the same folder made one
    comparison meaningless.
  - Give the comparison tools the published `<out_dir>` folder, not a launch directory that contains
    `work/`.
  - Reruns differ by ~2-3% until item 1 of section 5 is fixed.
