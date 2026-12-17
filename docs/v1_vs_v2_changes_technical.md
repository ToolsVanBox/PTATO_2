# PTATO v1 -> PTATO 2.0.0: what changes, for discussion

Written 2026-11-04, final numbers 2026-11-09, for a discussion with the group. No data or identifiers.
- **Data:** all numbers are aggregate counts from one test batch ("batch 02": 10 PTA cells + 1 normal, ~15x per
  cell).
- **Details:** commits and the switches that bring back the old behaviour are in `CHANGELOG.md` in the PTATO 2.0.0
  repository; the full reasoning is in `PTATO_2.0.0_PLAN.md`.

**Baseline ("v1")** = PTATO as it runs in production today: the v1 R scripts, SMuRF v3 with its current settings,
the same random-forest model. **"2.0.0"** = the rewrite (branch `phase-C`), not yet released.

## Summary

| Batch 02 | v1 settings | 2.0.0 (two runs) | Change |
|---|---|---|---|
| PASS SNVs | 14,429 | 19,304 / 18,853 | +31% to +34% |
| PASS indels | 3,587 | 3,444 | -4% |
| Walker-contradicted share of PASS SNVs | 0.318 [0.298-0.339] | 0.304 / 0.297 | about equal |

- **More SNVs, no loss of quality.** The extra SNVs come almost entirely from two changes: a realistic genotype
  quality threshold for cells (A1, +23%) and correct germline input for phasing and allelic balance (A5, +9%). The
  share of calls that linked reads contradict did not rise.
- **Fewer indels.** Most likely because population-common variants are now removed (A4).
- **Small effects.** The robust cutoff (A6) changes the result by -1.3%. The random-forest bug fix (A7) changed
  nothing on this batch.
- **Run-to-run noise.** Two runs of the same data differ by ~2-3% (A12); v1 reruns already did. This sets the
  margin for every comparison above.

Part A lists the changes that can change which variants are reported (the biology): the subject of the
discussion. Part B lists changes in speed, robustness and operation, which leave the calls unchanged. Part C says
what is still open.

---

## Part A - Biologically relevant changes

### A0. Overview

| # | Change | v1 | 2.0.0 | Effect on batch 02 | Status |
|---|---|---|---|---|---|
| A1 | Genotype quality for a heterozygous call in a cell | GQ >= 99 | GQ >= 20 | +23% PASS SNVs, lower Walker-contradicted share | decided (40 = fallback) |
| A2 | Site quality (QUAL) | fixed 100 | 110 - 10 x log10(N samples) | none at 10-11 samples | decided |
| A3 | Minimum variant reads in a carrier cell | none | 2 | -0.1% calls | decided (safeguard) |
| A4 | Population-common variants | kept (rsID only used for germline) | removed (gnomAD common allele) | not measured on its own (likely most of the -4% indels) | decided |
| A5 | Germline input for phasing, allelic balance, Walker | all germline variants | biallelic SNVs only | +8.7% PASS SNVs (+1.3% without one cell) | decided |
| A6 | PTAprob cutoff, cosine half | one computation | median of 25 noisy computations | -1.3% PASS SNVs; the unstable cell is now stable; one cell still flips | decided |
| A7 | Random-forest score written back to its variant | by row position (bug) | by genome position | none on batch 02 (no score changed) | done |
| A8 | Smaller correctness fixes in the R steps | - | fixed | none on batch 02 | done |
| A9 | Walker (linked reads) contradiction | intended filter, never applied | flag on the call, no filter | 5.9% of PASS SNVs flagged | decided |
| A10 | ResolveOME kits | no pre-filter | optional pre-filter | only when switched on | decided |
| A11 | Multi-allelic sites | not rescued | not rescued (measured, parked) | none | parked |
| A12 | Run-to-run reproducibility | reruns differ (phasing) | same; fix proposed | rerun of the same data: -2.3% PASS SNVs, 6 cutoffs move | open |
| A13 | Callable genome, burden | CallableLoci in PTATO, depth 8 | moves to ASAP (gVCF), depth 5 cell + normal | burden numbers change | proposal |

Unchanged:
- **The random-forest model** (`randomforest_v1.0.0`, not retrained).
- **The per-cell cutoff method:** a Walker half and a cosine-similarity half; their mean if the Walker precision is
  >= 0.5, else the cosine half alone. Still one cutoff per cell, nothing pooled across cells.
- **The indel filter:** a fixed 0.5 cutoff, the exclude list, and removal of C/T homopolymer insertions of 5+.

### A0b. End to end: v1 settings vs 2.0.0 (batch 02)

"v1 settings" = the 2.0.0 code at its first stage (phase A), which reproduces v1: SMuRF v3 settings, all germline
variants, v1 cutoff. "2.0.0" = the final code (phase C), in two runs: one reused the phasing of an earlier run, one
ran everything again.

| | v1 settings | 2.0.0 run 1 | 2.0.0 run 2 |
|---|---|---|---|
| SNVs scored (SMuRF calls) | 83,796 | 96,799 (+15.5%) | 96,799 |
| indels scored (SMuRF calls) | 5,884 | 4,676 (-20.5%) | 4,676 |
| PASS SNVs | 14,429 | 19,304 (+33.8%) | 18,853 (+30.7%) |
| PASS indels | 3,587 | 3,444 (-4.0%) | 3,444 (-4.0%) |
| Walker-contradicted share of PASS SNVs | 0.318 [0.298-0.339] | 0.304 [0.287-0.323] | 0.297 [0.280-0.316] |

Notes:
- **SNV gain:** it matches A1 and A5 together (+23.4% x +8.7% = +34%).
- **Indel loss:** most likely A4 (gnomAD common indels removed); not measured per change.
- **Walker share of the v1-settings run:** it uses the Walker files of a 2.0.0 run (that run did not publish its own),
  so it covers only the calls present in both. Indicative only.

### A1. Heterozygous genotype quality in a cell: GQ 99 -> 20 (SMuRF)
- **What.** A cell counts as carrying a variant only if its heterozygous genotype has GQ >= threshold. v1 required
  99, the maximum. At 15x many true heterozygous genotypes have GQ < 99, especially at depth 5-9.
- **Why.** Germline heterozygous sites are a truth set: they are present in the normal, so present in every cell
  (22.6 M cell-site pairs). The share of them passing the GQ rule:

  | | GQ 99 | GQ 60 | GQ 40 | GQ 20 |
  |---|---|---|---|---|
  | overall | 0.60 | 0.80 | 0.91 | 0.96 |
  | depth 5-9 | 0.15 | 0.53 | 0.82 | 0.91 |

- **Effect (after PTATO, each arm with its own cutoffs).**

  | | GQ 60 | GQ 40 | GQ 20 |
  |---|---|---|---|
  | PASS SNVs vs GQ 99 | +12.0% | +16.4% | +23.4% |
  | Walker-contradicted share of PASS calls (GQ 99: 0.349 [0.329-0.369]) | 0.301 | 0.280 | 0.290 |
  | low-burden cells | +18% | +30% | +36% |
  | high-burden cells | +4% | -0.4% | +7% |

  The gained calls look like true calls:
  - mutation profile cosine 0.85-0.87 to the PASS profile vs 0.29-0.35 to the FAIL profile;
  - Walker-contradicted 0.28.
- **Decision.** GQ 20, the same as ASAP's `GT_LowGQ`.
- **Discussion point.** GQ 40 gives the same quality within the intervals and ~7% fewer calls: the more
  conservative choice if a later batch looks less convincing.

### A2. Site quality adjusted for batch size (SMuRF)
- v1: QUAL >= 100 for every batch. 2.0.0: `110 - 10 x log10(N)`, which is ~100 at the current 10-11 samples (no
  change today) and ~90 at 100 samples. QUAL grows with the number of samples carrying evidence, so a fixed
  threshold becomes stricter in practice as batches grow.
- QUAL 30 was tested and rejected: +86-116% PASS, but the gained calls were 80% Walker-contradicted.

### A3. At least 2 variant reads in a carrier cell (SMuRF)
- New explicit rule. In v1 a single read could count at depth 5-6 (VAF 1/5 = 0.20 passes the 0.15 VAF threshold).
  Effect -0.1% of calls; kept as a safeguard.

### A4. Population-common variants removed (gnomAD)
- New: variants whose exact allele is common in gnomAD v4.1.1 genomes (faf95 >= 0.001; ASAP's `GNOMAD_COMMON`
  marker) get SMuRF FILTER `KnownVariant` and do not reach PTATO. Rationale: a population-common allele in one cell
  and not in the normal is far more likely an artefact or a germline miscall than a somatic mutation.
- Effect not measured on its own; likely most of the -4% PASS indels. **Discussion point:** is the threshold right,
  and do we want a per-cell contamination QC on these sites (designed, not built)?

### A5. Germline path on biallelic SNVs only
- **What.** The germline variants used for three things are now biallelic SNVs only:
  - phasing the genome (SHAPEIT);
  - computing allelic imbalance (a random-forest feature, see A12);
  - anchoring Walker's linked-read test.

  Before, multi-allelic sites were read as if they had one ALT allele (first allele only), which gave wrong
  heterozygosity and phase anchors.
- **Effect (batch 02).** PASS indels identical; PASS SNVs +8.7%. Without Cell_03 the change is +1.3%: most of it is
  one cell whose cutoff moved from 0.3625 to 0.4 (+1,423 calls). The gained calls were Walker-flagged 8.8% vs 3.4%
  for the calls in both runs: borderline calls let in by the cutoff shift. That led to A6.

### A6. A more robust cutoff (median of 25)
- **Problem.** The cosine half of the cutoff clusters the mutation profiles at cutoffs 0.1-0.8 and takes the mean
  of "cluster 3". In one cell it was unstable. Adding noise of sd 0.005 to the scores (far below any real effect)
  gave 0.3625, 0.375 or 0.3875 (in 3 / 4 / 13 of 20 tries). The cell's scores are dense there (~430 calls per
  0.0125), so the tiny input change of A5 moved its cutoff to 0.4.
- **Change.** The cosine half is computed 25 times on the scores plus noise (sd 0.005, fixed seed: reproducible),
  and the median is taken. Each computation is v1's method; the Walker half and the final rule are unchanged.
- **Effect (B3 -> B4, same phasing, so identical calls and scores).**

  | | before (B3) | after (B4) |
  |---|---|---|
  | PASS SNVs | 19,550 | 19,304 (-1.3%) |
  | PASS indels | 3,444 | 3,444 (identical) |
  | Walker-contradicted share of PASS | 0.307 [0.289-0.325] | 0.304 [0.287-0.323] |

  - **Cutoffs:** 7 of 10 cells move, by at most 0.025.
    - Cell_03: 0.4 -> 0.3875 (-574 calls). This is its most frequent value under noise.
    - Cell_07: 0.3625 -> 0.3875 (+523 calls).
  - **Gained calls are borderline:** Walker-flagged 7.7% [5.7-10.2] vs 3.8% for calls in both runs.
- **Reproducible? Partly** (second run with re-executed phasing, see A12).
  - Cell_03 gets 0.3875 in both runs, although ~27% of its scores differ slightly: the instability that B4
    targeted is solved.
  - Cell_07 flips between 0.3625 and 0.3875 (~520 calls). Its cosine clustering has two nearly equal solutions, and
    small score differences decide between them. A median cannot remove that.
  - **Discussion point:** report such cells as "cutoff uncertain" (the range of the 25 computations is in the log),
    or choose a rule for them?

### A7. Random-forest scores written back to the right variant (bug in v1)
- In v1, an SNV without a feature row (multi-allelic, or on a contig missing from the reference) was moved to the
  end of the table. The scores were then written back by row position, so every later SNV in that cell got its
  neighbour's score.
- Now matched by genome position. Such SNVs get no score, as intended, and are counted in the log.
- **Batch 02:** one cell has 7 such SNVs (Cell_01; the log of both final runs shows them). Its scores are identical
  with and without the fix for all 31,294 SNVs. So those 7 were the last records of the cell's file, with nothing
  after them to shift. No effect here; in other data the bug can mis-score many calls.

### A8. Smaller correctness fixes (no effect on batch 02)
- **Indel types:** a C/T insertion of 5+ bases (always filtered) could be assigned to another indel, the same
  row-order bug as A7.
- **PTAprob 0:** a score of exactly 0 was treated as missing, and a fallback model was used.
- **Cutoff edge cases:**
  - cells with few variants no longer stop the pipeline;
  - the Walker precision threshold is compared as a number (v1 compared text).
- Checked: cutoffs and PASS counts identical in all 10 cells.

### A9. Walker contradiction: a flag, not a filter
- v1 contained a line meant to remove calls that linked reads contradict (WS < 1), but its result was never used:
  no call was ever removed.
- 2.0.0 keeps that behaviour (no removal) but marks such PASS calls (`WalkerContradicted`, 5.9% of PASS SNVs in
  batch 02). Walker still informs the cutoff.
- **Discussion point:** should a flagged call be removed, or excluded from the burden?

### A10. Optional ResolveOME pre-filter
- For ResolveOME kits only (off by default): the Barcelona (Nadeu lab) artefact filter, ported with its rules
  unchanged. It removes sites with:
  - too few variant reads per strand;
  - median VAF < 0.15;
  - low read-start spread (kit v2: 20, v1: 10);
  - known RNA-editing positions.
- Germline sites are filtered too. Validated against the original: 1,420,533 removed sites in both.

### A11. Multi-allelic sites: unchanged, measured
- Still not rescued. Measured upper bound: ~7,000 extra cell-variant pairs (~+7% before PTATO). 92% of multi-allelic
  records involve germline alleles, and 13,806 sites carry two different alleles in cells (likely artefact
  hotspots). Parked: the random forest was never trained on such calls.

### A12. Run-to-run reproducibility: phasing (found 2026-11-09)
- **What phasing is for.** For each somatic variant in a cell, PTATO looks at the heterozygous germline SNPs within
  200 kb.
  - Phasing (SHAPEIT) says which of each SNP's two alleles sits on the same chromosome copy (haplotype).
  - PTATO then follows the read fraction of one haplotype along the region; the curve shows how unevenly PTA
    amplified the two copies there.
  - A true somatic variant sits on one copy, so its read fraction follows that curve. An amplification artefact
    usually does not.
  - The binomial p-value of the variant against the curve is a random-forest feature, so it feeds PTAprob.
- **What happens.** Two runs of the same data with the same code gave different results:
  - same calls, PASS indels and Walker results;
  - ~20% of SNV scores differ slightly (2-6% by more than 0.05);
  - 6 of 10 cutoffs move (up to 0.025; Cell_07 0.3875 -> 0.3625, -521 calls);
  - PASS SNVs -2.3%.
- **Cause (by elimination): SHAPEIT.** It is the only step that was re-executed in one run and reused in the other;
  every other re-executed step gave identical output.
  - SHAPEIT estimates the haplotypes by iterative random sampling. It phases all samples of the batch together on
    several threads (as in v1), and the result depends on the thread count and order.
  - Where the phase of a few SNPs differs between runs, the haplotype curve moves a little. That changes the
    p-value of nearby variants, then their PTAprob, and for variants near the cutoff, PASS/FAIL.
  - v1 has the same behaviour, so v1 reruns also differed.
- **Proposed fix:** a fixed seed and a fixed thread count for SHAPEIT. First a quick test outside the pipeline
  (the same chromosome phased repeatedly), then two pipeline runs that must be identical.
- **Discussion point:** per cell, results move by up to ~500 calls between reruns. Judge differences with that
  margin in mind. The fix makes reruns reproducible, but does not remove the underlying uncertainty: an equally
  valid phasing could have given the other result.

### A13. Callable genome and burden move to ASAP
- In v1 the callable genome (GATK 3 CallableLoci: depth >= 8, cell only, maximum 100) was used only in the post-QC
  report: a bar plot and an `SNV_burden` column (PASS SNVs / callable fraction).
- Decided: PTATO no longer computes it. ASAP derives it from its per-sample gVCFs and computes the burden
  downstream. The gVCF depth is HaplotypeCaller's depth, which is the same depth SMuRF filters on.
- Proposed rules: depth 5-100 in the cell **and** in the normal; minus SMuRF's blacklist and reference N;
  autosomes only.
  - The normal's earlier standard was depth 10; 5 is used for now and may become stricter.
  - The maximum stays, because with excess coverage GATK and SMuRF often do not call a variant.
- **Discussion point: sensitivity.** The callable fraction corrects for coverage only. A cell with poor
  amplification also misses more mutations inside its callable genome.
  - Germline heterozygous sites (present in every cell) measure that loss per cell.
  - The Walker-confirmed calls measure what PTATO's filter removes.
  - Proposal: report a sensitivity-corrected burden next to the v1-style burden and compare cells.
  - See `TRANSFER2ASAP_callable_burden_sensitivity.md`.

### A14. New outputs (information only, no change to calls)
- A donor VCF with, per cell: PTAprob, PASS/FAIL, Walker score and flag, and each cell's cutoff.
- A per-batch summary table: SMuRF calls, cutoff halves and PASS counts per cell.

### Questions for the discussion
1. GQ 20 or the more conservative 40 (A1)?
2. Is the gnomAD common-variant removal as intended (A4)? Add a contamination QC?
3. Walker-contradicted calls: keep flagged, remove, or leave out of the burden (A9)?
4. Cells whose cutoff flips between two values (A6, Cell_07): flag them as "cutoff uncertain", or choose a rule?
5. Make phasing reproducible (A12)? How large a margin do we accept between reruns?
6. Burden in ASAP: depth rules for the normal (5 now, 10 before), and a sensitivity-corrected burden (A13)?
7. Multi-allelic rescue: stay parked (A11)?
8. Release criterion: is batch 02 enough, or a second batch first (Part C)?

---

## Part B - Optimisation and operation (calls unchanged)

| Area | Change |
|---|---|
| Workflow | Rewritten in current Nextflow (strict syntax) in the ASAP layout: one thresholds file, one image per tool (versions aligned with ASAP), run template, retry ladder by failure type. Start-up checks of the samplesheet (one VCF, one normal, all BAM samples in the VCF), thresholds and every resource file |
| SMuRF v4 | Rewritten on pysam (replaces the unmaintained PyVCF). Identical output to production at the old settings (7.1 M records, all 10 per-cell VCFs). Per-cell split, blacklist option and settings file built in. Faster |
| Blacklist | Fetal and MSC blacklists merged into one file (15.7 M positions, none lost); loaded once |
| Walker | Each cell's task reads only its own BAM (it ignored the others anyway). Confirmed: identical output in all 10 cells |
| Cutoff speed | The 25 cosine computations (A6) are counted from precomputed mutation types, self-checked against MutationalPatterns; 25 take about as long as v1's single one |
| GCP | Disk sized from the input files, images without ENTRYPOINT, resource files checked at start, BAMs copied only where needed |
| Outputs | Agreed folder structure, batch name in every file name; intermediate and germline files only when switched on (germline needs consent); software versions and thresholds logged per run |
| Callable genome | Removed from PTATO: no GATK 3 CallableLoci (v1: up to 8 h per cell); see A13 |
| Testing | Synthetic test suites for the R steps, SMuRF and the tools; stub tests of the wiring; comparison tools for runs (counts only) |

Every biological change in Part A has a switch that restores the v1 behaviour, for before/after comparisons
(`CHANGELOG.md`, last table).

---

## Part C - Status of the evidence

| Measured on batch 02 | Not yet measured / open |
|---|---|
| End to end, v1 settings vs 2.0.0, two runs (A0b) | A second batch (other burden / quality profile), to confirm A1 and A6 |
| Each change separately: A1, A3, A5, A6, A7, A8, A9 | A4 (gnomAD) on its own: only with an extra run, `gnomad_annotation = false` |
| Run-to-run noise (A12) | The phasing fix (A12) and two identical runs after it |
| SMuRF v4 = production at the old settings; Walker per cell = identical | The v1-settings run is the 2.0.0 phase-A code (reproduces v1), not the production output itself |
