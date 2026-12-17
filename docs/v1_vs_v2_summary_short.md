# PTATO 2.0: what changed and what it does (short version)

Tested on one batch: 10 single cells + 1 bulk normal, ~15x per cell. Numbers are counts over all cells.
The full version with details is in `v1_vs_v2_changes_technical.md`.

## Overall result (old PTATO vs PTATO 2.0, same batch)
- **SNVs passing PTATO:** 14,429 -> about 19,000 (**+31 to +34%**).
- **Indels passing PTATO:** 3,587 -> 3,444 (**-4%**).
- **Quality of the calls:** unchanged. The share of calls contradicted by linked reads (Walker) stays at ~0.30.
- **Rerunning the same data** gives ~2-3% different numbers. This was already the case in the old PTATO (see 8).

## Changes that affect the results

**1. Lower genotype-quality threshold for calling a variant in a cell (GQ 99 -> 20)**
- Why: at 15x coverage, many real variants never reach the maximum quality score of 99. Tested on known
  (germline) variants: GQ 99 found 60% of them, GQ 20 finds 96%.
- Result: **+23% SNVs**, with fewer calls contradicted by linked reads (0.35 -> 0.29). The extra calls have the same
  mutation profile as the existing good calls.
- Option: GQ 40 is more conservative: the same quality, ~7% fewer calls.

**2. Common population variants are now removed (gnomAD)**
- Why: a variant that is common in the population and seen in one cell but not in the normal is almost never a
  real somatic mutation.
- Result: most likely the **-4% indels**; not measured on its own.

**3. Only clean germline variants are used as reference points (simple SNVs, no multi-allelic sites)**
- Why: germline variants are used to estimate how unevenly each region was amplified, and for the linked-read
  check. Sites with more than one alternative allele were read incorrectly.
- Result: **+9% SNVs**, mostly in one cell; +1% in the other cells.

**4. A more stable per-cell cutoff**
- Why: in some cells the cutoff could jump between nearby values on tiny changes in the input, adding or removing
  hundreds of calls.
- Change: the cutoff is now calculated 25 times with a small random variation, and the middle value is used.
- Result: **-1.3% SNVs** overall. The cell that jumped before is now stable. One other cell still switches between
  two values, so its cutoff is genuinely uncertain.

**5. At least 2 reads supporting the variant in a cell**
- Result: -0.1% calls. A safety rule.

**6. Site-quality threshold now scales with the number of samples**
- Result: no change at the current batch size (~11 samples); it keeps larger batches from becoming stricter.

**7. Bug fixes in the scripts**
- Fixed:
  - scores could end up on the wrong variant;
  - indel types could be mixed up;
  - a score of exactly 0 was treated as missing.
- Result: **no effect on this batch**, but they can matter in other data.

**8. Rerunning the same data gives slightly different results (found during testing, also in the old PTATO)**
- Cause: the step that decides which germline variant sits on which chromosome copy (phasing) uses random sampling.
- Result: ~2-3% different calls per rerun, up to ~500 calls in one cell.
- Plan: fix the random seed so a rerun gives exactly the same result.

## Changes in what you get (no effect on the calls)
- **Linked-read check is now shown, not hidden.** The old PTATO intended to remove calls contradicted by linked
  reads, but never did. PTATO 2.0 still keeps them but marks them (~6% of passing SNVs).
- **New output files:**
  - one VCF with all cells together (score, pass/fail and linked-read result per cell);
  - one summary table per batch.
- **Optional filter for ResolveOME kits** (off by default), the same rules as the Barcelona group's filter.
- **Mutation burden and callable genome move to ASAP.** They are calculated after all analyses, from files ASAP
  already makes, so PTATO no longer runs a slow coverage step (up to 8 h per cell).

## Changes for speed and reliability only (same calls)
- Rewritten in the same style as ASAP, with settings in one file.
- Faster: SMuRF was rewritten (same results) and the linked-read step reads one BAM per cell instead of all.
- Works on both the HPC and Google Cloud, with checks at start-up so missing files are caught early.
- Every change can be switched off to get the old behaviour back.

## For discussion
- Genotype quality 20, or the more conservative 40?
- Calls contradicted by linked reads: keep them marked, or remove them?
- How to report a cell whose cutoff is uncertain?
- Fix the phasing randomness (proposed: yes).
- Test on a second batch before release?
