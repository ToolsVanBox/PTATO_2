# Transfer to ASAP: callable genome from the gVCF, mutation burden and its sensitivity

Written by the PTATO side, 2026-11-04, for the ASAP owner. No data or identifiers. Evidence labels as in
`README.md`: `[code-read]` = read in the code, `[tested]` = run on synthetic data, `[proposal]` = not built yet,
`[to check]` = must be confirmed on a real file or run.

**Summary.** PTATO needs one number per cell from the callable genome: the callable fraction, which is the
denominator of the mutation burden. PTATO v1 computed it with GATK 3 CallableLoci on every BAM (up to 8 h per cell).
ASAP already writes a gVCF per sample, and a gVCF has the depth and genotype quality of every base. The callable
genome can therefore be read from the gVCF with `bcftools query`, without reading any BAM again.

**Decisions (2026-11-04):**
- **The callable genome moves to ASAP entirely.** ASAP computes the callable fraction per cell from the gVCFs. PTATO
  computes no callable genome: CallableLoci was removed from PTATO 2.0.0 (commits `9463dc2`, `c577989`), and the
  mosdepth version on branch `phase-D-callable` is dropped, not merged.
- **No callable BED files.** The gVCF already holds the same information, and anything that needs callability at a
  position can query the gVCF directly (section 5).
- **The mutation burden moves to ASAP too.** The burden (PASS calls / callable fraction) is a downstream summary that
  can be made once all analyses are done. It belongs in ASAP's summary after PTATO, not in PTATO. PTATO reads nothing
  from ASAP for it; it only publishes the results that summary needs (section 3).

## 1. Where the callable genome is used in PTATO

PTATO v1 `[code-read]`: GATK 3 CallableLoci (`--minBaseQuality 10 --minMappingQuality 10 --minDepth 8
--minDepthForLowMAPQ 10 --maxDepth 100`) -> `AutosomalCallableLoci.R` (autosomal bp per state, `Freq` = share of the
non-N bases) -> **only** `PostPTATO_QC_report.R`, which uses the CALLABLE fraction for:
1. the bar plot of the callable fraction per cell (report page 1), and the sample legend of page 1, which is built
   from the same table;
2. the columns `CallableLoci` and `SNV_burden` (= PASS SNVs / callable fraction) of the post-QC text table.

The callable genome plays no part in calling or filtering: SMuRF, the random forest, the cutoff and the filters do
not read it. `plotCallableLoci()` in `PTATOplus.R` is defined but never called. A side effect in v1: the report
merges the tables with inner joins, so a cell without a callable file drops out of the post-QC table and the legend.

PTATO 2.0.0: no callable genome and no burden (removed). When v1's post-QC report is ported, it leaves out the
callable bar plot and the `CallableLoci` / `SNV_burden` columns; they belong in ASAP's downstream summary.

So the suspicion is right: it is a QC plot plus a burden column. That is why a cheaper source is acceptable,
provided the numbers agree (section 4).

## 2. Callable genome from the gVCF `[proposal]`

What ASAP writes `[code-read]`:
- HaplotypeCaller `-ERC GVCF` per interval shard on the recalibrated BAMs; the shards are merged into one gVCF per
  sample (`publish_gvcf = true` by default, published to `<out_dir>/gvcf`);
- calling intervals = `interval_list_discovery` (whole genome);
- no `--gvcf-gq-bands`, so GATK's default bands apply (every GQ from 1 to 60, then 70, 80, 90, 99) `[to check]`
  on one gVCF header.

What a gVCF record has (GATK 4):
- reference blocks: `INFO/END`, `FORMAT GT:DP:GQ:MIN_DP:PL`. `MIN_DP` = lowest depth in the block, `DP` = median
  depth, `GQ` = lowest GQ in the block. A block holds positions whose GQ falls in the same band, and its depth may
  vary within the block;
- variant sites: `FORMAT/DP` (and AD, GQ) of that position.
- **Depth here is HaplotypeCaller's depth** (its read filters: mapping quality >= 20, no duplicates). It is the same
  depth SMuRF checks against `coverage`, so the callable genome and the calls follow the same rule. mosdepth and
  CallableLoci can only approximate this.

Extraction, per sample (bcftools, plus `bedtools merge`):
```
# columns: chrom, 0-based start, end, DP (block median / site depth), MIN_DP (blocks only, "." at variant sites)
bcftools query -f '%CHROM\t%POS0\t%END\t[%DP]\t[%MIN_DP]\n' <sample>.g.vcf.gz \
| awk -v lo=5 -v hi=100 'BEGIN{OFS="\t"}
    { d = ($5 == "." ? $4 : $5); m = ($4 == "." ? 0 : $4)      # minimum depth: MIN_DP in blocks, else DP
      s = (d == "." || d == 0) ? "NO_COVERAGE" : (d < lo ? "LOW_COVERAGE" : (m > hi ? "EXCESSIVE_COVERAGE" : "CALLABLE"))
      if ($1 == c && $2 <= e && s == st) { if ($3 > e) e = $3; next }     # extend the run of one state
      if (c != "") print c, b, e, st
      c = $1; b = $2; e = $3; st = s }
    END { if (c != "") print c, b, e, st }' \
> <sample>.states.bed      # temporary, inside the task; summed per cell, not published
```
The awk step was checked on synthetic `bcftools query` lines `[tested]`; the whole command on a real gVCF is
`[to check]`. A deletion's record can overlap the next reference block; such overlaps are a few bp and are merged by
PTATO per state.
- `%END` is `INFO/END` for blocks and the end of REF for variant records, so the columns are BED intervals directly.
- The state stream is an intermediate (a pipe, or a temporary file in the task), not a published file. ASAP then
  does the rest per cell: CALLABLE in the cell **and** in the normal, minus SMuRF's blacklist positions and
  reference N, autosomes only, and the fractions (section 3). The interval logic exists, tested on synthetic data, in
  `callable_territory.py` on PTATO's dropped branch `phase-D-callable` (intersect / subtract / N regions /
  hand-computed test). ASAP can reuse it.
- Cost: one pass over a file of a few GB, instead of reading a ~30-50 GB BAM again. The size and run time of a
  15x cell gVCF are `[to check]`. On GCP it also saves copying BAMs to a VM.

Limits:
1. **Maximum depth is approximate.** Blocks are split by GQ band, not by depth. Only the median `DP` of a block is
   known, so "depth <= 100 at every base" can only be applied per block, on the median. Positions with excess
   coverage are rare and short at 15x; the difference is expected to be small `[to check]`. The maximum stays (100,
   PTATO decision 2026-11-04): with excess coverage, GATK and SMuRF often do not call a variant there.
2. **Minimum depth per block is strict.** `MIN_DP` is the block's minimum, so a block with one position below 5 is
   counted as entirely below 5. This is conservative. The default GQ bands keep blocks short, which limits the effect.
3. **Regions without a record.** Bases outside the calling intervals have no gVCF record; they count as not
   callable. Reference N is removed on the PTATO side.
4. **The gVCF must exist.** `publish_gvcf` must stay on for batches that go to PTATO. Older batches without a gVCF
   have no callable fraction unless ASAP is rerun up to the gVCF (or their v1 CallableLoci files are used).
5. **Option (to decide): genotype quality instead of depth alone.** A reference block's `GQ` is the confidence that
   the base is homozygous reference, which is what "callable" means. `GQ >= 20` (the same as SMuRF's
   `sample_gq_heterozygous`) needs roughly 7 or more reads. It would tie the callable genome to SMuRF's GQ filter as
   well as its depth filter. Default proposal: depth only (5-100, as decided), with `GQ` as a later option.

Depth rules agreed on the PTATO side (2026-11-04), to be shared:
- cell: 5-100 (SMuRF `coverage` = 5);
- normal: 5-100. The normal is sequenced at ~30x vs ~15x per cell, and the earlier standard for the normal was 10.
  5 is used for now; this may become stricter later (`normal_min_depth` in `thresholds.ini [CallableLoci]`);
- everything excluded from the calls is also excluded from the callable genome: SMuRF's blacklist, any
  `exclude_stratification` labels if switched on, and non-autosomes.

## 3. Downstream summary in ASAP: callable genome and burden `[proposal]`

ASAP's summary runs after PTATO, e.g. next to re-genotyping (stage 3), which already reads PTATO's output.

| Item | Proposal |
|---|---|
| Callable genome | per cell from the gVCFs (section 2): `cell_callable_fraction` (cell alone, as v1) and `callable_fraction` (cell AND normal, minus blacklist and N, autosomes), plus bp per state for a QC plot. No BED files |
| Thresholds | ASAP parameters, defaults: cell 5-100, normal 5-100 (`normal_min_depth`: earlier standard 10), depth from the gVCF. The minimum must stay equal to SMuRF's `coverage` (INTERFACE thresholds table; PTATO publishes the thresholds it used as `log/<run>.thresholds.ini`) |
| Blacklist | ASAP subtracts the same SMuRF blacklist PTATO gives SMuRF (merged fetal + MSC positions; shared resource, column 2 = 0-based position). Any SMuRF `exclude_stratification` labels switched on later must be subtracted too |
| Burden | per cell: autosomal PASS SNVs (and indels) / `callable_fraction` = calls extrapolated to the whole autosomal genome (v1's post-QC definition) |
| What PTATO provides (already published) | per cell `ptato/snvs/<cell>/<run>.<cell>.snvs.ptato.filtered.vcf.gz` and `ptato/indels/<cell>/...indels.ptato.filtered.vcf.gz` (PASS calls); `ptato/<run>.ptato_summary.tsv` (PASS counts, cutoffs, Walker flags; counts over all chromosomes, so ASAP counts the autosomal calls itself from the VCFs); `<run>.<cell>.ptatotable.txt` and `.ptaprobcutoff.txt` (Walker precision / recall per cutoff and the cell's cutoff, for the Walker recall in section 5) |
| Shared file | add rows to `INTERFACE.md` (section 2 for the gVCF use, section 3 for PTATO outputs read by the summary) once agreed |

## 4. Check before switching `[proposal]`

On the small test batch, compare per cell:
- gVCF route vs GATK 3 CallableLoci (v1's tool, same thresholds);
- gVCF route vs mosdepth.

Cheapest check: batches already run with PTATO v1 have `<cell>.callableloci.autosomal.txt` (GATK 3 CallableLoci).
Run the gVCF route once with v1's thresholds (minimum depth 8, cell only) and compare the CALLABLE fraction per cell,
with no GATK 3 rerun. v1's mapping-quality 10 and base-quality 10 filters cannot be copied (the gVCF depth uses
HaplotypeCaller's filters), so a small offset is expected. For a per-base comparison (Jaccard), `callable_territory.py
compare` (branch `phase-D-callable`) reads two state BEDs. Proposed acceptance: fraction difference < 0.01 per cell.

## 5. Sensitivity of the burden (discussion, for both sides)

**Why.** The burden (PASS calls / callable fraction) assumes that every true mutation in the callable genome is
found. In a 15x PTA cell that is not true:
- **Sampling and amplification.** At 5-10 reads, one allele can be under-amplified, or only one variant read is
  sampled while SMuRF needs 2.
- **Quality filters.** GQ, VAF and other thresholds remove some true calls.
- **PTATO's filter.** The PTAprob cutoff also removes some true calls.

The loss differs per cell (amplification quality). A poor cell then shows a lower burden than a good cell with the
same true burden. The callable fraction corrects for coverage only, not for these losses.

**Germline heterozygous sites as a built-in control.** Sites that are clearly heterozygous in the normal (30x, high
GQ) are present at one copy in every cell, just like a somatic mutation, in the same cell with the same amplification.
Per cell:
- sensitivity = the share of those sites, inside the cell's callable genome, that the cell "calls" with the same
  rules as somatic calls (depth, >= 2 variant reads, VAF, GQ);
- corrected burden = PASS / (callable fraction x sensitivity).

SCAN2, a single-cell PTA caller, estimates sensitivity from germline heterozygous SNPs in the same way.

**What it does not cover.** PTATO's random forest (PTAprob) is never applied to germline sites, so germline
sensitivity misses the loss from the PTATO filter. An estimate of that loss exists already: the Walker-confirmed true
calls (linked reads, WS >= 1000). The share of them that PASS is the recall at the cell's cutoff; `ptatoCutoff` computes
this table per cell. It rests on few variants, all close to germline SNPs, so it is rough. Possible total:
sensitivity = germline-het sensitivity x Walker recall.

**Caveats.**
- Germline het sites are biased towards well-mappable regions. Restricting them to the callable genome limits this.
- Sites in segmental duplications or CNV regions should be left out (CNV status per cell is not known yet).
- Clustered sites near each other are not independent. This only affects the error margin, not the estimate.

**Where it would be computed.** In ASAP's downstream summary, next to the burden. ASAP has what it needs:
- the joint VCF with the germline genotypes of every cell and the normal;
- the gVCFs, to know whether each germline het site lies in the cell's callable genome. Only those sites are
  queried (`bcftools query -R sites` on the indexed gVCFs of the cell and the normal - seconds, not a genome pass);
- SMuRF's thresholds, from PTATO's `log/<run>.thresholds.ini`, so that "called" uses the same rules as the somatic
  calls;
- for the Walker recall, PTATO's `<cell>.ptatotable.txt` (recall per PTAprob cutoff) at the cell's cutoff
  (`.ptaprobcutoff.txt`).

The same per-site query also settles a small inconsistency: a PASS call where the cell has more than 100 reads
counts in the burden but lies outside the callable genome. ASAP can count only the PASS calls inside the callable
genome (checking them against the gVCF), or accept the small effect.

**Proposal (not decided).** ASAP's summary reports next to the v1-style burden: `germline_het_sensitivity`,
`walker_recall` and `snv_burden_corrected`. Look at how much the correction changes the comparison between cells
on a few batches, and only then choose which burden to report as the main number.

## 6. Open points for the ASAP owner

1. Agree to compute the callable genome (from the gVCFs, with the SMuRF blacklist) and the burden in ASAP's
   downstream summary (section 3). Where in ASAP: next to re-genotyping, or a separate summary step?
2. Confirm the gVCF GQ bands and the calling intervals (do they leave out reference N?).
3. Keep `publish_gvcf = true` for batches that go to PTATO; is it on in GCP runs?
4. Should the callable state also use GQ (section 2, limit 5)?
5. Sensitivity (section 5): add `germline_het_sensitivity`, `walker_recall` and a corrected burden to the summary?
6. Count only PASS calls inside the callable genome for the burden, or accept the small effect (section 5)?
