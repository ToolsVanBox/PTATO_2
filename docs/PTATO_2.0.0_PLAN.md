# PTATO 2.0.0 - working plan

Living document for the PTATO_2.0.0 upgrade. Evidence labels as in the exchange `README.md`:
`[tested]`, `[measured]`, `[code-read]`, `[unverified]`. No patient data or identifiers in this file.

Last updated: 2026-10-05.

## Decisions so far

| Topic | Decision |
|---|---|
| Input | Mainly ASAP stage-1 BAM + VCF, but must work on BAM + VCF from any pipeline (other groups use PTATO). |
| Normals | Exactly one normal per donor (simplifies channels; start-up check enforces it). |
| Output | Per-donor annotated PTATO VCF + per-cell summary table (see "Output and storage"). The stage-3 interval list stays manual (cross-batch, excluding bad cells). |
| Scope this round | SNVs and indels first. CNV/SV/post-QC afterwards (port v1 backbone to current Nextflow; SV = GRIDSS first). |
| Platforms | GCP is production, HPC is the test environment; configs behave the same on both. |
| Versions | One version per tool for both platforms; upgrade to newest where they differ. **GATK -> 4.7.0.0** (decided 2026-10-12; ASAP's current image is 4.6.2.0 - PTATO only uses GATK for SplitVcfs, a simple Picard tool, so a different version than ASAP has no effect on calls). Image tag to confirm on the registry. bgzip/tabix -> ASAP's nf-core module (with a current htslib). |
| Known variants | **PTATO annotates `INFO/GNOMAD_COMMON` itself, in front of SMuRF** (module copied from ASAP: `BCFTOOLS_ANNOTATE_GNOMAD` + resource), always, so PTATO is standalone and the resource version is PTATO's own. SMuRF reads the flag name from `thresholds.ini` and sets FILTER `KnownVariant` - first in SMuRF's filter chain, so no BAM pileups are done for these records. ASAP keeps its own stage for clonal-expansion runs. |
| R scripts in `bin/` | **Confirmed on Google Batch 2026-10-13** `[tested]` (Nextflow 25.10.2, `tools/bin_check`, ptato_r:1.3.3 image, R 4.4.3): Nextflow uploads `bin/`, copies it to `/root/.nextflow-bin` (first on PATH, executable bit kept); Bash and R scripts are found by name. The image fallback is not needed. HPC check optional (local work dir, standard Nextflow behaviour). |
| Container registry (GCP) | One **shared, central Artifact Registry** serves all project VMs (easier updates, sharing with external groups). `params.artifact_registry_path` must point to that registry, not a per-project one; the wrong path showed up as tasks failing with exit status 1 and no logs (image could not be pulled). The run template documents this; no registry path is hard-coded in the repo. |
| Nextflow version | PTATO declares `manifest.nextflowVersion = '>=26.04.0'` and is tested on 26.04.6. The GCP launch VM has 25.10.2 installed: set `export NXF_VER=26.04.6` in the launch script (a plain `NXF_VER=...` line is not exported and has no effect). |
| Output names | Every published file carries the **batch (run) name**: `<run_id>.<sample>.<type>` per cell, `<run_id>.<type>` per batch (e.g. `<run_id>.postqcreport.pdf`, `<run_id>.ptato.vcf.gz`). Suffixes stay as today (`.snvs.ptato.filtered.vcf.gz`), so ASAP's interval-list script still finds them. Donor (patient) and run (batch) are separate meta keys. |
| Random forest | Apply the existing model. Retraining = separate, rarely used subworkflow (later). |
| Walker | Informs the PTAprob cutoff only; no hard filter. WS < 1 = linked reads contradict the variant (confirmed in code, see Walker section). `LowWalker` flag proposed. |
| CallableLoci | `--minDepth 5 --minDepthForLowMAPQ 5` (lower coverage in recent data; v1 values too stringent). |
| Callable genome (2026-11-04) | mosdepth (not GATK 3), checked once against GATK 3 CallableLoci on the small set (`callable_gatk3_check`). Callable = depth 5-100 in the cell AND in the normal (MAPQ >= 20), minus SMuRF blacklist and N, autosomes. Normal min depth 5 for now - the earlier standard was 10, may become stricter. Max depth 100 kept (excess coverage blocks GATK / SMuRF calls). Burden = autosomal PASS / callable fraction (v1). Open: sensitivity correction from germline het sites. |
| Callable genome in ASAP (2026-11-04, decided) | Removed from PTATO (`9463dc2`); mosdepth branch `phase-D-callable` dropped. ASAP computes the per-cell callable fraction from its gVCFs and publishes a table (no BEDs); The mutation burden also moves to ASAP's downstream summary (decided same day): PTATO reads nothing from ASAP for it; the post-QC port drops the callable plot / burden columns. |
| Callable source (2026-11-04, proposal; superseded by the row above) | Read the callable genome from ASAP's per-sample gVCF (`bcftools query`: MIN_DP / DP per block) instead of reading BAMs; ASAP writes `<sample>.callable_states.bed.gz`, PTATO combines per cell; mosdepth (`phase-D-callable`) only as fallback. v1 used CallableLoci only in the post-QC report (bar plot + `SNV_burden` column). See `TRANSFER2ASAP_callable_burden_sensitivity.md` (also the sensitivity discussion). |
| Known variants | Population-common variants get a SMuRF **FILTER** (removed): SMuRF's purpose is high-confidence true somatic calls. Needs a genome-wide AF source (see below). |
| Multi-allelic rescue | Rule R1 under discussion; rescued alleles marked with an INFO flag `MA_RESCUED`, FILTER stays PASS. |
| SMuRF containers | 3.0.4 / 3.0.5 contain the same SMuRF code as `smurf_source` (v3.0.2); they differ only to support the grep-based split. A new container is released once all SMuRF changes are done. |
| Accepted/rejected allele files | Parked - conceptual PTA question, revisit later (the annotated donor VCF below already records per-cell PASS/FAIL). |

## Output and storage

**Folder structure (agreed, germline and SMuRF moved to `intermediate/`):**
```
out_dir/
  log/                                   nextflow report/trace/timeline, versions.yml
  <donor>/
    qc/pre/  qc/post/                    metrics, QC reports, callable loci
    ptato/<donor>.ptato.vcf.gz           primary output: annotated donor VCF (see below)
    ptato/<donor>.ptato_summary.tsv      per cell: cutoff + components, calls before/after, Walker precision, flags
    ptato/snvs|indels/<cell>/            small per-cell filtered VCFs (compatibility, see below)
    intermediate/                        only with params.publish_intermediate (default false)
      somatic/smurf/                     SMuRF output (input for PTATO)
      ab/ walker/ context/ features/ rf/
      germline/                          only with params.publish_germline (default false, separate switch)
    cnv/  sv/                            later phase
```
Germline results are only looked at with specific consent (suspected germline condition). Therefore a
**separate `publish_germline` switch**, independent of `publish_intermediate`, so turning on intermediates for
debugging never writes germline data. Files that are effectively germline data and fall under it:
- the germline VCF (SnpSift) and the phased per-chromosome VCFs;
- **SMuRF's unfiltered `SMuRF.vcf`** - it contains every input record of every sample (the whole joint call set
  with SMuRF labels), i.e. all germline variants;
- later: BAF files (germline het positions) from the CNV step.

**Redundancy:** today the same records are stored in several per-cell VCFs (SMuRF per-cell, `snvs.ptato`,
`snvs.ptato.filtered`, Walker VCF) plus the intersect VCF. Proposal:
- One **annotated donor VCF** (`<donor>.ptato.vcf.gz`, the successor of the intersect VCF): all SMuRF-PASS
  candidate positions (not only PTATO-PASS, so FAIL reasons are kept), all samples, with per-cell FORMAT fields
  `PTAPROB` (the three model scores), `WS`, SMuRF `VAF`/`CAD`, and `PTATO_FT` (`PASS`, or the reason: above
  cutoff, not clonal, LowWalker, ...); per-cell cutoffs in the header; SMuRF INFO kept.
- Per-cell filtered VCFs become derivable (`bcftools view -s CELL -i 'FMT/PTATO_FT="PASS"'`). Keep writing them
  for now (they are small) because the interval-list scripts, cloudCellphy (`ptatodir`) and `PTATOplus.R` read
  them; phase out once those read the donor VCF.
- The real storage gain is elsewhere: not publishing `SMuRF.vcf` (a whole-genome copy of the input), germline and
  phased VCFs and intermediate beds by default, and bgzip-compressing everything published.

## Phases

**A. Foundation (no change in results)** - **implemented 2026-10-13** on branch `phase-A` (8 commits, bundle
`bundles/ptato2_phase-A.bundle`); stub test 72 tasks, lint clean on Nextflow 26.10.0. Two wiring bugs fixed on the way
(the "remaining error" at the end of ShortVariants, and intersectPTATO never running). Awaiting: HPC/GCP live test,
the ptato_r image script check, the Artifact Registry tags for gatk4:4.7.0.0 and walker:2.2.0.
2026-10-14: stub test made independent of the launch folder (reported on the HPC); v1's indel PTATO filter ported
(v2 wrote no `*.indels.ptato.filtered.vcf.gz`, which ASAP's interval-list script reads). PTATO's answers and proposed
changes to ASAP's INTERFACE.md v15: `20261014_PTATO_INTERFACE_PROPOSAL.md`.
2026-10-19: HPC backbone test (0.5x batch, `publish_intermediate = true`) completed - this output is the phase-B
baseline. `ptato_r:1.3.3` `/scripts/R` identical to `bin/` except the added shebangs and the empty-cell guards (08fe3bc).
Next: merge into `dev/ptato-2.0`; one GCP run of the backbone before production use (GCP only for platform checks).
- Run template (ASAP style), `containers.config`, `modules.config` (publishDir per process, structure above,
  `publish_intermediate` / `publish_germline` switches), ASAP `base.config` retry ladder.
- R scripts into `bin/` (check `bin/` staging on Google Batch first).
- Stub blocks + `test` profile + synthetic samplesheet; `versions.yml`; remove debug prints; start-up input check
  (samplesheet samples in VCF header, exactly one normal per donor).

**SMuRF v4 switch (branch `smurf-v4`, bundle `bundles/ptato2_smurf-v4.bundle`, on dev/ptato-2.0 08fe3bc):**
- `ff82108` fix: publish switches set in run.config were ignored (`enabled:` evaluated before run.config) and CLI
  booleans were strings; now read in saveAs closures / `.toString().toBoolean()`. Consequence for earlier runs:
  `publish_intermediate = true` in run.config published nothing (germline never published unasked).
- `f573f84` SMuRF v4 (thresholds.ini `[SMuRF]` via -c, `--blacklist` merged file, `--split_samples`), gnomAD
  annotation in front of SMuRF (ASAP's module, `params.gnomad_annotation`), thresholds.ini keys qual_ref 110,
  min_alt_reads 2, known_variant_info GNOMAD_COMMON, multiallelic_rescue False. Merged blacklist made 2026-10-20
  (11,294,119 + 12,087,512 lines -> 15,724,566 unique positions, none lost).
- Before going live: GQ decision, smurf:4.0.0 image (Docker Hub + Artifact Registry), GCP copies of the merged
  blacklist and the gnomAD resource, real-data check (v4 at v3 settings = current calls; then new settings).

**B. Correctness (each change with a before/after on a known dataset)**
- **B1 implemented 2026-10-27** (branch `phase-B1` on `resolveome`, `a9ccae0`, bundle `bundles/ptato2_phase-B1.bundle`):
  excludeIndels row order (indel_muttype.R, tested), PTAprob 0 no longer 'missing' (4 scripts), Walker
  flag INFO/WalkerContradicted in ptatoFilter.R (flag only), ptatoCutoff.R fallback (tryCatch; Walker alone if usable).
  B1 check on real data (2026-10-27, batch 02, 10 cells, old vs new ptatoCutoff/ptatoFilter on the v1 run's files):
  cutoffs and PASS counts identical in every cell (no decision-changing PTAprob 0, no fallback needed);
  WalkerContradicted on 126-337 PASS calls per cell, 1,995 / 33,581 (5.9%). excludeIndels fix: in the full v4 run.
- **B3 implemented 2026-10-27** (branch `phase-B3` on `phase-B2`, bundle `bundles/ptato2_phase-B3.bundle`):
  `7f6e45d` IDs from the data (cells checked against the samplesheet; chrom in meta) - no result change;
  `62f9a63` germline path on biallelic SNVs only (`params.germline_biallelic_snvs`, default true; false = v1) -
  changes phasing / AB / Walker input; `ed0e261` per-batch `ptato/<run>.ptato_summary.tsv`. Annotated donor VCF
  (decided 2026-10-28: PTAprob, cutoff, PASS/FAIL, Walker flag per cell): `ptato/<run>.ptato.donor.vcf.gz` - per
  cell FORMAT GT, PTA, PTP, WS, WC; INFO TYPE, NCALLED, NPASS; cutoffs in ##PTATO_cutoff header lines.
- **B1+B3 before/after (2026-10-29, batch 02, v4 full run vs phase-B3 with -resume):** PASS indels identical in every
  cell; PASS SNVs 17,982 -> 19,550 (+8.7%; +1.3% without Cell_03). Cell_03 (noisy, high burden): cutoff 0.3625 -> 0.4,
  +1,423 / -62 calls. Gained calls Walker-flagged 8.8% [7.7-10.1] vs 3.4% [3.1-3.7] for calls in both runs (Cell_03:
  9.4% vs 5.6%) - borderline calls, let in by cutoff shifts (biallelic germline -> AB feature -> PTAprob -> 'cluster
  3' cutoff jump). Lost calls (546) not judgeable (before run without Walker files: publish_intermediate was off).
  Conclusion: keep B3 (correct germline input); **the cutoff needs to be robust in noisy cells (B4)**.
- **B4 implemented 2026-11-02** (branch `phase-B4`, `90993ad`, bundle `bundles/ptato2_phase-B4.bundle`): Cell_03 checks
  showed the cosine cutoff itself unstable (noise sd 0.005 -> 0.3625 / 0.375 / 0.3875 in 3 / 4 / 13 of 20; scores
  barely changed by B3: median |diff| 0, mean -0.0016; Walker half equal and unused). Now the median of 25 noisy
  computations per cell (fast profiles, self-checked); 1 / 0 = v1. CHANGELOG.md added (`git log` + this plan). Before/after on the HPC: the v4 full run (before) vs phase-B3 with -resume (after).
- **"B4" comparison was not B4 (2026-11-05, files in `B4_debug/`):** the run used commit `08fe3bc` (end of phase A,
  ≈ v1 settings); its scored sets differ from the SMuRF files in the same folder (83,796 vs 96,799 SNVs, 5,884 vs
  4,676 indels), which are leftovers of the B3 run (phase A ignored publish_intermediate from run.config). Useful as
  v1-settings vs B3: PASS SNVs 14,429 -> 19,550 (+35.5%), PASS indels 3,587 -> 3,444 (-4.0%). RF alignment bug seen
  on real data: Cell_01 has 7 SNVs without a score (others 0). Next: rf_fix_check on the B3 work files; B4 + C rerun
  with `-resume <B3 run name>` (smurf:4.0.0 to keep the cache) into a fresh out_dir.
- **B4 + C on real data (2026-11-09, `comparison_B4C3/`):** B3 vs phase C with SHAPEIT reused (`fervent_brattain`):
  identical calls and scores, Walker identical (phase C Walker confirmed), indels identical; PASS SNVs 19,550 -> 19,304
  (-1.3%; Cell_03 0.4 -> 0.3875 -574, Cell_07 0.3625 -> 0.3875 +523; gained calls Walker-flagged 7.7% vs 3.8%). RF fix:
  no score changed (7 unscored SNVs in Cell_01 are evidently the last records); fixed script confirmed in both runs
  (log line '7 variant(s) without a feature row').
  **Run-to-run:** phase C vs a full phase-C rerun (`kickass_sammet`): ~20% of scores differ slightly, 6 cutoffs move,
  PASS -2.3%, Cell_07 flips back to 0.3625; Cell_03 stays 0.3875 (B4 works there). Cause by elimination: SHAPEIT
  (multi-threaded, only step re-executed in one run and cached in the other). Proposed: fixed seed + thread count.
- **B2 Step 0 result (2026-10-27, batch 02, PASS + QUAL >= 100):** 333,947 multi-allelic vs 5,019,088 biallelic
  records. A 119,511 (36%) + D 187,617 (56%) germline-involved; U 6,769; E 1,747; C with carrier 1,323 (2,730
  cell-allele pairs); B strict 132 (179 pairs), B one 2,665 (4,149 pairs), **B multi 13,806** (>= 2 different
  alleles each carried by a cell, normal reference - almost certainly artefact hotspots). Upper bound of what R1
  adds: ~7,000 pairs vs ~104,000 SMuRF pairs at the new settings (~+7% before PTATO; GATK AD only). Proposed:
  R1 not now (largest change, RF never trained on such calls, small gain) -> phase E; if built, rescue only
  B one + C (never B multi). SMuRF v4's multiallelic_rescue stays off.
  **Decided 2026-10-27: R1 parked (phase E), restricted to B one + C if ever built.**
- `ptatoFilter.R` Walker line has no effect; PTAprob == 0 treated as missing (3 places, probably rare - see
  below); fragile "cluster 3" in `ptatoCutoff.R`.
- `excludeIndels.R` (v1 logic): the C/T-insertion-5+ step uses `merge(..., sort = FALSE)` and then indexes PTAprob by the
  merged row order, which merge does not guarantee to equal the VCF order (and duplicate context rows add rows), so
  PTAprob = 1 can land on the wrong indel `[code-read]`. Fix with `match()` on chrom:pos. (Empty cells handled 2026-10-15.)
- Cells with few (but > 0) variants: `ptatoCutoff.R` clustering (`[8:nrow]` subset, `cutree(k = 4)`) can fail; decide a
  fallback (0.5 default as ptatoFilter) - watch for it in the 0.5x backbone test.
- Germline path: biallelic SNVs only before SnpSift (removes the `AD[1]` issue, O9).
- Carry sample IDs in channels instead of parsing file names.
- Annotated donor VCF + summary table.

**C. Speed**
- SMuRF chunked like ASAP (safe: PASS/FAIL decisions are per record) `[code-read]`.
- Walker per cell with only that cell's BAM (output identical, see Walker section).
- Allelic-imbalance script: read germline/phased VCF once per chromosome, vectorised windows; output must be identical.

**D. CNV (fix FilterCobalt argument quoting), SV (GRIDSS), post-QC.**

**E. Later**: training subworkflow, new cutoff method, indel model, tool upgrades (bedtools, SHAPEIT5), resource paths, stage-3 allele handling.
- ResolveOME pre-filter speed: split per chromosome; and check whether the steps can run as separate tool calls
  (samtools/bcftools directly, not wrapped in the Python/R scripts) so they parallelise better and/or run faster.
- ResolveOME pre-filter: chromosome-name agnostic (accept both `1` and `chr1`, in the VCF and in the REDIportal
  table); the lab uses `1`, other users may use `chr1`.

## SMuRF work list (SMuRF repo, maintained by the group; source = v3.0.2 in `smurf_source/`)

| # | Item |
|---|---|
| S1 | One merged fetal+MSC blacklist (redundant ~4M positions removed, `1,2,3` naming), loaded once into a set (currently a list scan per record); path passed from PTATO's config (SMuRF's own ini hard-codes `/hpc/...`). |
| S2 | Per-cell VCFs written by SMuRF itself in one pass, exact name matching: a cell gets a record iff it is in both `CLONAL_SAMPLE_NAMES` and `PASS_QC_SAMPLE_NAMES` (set membership, `Cell1` != `Cell10`). Replaces `split_in_single_sample_vcfs.sh` and the grep-specific container. |
| S3 | `OverlappingIndelInControl` - **fix agreed.** Now `[code-read]`: fires only if the **last VCF sample column** is the normal **and** the **last BAM passed** shows a conflicting indel; BAM order from `groupTuple` is not guaranteed, so the result can also vary between runs. Fix: identify the control BAM by its read-group SM (already done per BAM), count conflicting-indel reads (`dx`) only for control BAM(s) and add them up; after the loop flag if the total > 0. Make the BAM order deterministic in PTATO (sort by sample) as well. Unit test (S12): synthetic normal BAM with a different indel at the site -> flagged regardless of BAM/VCF column order. |
| S4 | Indel switch parsed as a boolean (default True; nothing downstream depends on it). |
| S5 | A crashing worker must stop the run (now: hang or silently truncated contig). |
| S6 | Open each BAM once per worker (now once per record per BAM). |
| S7 | Known-variant FILTER on a genome-wide population AF (numeric comparison, top-level INFO key, threshold in ini). |
| S8 | Current Python + pysam; replace PyVCF 0.6.8 with `pysam.VariantFile` (see below). |
| S9 | Allele-aware multi-allelic mode with rescue rule R1; `MA_RESCUED` INFO flag. |
| S10 | Genotype-quality rules (outcome of the GQ test below) + explicit minimum ALT reads in the carrier cell + batch-size-adjusted site QUAL (`qual_min = qual_ref - 10 x log10(N)`, `qual_ref = 110`; decided). |
| S11 | Remove the unused `[Driver]` section from the ini. |
| S12 | Unit tests on tiny synthetic BAM/VCF (pytest) for S2, S3, S7, S9, S10, so every change is shown before/after. |

**Status 2026-10-19** (branch `pysam-port` in `SMuRF/`, bundle `bundles/smurf_pysam-port.bundle`, base master 6751ce4;
`python -m pytest tests`: 10 passed, synthetic data only):
- **S8 done** (`d957229`): pysam port, v4.0.0-dev, Python 3.13; output equal by content to v3 (PyVCF 0.6.8, run with
  compatibility shims) on 31 records hitting every filter branch, at 1 and 3 threads. Also: worker failure stops the
  run (**S5 done**), BAMs opened once per contig (**S6 done**), environment no longer copied into `SMuRF_config.ini`,
  NO_PROXY/no_proxy-type duplicates no longer crash the config reader. **Reference confirmed 2026-10-20:** the
  production image `smurf:3.0.5` (Python 3.8; from the HPC Singularity cache - the tag is no longer on Docker Hub)
  gives output EQUAL to `tests/expected/` on the synthetic data, so v4 = production behaviour.
- **Real-data check 2026-10-26** (batch 02, 11 samples, SMuRF v4 `ff5675e` = port + S2-S4, production ini): full
  VCF 7,149,401 records: 0 FILTER changes, 0 FORMAT, ID or QUAL differences, no missing/extra records; 22,160
  records differed only in INFO/InbreedingCoeff - most likely GATK's NaN (NaN != NaN in the comparison; fixed in
  `b15e277`). Rerun with the fix: full VCF 7,149,401/7,149,401 equal, PASS VCF 99,121/99,121 equal, all 10
  per-cell VCFs identical -> **v4 = production on real data**. Tagged **v4.0.0** (2026-10-26); next: build + push
  smurf:4.0.0 (SMuRF README, "Release v4.0.0").
- **S3 done** (`51061d9`): control BAMs only, any BAM order; v3 shown wrong in both directions on `fixes.vcf.gz`.
- **S4 done** (`aae4a17`); **S2 done** (`87265da`, opt-in `--split_samples`, PTATO module switches with v4).
- **S12** started (tests/); grows with every item. **S11**: PTATO side done (`thresholds.ini` has no `[Driver]`);
  SMuRF's own ini keeps it (used by `scripts/driver_mutations_filter.py`).
- **S10 part done** (`1db2fa7`): `qual_ref` (QUAL = qual_ref - 10 x log10(N)), `min_alt_reads` (FT LowAltReads,
  same definition as the GQ comparison arms); both optional, defaults = v3. GQ values after the comparison.
- **S1 part done** (`9c00fc9`): `--blacklist` overrides the ini path (set lookup since the port). Left: merge the
  two blacklist files into one resource file (`sort -u`, resource task).
- **S7 done** (`b07fcdd`): `known_variant_info = GNOMAD_COMMON`, `known_variant_min = 1` -> KnownVariant.
- **S9 done in SMuRF** (`4117d7e`): `multiallelic_rescue` (default off = MultiAllelic as v3), rule R1 per allele
  on records split by PTATO (`bcftools norm -m -any --multi-overlaps . --old-rec-tag MA_ORIG`); `MA_RESCUED` flag.
  Shown in a test: split input WITHOUT this mode lets noise alleles pass on inherited GQs - PTATO must only split
  when SMuRF v4 runs with the mode. Still needed on the PTATO side (phase B): the split step, allele-keyed joins
  (CHROM/POS/REF/ALT), the Step 0 measurement (classes A-E per batch), separate PTAprob check of MA_RESCUED calls.
- Then: v4.0.0 image build + PTATO module switch
  (`--split_samples`, `--blacklist`, thresholds.ini: qual_ref 110, min_alt_reads, known_variant_info,
  GQ values), gnomAD annotation in front of SMuRF in PTATO (phase B).

**VCF library (S8):** PyVCF 0.6.8 is unmaintained (last release 2016) and does not install on current Python.
Candidates:
- `pysam.VariantFile` (recommended): htslib-based, already a SMuRF/Walker dependency (BAM reading), maintained,
  reads/writes VCF/BCF with tabix region fetch, correct `Number=A/R/G` and `*` handling, explicit header editing.
- `cyvcf2`: fastest for read-heavy work (numpy genotype/AD matrices), but per-call FORMAT editing is clumsier;
  useful if profiling shows VCF parsing dominates.
- `vcfpy`: closest to PyVCF's API (easy port), pure Python, slower.

## Walker (v2.2.0, public source copied to `_external/walker_v2.2.0/`) `[code-read]`

How the score is made:
- Only cells whose somatic **GT is het** get a score (`record.genotype(cell).is_het`). A cell included via VAF
  with GT 0/0 (O6), or 1/1, gets no WS.
- For each read covering the variant in that cell's BAM, germline SNVs that are **het in that same cell's**
  genotype (germline VCF) and lie on the read are inspected. Read-germline combinations are counted as
  cis (germline REF + somatic REF, or germline ALT + somatic ALT), trans (the crossed pairs) or other, weighted by
  the base qualities of both bases.
- A real mutation sits on one haplotype, so its reads are all cis or all trans; a PTA artefact gives a mixture.
  A binomial model compares "pure cis", "pure trans" and "mixture" per germline site; WS = phred-scaled
  probability that it is NOT the mixture, averaged over germline sites.

Consequences:
- **WS < 1 = linked reads contradict the variant** (mixture model ~80%+ likely). **No informative reads = no WS**
  (field empty -> NA in R -> dropped by `na.omit` in `ptatoCutoff.R`). Confirms the group's understanding.
- Base qualities are used as counts, so one clean linked read already gives WS ~200; WS >= 1000 needs roughly
  5 consistent reads.
- Only the **same read** links to germline SNPs: reads where the germline base is on the other mate are skipped
  (`is_read1`/`is_read2` check), although germline records in the mate's span are fetched. Likely unintended
  (mate-pair linkage would add informative pairs) - to check with Walker's author.
- Germline hets must be het in the cell's own genotype; allele dropout / no-calls in PTA cells reduce informative sites.
- Every germline lookup opens every BAM passed and reads its header; only the BAM whose SM matches the cell is
  used. **Passing only the cell's BAM gives identical output** and removes most of the I/O.

## For discussion: multi-allelic rescue with rule R1

**Status:** proposed, to be discussed. Measure first.

Facts `[code-read]`: SMuRF 3.0.2 never passes a record with 2+ ALT alleles (`MultiAllelic`, or an earlier
label such as `BadQual`). Multi-allelic is a batch property (any sample's allele counts) and includes GATK's
`*` (spanning deletion) allele.

Site classes: A germline+germline (never rescue) - B somatic + noise/artefact in another cell (main target) -
C SNV + `*` - D germline het + new somatic allele (not now: mutated allele ambiguous) - E only noise.

**Rule R1 (per-allele evidence, site QUAL as gate only):**
1. PTATO splits its input itself: `bcftools norm -m -any --multi-overlaps .` and tags split records
   (`INFO/MA_ORIG`). A sample carrying a different allele becomes missing, not a false 0/0; a normal carrying
   another allele therefore removes the record (`AllControlsFailedQC`), which keeps class D out.
2. Site QUAL >= `qual` stays as a site-level gate (it says "something real is here", not "this allele is real").
3. Per allele, required evidence instead of the inherited QUAL/GQ:
   - per-sample GQ recomputed from the subset PL (second-lowest PL after splitting), not the inherited GQ;
   - a minimum number of ALT reads for this allele in the carrier cell(s);
   - SMuRF's BAM VAF computed allele-aware (reads with a third allele counted in the denominator);
   - carrier cells show no second non-germline allele; `*` recognised explicitly.
4. Rescued alleles are marked with INFO flag `MA_RESCUED` (FILTER stays PASS, so they flow through SMuRF and
   PTATO), go through PTATO scoring as usual, keyed on CHROM/POS/REF/ALT (all PTATO joins become allele-keyed).
   Tree preparation can include or exclude them on the flag. Check their PTAprob distribution separately at
   first (the random forest never saw them in training).

Optional stricter eligibility on top: only rescue class B when the competing allele is in exactly one cell with
at most 1 read; relax after reviewing results.

**Step 0 measurement (script to be written; aggregate counts only):** per batch, records with >= 2 ALTs by
class A-E, and in B/C how many have one allele with clonal-looking VAF in some cell.

**Why not split in ASAP (Q12):** inherited QUAL/GQ problem is the same; the default `--multi-overlaps 0`
creates false hom-ref genotypes; PTATO's position-keyed joins break either way; other pipelines' VCFs
arrive unsplit.

## Population-frequency ("known variant") filter in SMuRF

**Decision:** FILTER (removed), not a flag - SMuRF selects high-confidence true somatic variants and a common
population variant is most likely not somatic.

**Note - an rsID is not a common SNP.** An rsID only means the variant was once submitted to dbSNP. dbSNP
contains many rare and even somatic variants, so filtering on "has an rsID" removes real mutations. The reverse
gap also exists: ASAP writes rsIDs from dbSNP build 146 (2015); many (mostly rare) variants from later gnomAD /
GoNL releases have no rsID there. Frequency, not rsID presence, is the right criterion. PTATO's germline
SnpSift selection uses rsIDs on purpose (rsID + het in the normal) - fine, that is a germline selection.

`[code-read]`: SMuRF writes `KnownVariant` into FILTER and `.SMuRF.filtered.vcf` keeps only PASS records
(`SMuRF.py:784`), so the variant never reaches PTATO - which is now the intended behaviour.

- Source **(updated 2026-10-12)**: ASAP's `INFO/GNOMAD_COMMON` flag (gnomAD v4.1.1 genomes, faf95_grpmax >= 0.001;
  see "Impact of ASAP v1.1.0" item 1). Must be switched on in ASAP Discovery runs (default off). PTATO adds the same
  flag with ASAP's module when it is missing (other pipelines' VCFs). The cutoff is fixed in the resource; changing it
  stays a decision for later.
- Division of work: (1) **annotate** - a genome-wide AF INFO key is added before SMuRF (by ASAP, or by PTATO's own
  annotation step when missing); (2) **filter** - SMuRF sets FILTER `KnownVariant` when AF > threshold, so the
  variant is removed; (3) **QC** - PTATO computes a separate per-cell contamination metric (below). The removal
  itself happens only in SMuRF; the PTATO QC step does not remove anything.
- Because `KnownVariant` is assigned before any genotype check, SMuRF does not record which cells carried such a
  variant. The per-cell contamination metric (fraction of a cell's non-ref genotypes at common population sites
  where the normal is hom-ref) therefore becomes a small separate PTATO QC step on the input VCF.

## For discussion: genotype-quality (GQ) rules

Background (group): the strict values were written for 30x clonal-expansion samples. Goal of SMuRF + PTATO is
many true positives with few false positives, not retaining every driver; avoiding passenger/artefact calls is
more important than sensitivity. VAF >= 0.15 at 15x with **at least 2 ALT reads** is the intended minimum
evidence.

GQ = GATK genotype quality, capped at 99. Approximation from GATK's likelihood model for Q30 bases (to be checked
with an aggregate GQ histogram per genotype class and depth on one batch):
- 0/0 or 1/1: GQ ~ 3 x (reads of the called allele) -> 15x cell ~45, 30x normal ~90 (99 from ~33 reads).
- 0/1: GQ ~ 32 x ALT reads - 3 x REF reads (strong allelic imbalance lowers it):

| ALT / REF reads (cell, ~15x) | ~ GQ 0/1 |
|---|---|
| 2 / 13 | ~25 |
| 2 / 8 | ~40 |
| 3 / 12 | ~60 |
| 3 / 7 | ~75 |
| 4 / 11 | ~95 |
| 4+ each, balanced | 99 |

In joint genotyping, 0/0 values come from gVCF reference blocks (the block's lowest GQ, often banded), so real
hom-ref GQs are often lower than 3 x depth.

Observations `[code-read]`:
- Normal 0/0 needs GQ >= 10 (~4 clean REF reads) - the only normal GQ rule that decides anything. The stronger
  germline guard is the BAM recount (any ALT read in the normal removes the site); its weak spot is normal depth
  (`coverage = 5`: a germline het seen with 5 reads shows no ALT read with probability ~3%).
- Cell 0/1 needs GQ >= 99, cell 0/0 and 1/1 only >= 10: an imbalanced real het is excluded from its own cell's
  VCF, while a carrier genotyped 0/0 with VAF >= 0.15 is included.
- Site QC passes when any cell is QC-PASS (a confident hom-ref non-carrier counts), so a site can pass while the
  carrier is excluded and then appears in no per-cell VCF.
- **The 2-ALT-read minimum is not enforced today:** `coverage = 5` + `clonal_threshold = 0.15` lets 1 ALT read at
  depth 5-6 count as clonal (1/5 = 0.20, 1/6 = 0.17). Proposal: an explicit `min_alt_reads = 2` (BAM count in
  the carrier cell) in SMuRF, so GQ no longer has to act as a read-count proxy.

**Side-by-side comparison (agreed approach).** Same batch(es), everything upstream shared (Nextflow `-resume`
reuses germline, phasing, etc.); only the SMuRF GQ setting differs, so PTATO generates the SMuRF ini from
params (needed anyway, see "Shared parameters"). Arms: cell het GQ **99 (current, baseline), 60, 40, 20**, each with
`min_alt_reads = 2`, plus one arm "99 without min_alt_reads" to separate the two effects. Output: one table per arm
and cell, and for every arm vs baseline the **gained calls only** (in the arm, not in the baseline) - their
PTAprob distribution, Walker scores, mutational profile and sharing pattern. The question is whether the gained
calls look like real mutations or like PTA artefacts.

**Site QUAL must be part of the comparison.** QUAL is a site-level joint-genotyping score; for a mutation in one
cell it falls with batch size (~ -10 x log10(N), O4 `[measured]` by the ASAP side). A private mutation with 2-3 ALT
reads probably has a site QUAL well below 100 `[unverified estimate]`, so it is removed by `qual = 100` before
the cell GQ is checked - lowering GQ alone may change little. Options:
a. keep ~10 cells + 1 normal per batch and QUAL 100 (current; hidden constraint, breaks for other batch sizes);
b. **batch-size-adjusted QUAL** in SMuRF: `qual_min = qual_ref - 10 x log10(N)`, N counted by SMuRF from the VCF
   (`qual_ref = 110` -> ~100 at N = 10, ~90 at N = 100); same as today at the current batch size;
c. QUAL as a sanity gate only (e.g. 30) and per-cell evidence decides (min ALT reads, carrier GQ, normal BAM
   check, PTATO scoring) - same principle as R1.
**Decision (2026-10-08): option (b), batch-size-adjusted QUAL.** SMuRF counts N (all samples in the VCF) itself
and uses `qual_min = qual_ref - 10 x log10(N)`, with `qual_ref = 110` in `thresholds.ini` (SMuRF work item S10).
The value used per run is written to the SMuRF VCF header. In the comparison, cross QUAL {100, (b), 30} with the GQ
arms (min_alt_reads = 2 fixed); (c) stays an option if its extra calls look real.

**Proposed test:** cell het GQ thresholds **99 (current), 60, 40, 20**, each with `min_alt_reads = 2`, on one or
two known batches. Compare per value: calls per cell after SMuRF and after PTATO; fraction removed by PTATO;
Walker precision among informative calls (WS >= 1000 vs WS < 1); mutational-profile cosine similarity to the PTA
artefact signature (higher = more artefacts); shared vs private calls; number of "site passes but carrier
excluded" records. Choose the lowest GQ before the artefact indicators rise. Expectation: 20 ~ "2 ALT reads at
typical depth" (same as ASAP's `GT_LowGQ` and SMuRF's old `[Driver]` value), 40 ~ 2 reads only at low REF depth or
3 reads, 60 ~ 3 reads. Hom-ref / hom-alt (incl. hemizygous X/Y in males): keep 10 or harmonise to 20 - test.

**GQ comparison, first run (2026-10-20, 1 batch, 10 cells; aggregate files in `gc_compare/`):**
- Reconstruction exact (`selfcheck_records_mismatch 0`; per cell `only_baseline`/`only_recon` 0).
- **Invalid part:** every `ptatoCutoff.R` call returned NA (errors were discarded by `compare_arms.R`; fixed in
  `fbc828f`: `cutoff_errors.log`, `--check`, stop when the baseline arm has no cutoff), so all PTATO numbers used
  the 0.5 fallback. Step 4 must be rerun. Cell_01: 7 reconstructed SNVs not in the permissive PTATO VCF (of 28k).
- Provisional (SMuRF level exact; PTATO level at a fixed 0.5 cutoff, relative only), summed over cells:
  QUAL 30 adds 22-166% calls and raises the Walker-contradicted share (WS < 1 among informative PASS calls) from
  0.51 to 0.54-0.62 -> keep QUAL ~100 (batch-adjusted, as decided). At QUAL 100, cell het GQ 60 / 40 / 20 add
  8.8 / 14.3 / 16.6% calls with a slightly LOWER contradicted share (0.49 / 0.48 / 0.47) and gained calls whose
  profile resembles baseline PASS (cosine 0.89-0.91) more than baseline FAIL (0.73-0.75). Sites passing without a
  carrier: 16.3% -> 6.6% (GQ 20). Min 2 ALT reads: -0.1% calls, no visible effect -> harmless safeguard.
  Leaning: GQ 20-40 (20 = ASAP's GT_LowGQ). Decide after the rerun with real cutoffs (and ideally a 2nd batch).

**GQ comparison, final run (2026-10-23, batch 02, 10 cells; files in `gq_check/`):**
- Valid: reconstruction exact (selfcheck 0, identical per-cell sets); per-cell cutoffs recomputed (0 calls without a
  cutoff), equal to production for 3 cells and within ~0.04 for the rest (same variant sets, so this is run-to-run
  variation of PTAprob between the two PTATO runs) -> cutoff shifts of that size between arms are noise.
- QUAL 30 (any GQ): gained calls Walker-contradicted 0.80-0.83 (baseline PASS 0.35), after PTATO +86-116% PASS at
  contradicted share 0.47 -> rejected; keep QUAL ~100 (qual_ref 110 - 10 x log10 N).
- Cell het GQ at QUAL 100 (99 -> 60 / 40 / 20), after PTATO with each arm's own cutoff:
  PASS +12.0 / +16.4 / +23.4%, Walker-contradicted share 0.301 / 0.280 / 0.290 (baseline 0.349 [0.329-0.369]);
  low-burden cells +18 / +30 / +36% at 0.200 / 0.196 / 0.201 (baseline 0.222); high-burden cells +4 / -0.4 / +7%
  at 0.457 / 0.432 / 0.444 (baseline 0.517). Gained calls before PTATO: contradicted 0.28 (all three), profile
  cosine 0.85-0.87 to baseline PASS vs 0.29-0.35 to baseline FAIL, median VAF 0.57-0.62 (low-depth granularity),
  median PTAprob 0.38-0.40. Truth set (germline hets, 22.6M cell-site pairs): share of true cell het calls that
  pass GQ 99 / 60 / 40 / 20 = 0.60 / 0.80 / 0.91 / 0.96 overall, 0.15 / 0.53 / 0.82 / 0.91 at depth 5-9.
  GQ 40 and 20 indistinguishable in quality; 20 keeps more true hets and equals ASAP's GT_LowGQ.
- **Decision 2026-10-23: cell het GQ = 20** (`sample_gq_heterozygous`, thresholds.ini, `5e2a2cd` on smurf-v4).
  More conservative fallback: **40** (same quality within the intervals, ~7% fewer calls) - switch if a later
  batch is less convincing (e.g. a higher Walker-contradicted share among the gained calls); documented in
  thresholds.ini. To re-check on the real-data run with the new settings.
- min_alt_reads 2: no measurable effect at QUAL 100 (kept as safeguard). Indel and control GQs not tested (unchanged).

## CallableLoci and burden normalisation (note, 2026-10-12)

The mutation burden per cell is the number of calls divided by the callable genome of that cell (CallableLoci,
autosomal callable fraction, post-QC). Numerator and denominator must exclude the **same** regions. Every region
excluded from the calls must also be removed from the callable genome, otherwise the burden is underestimated (calls
removed, denominator unchanged). Sources of excluded regions:
- SMuRF position blacklist (merged fetal/MSC, S1) - single positions; small effect, but count it;
- `exclude_stratification` labels in SMuRF (if any are switched on) - large regions (repeats, segdups, blacklist);
- the known-variant flag (`GNOMAD_COMMON`) - allele-specific, not a region; negligible for the denominator, note only;
- chromosome restrictions in PTATO (autosomes only for the burden).

Implementation: CallableLoci output (BED) is intersected with the same exclusion BEDs (`bedtools subtract`) before the
autosomal callable fraction is computed; the exclusion list is taken from `thresholds.ini` / the resource config, so
both sides always use the same regions. The per-cell summary table reports the callable fraction before and after
exclusion. Also keep CallableLoci's depth settings (`--minDepth 5`) equal to SMuRF's `coverage` (shared parameter).

## ResolveOME artefact pre-filter (optional stage; requested 2026-10-19)

Source: `BCN_Nadeu_CustomPTAFiltering/` (Barcelona, Nadeu lab; run by hand on the HPC) + `Prefiltersettings.txt`.
Purpose: remove the extra artefacts of ResolveOME kits **before** PTATO, switched on per run; other PTA kits unchanged.

**What the tool does `[code-read]`** (it filters the VCF, not the BAMs; BAMs are only read):
1. Positions = every record of the joint VCF (`bcftools view -H | cut -f1,2`; germline and somatic).
2. Per sample (cells **and** the normal): `samtools mpileup -l positions -Q 30 -q 30 -A --output-BP-5`, twice (with and
   without `--disable-overlap-removal`); `5_2_..._convertPileup.py` keeps lines with >= 1 non-REF base and reports per
   ALT base: depth, ALT reads forward/reverse, VAF, SD of the read start positions (SD_BPSTART) per strand.
3. `5_3_..._filter.R` across all samples (rows = sample x variant where the sample has ALT reads); a variant is REMOVED if:
   - in **every** sample with ALT reads it has <= 1 forward and <= 1 reverse ALT read (or no SD), or
   - median VAF over those samples <= `custom_vaf_cutoff` (0.16; PASS needs `>`), or
   - median forward/reverse SD_BPSTART <= `custom_sd_cutoff` (10 = ResolveOME v1, 20 = v2), or
   - the site is in REDIportal (RNA editing, hg38 v3: `TABLE1_hg38_v3.txt`).
4. Removed sites -> VCF -> `bcftools isec -C -w1` on the joint VCF -> filtered VCF (+ two statistics tables).
5. Step 4 of `5_1` (100k heterozygous SNPs, `5_4_*`) is a sensitivity **evaluation**, not part of the filter.

**Findings `[code-read]`, to check before porting:**
- **Chromosome names:** `5_3` sets `Chrom = factor(Chrom, levels = c(1:22, "X", "Y"))`; with `chr1` names (GATK hg38,
  ASAP) every value becomes `NA`, the removed-variants VCF has CHROM `NA` and `isec` removes nothing. Check on an
  existing run: CHROM column of `customFilter_removed_variants.vcf.gz`, and records in vs out of `isec`.
- SNVs only (mpileup without indels, A/C/G/T only); indels and multi-allelic records (isec needs identical REF/ALT)
  pass unchanged.
- Also removes germline records (all VCF positions are piled up) -> affects PTATO's germline/phasing/AB input. Decide:
  keep (as the tool) or only test non-germline sites.
- `bulk_merged.bed` only used in commented-out statistics; `mutationSpectra.R` only for plots. `Rlib/` = bundled R
  packages (dplyr, data.table, ggplot2) -> container instead.
- Speed: pile-up of every VCF position per BAM, 72 h job limit in the scripts -> scatter per chromosome.

**Decisions (2026-10-19):** chromosome naming is fine for the lab (ASAP uses `1..22, X, Y` + decoys; keep the port
naming-agnostic anyway); default kit ResolveOME **v2** (`sd_bpstart_min = 20`), v1 (10) supported and documented;
built on its own branch **after** the SMuRF port. Open (colleague): filter germline sites too or not (check on a
run with and without the filter: how many germline positions it removes; expectation: minor effect, Walker works
with few SNPs); REDIportal `TABLE1_hg38_v3.txt`: HPC location known, 4 columns with header `Chrom Position Ref
Alt`, chromosome names without `chr` (as ASAP) -> fits `5_3` as is; to be placed under `resource_dir` (HPC + GCP).
**2026-10-20:** per-chromosome split **parked** -> future (section E). First port the filter as is.

**Implemented 2026-10-23** (branch `resolveome` on `smurf-v4`, `dcaa8da`, bundle `bundles/ptato2_resolveome.bundle`):
germline sites filtered too (decided: artefacts matter more than a few germline SNPs); straight port, no
per-chromosome split yet; convert script unchanged, filter in base R; removed-sites VCF in the input's contig
order (fix: decoys were 'NA'). Pending: validation against an existing run of the original tool (same VCF + BAMs,
median_vaf_min 0.16, inclusive False -> identical removal list apart from 'NA'-contig rows); REDIportal table
under resource_dir/RNAediting/ (HPC + GCP). The convert step runs in the SMuRF image (stdlib Python).

**Validated 2026-10-27:** the original `5_3_CustomFilter_filter.R` run on the port's own pile-up tables (non-ResolveOME
batch, 11 samples, 0.16 strict, SD 20, same REDIportal table) vs the port: 1,420,533 removed sites in both;
79 only in the original = 79 'NA' rows (decoy contigs), 79 only in the port = the same sites under their names ->
the port's filter logic equals the original. Pile-up and conversion are the original commands/script unchanged.
Still open (optional): a run on ResolveOME data with an existing original run (full pipeline incl. pile-ups).

**PTATO design (proposal):** subworkflow `ResolveomeFilter` between input parsing and ShortVariants; toggle
`params.run.ResolveomeFilter = false`; per BAM x chromosome: mpileup x2 + convert (one container with samtools +
python); one filter step (R, data.table) + `bcftools isec`; output VCF replaces the input VCF for SMuRF etc.; publish
the removed-sites VCF + statistics tables under `prefilter/`. Thresholds in `thresholds.ini` section `[ResolveOME]`:
`median_vaf_min = 0.15` (same value as SMuRF `clonal_threshold`; >= passes, as SMuRF), `sd_bpstart_min` (10 v1 /
20 v2), `min_alt_reads_strand = 2`. Resource: REDIportal table under `resource_dir` (HPC + GCP). Validation: run the
port with the tool's thresholds on one ResolveOME batch already filtered by the original scripts -> identical list
of removed sites (after the chromosome-name check).

## Shared parameters (after the GQ decision)

The same thresholds are set independently in several places `[code-read]`:

| Concept | Where (current value) |
|---|---|
| Minimum depth | SMuRF `coverage` (5); CallableLoci `--minDepth` / `--minDepthForLowMAPQ` (5); ASAP `GT_LowDP` (5, ASAP side) |
| Minimum VAF for "present in cell" | SMuRF `clonal_threshold` (0.15); `PTATOplus.R` `VAF_threshold` (0.25); `PostPTATO_QC_report.R` `MinimalVAF` (0.2); ResolveOME pre-filter median VAF (0.16 -> 0.15) |
| Genotype quality | SMuRF `sample_gq_*` / `control_gq_*` / `indel_gq_*` (10/99/20); ASAP `GT_LowGQ` (20, ASAP side) |
| Minimum ALT reads | not enforced (proposed `min_alt_reads = 2`) |
| PTAprob cutoff fallback | `ptatoFilter.R` hard-coded 0.5; `ptatoCutoff` precision cutoff `ext.args '0.5'` |

**Decisions (2026-10-08):**
- **One parameter file**, in INI format, that is also SMuRF's config (`thresholds.ini`): `[SMuRF]` read by SMuRF
  (standalone: `SMuRF.py -c thresholds.ini`), plus `[PTATO]` and `[CallableLoci]` sections that SMuRF ignores.
  PTATO parses it once at start-up, gives it unchanged to SMuRF and passes the other sections' values to
  CallableLoci and the R scripts; `params.thresholds_ini` selects another file; the file used is copied to
  `out_dir/log/`. PTATO does not generate an ini. **No paths in it** (the blacklist path differs between HPC and
  GCP; it becomes a SMuRF command-line option fed from PTATO's resource config). SMuRF changes: plain ini reader
  (no `os.environ` injection), new keys (`min_alt_reads`, batch-adjusted QUAL), `[Driver]` removed.
- **Minimum VAF = 0.15 everywhere** (15x coverage). `PTATOplus.R` (0.25) and `PostPTATO_QC_report.R` (0.2) only use
  it for a report-time `FAIL_VAF` label on somatic calls, so with 0.2 calls of VAF 0.15-0.2 are shown as failing in
  the post-QC report although they are in PTATO's output. Both take the shared value.
- The shared values are reported to ASAP in `INTERFACE.md` (section 9, proposed until ASAP agrees).

**PTAprob 0.5 values `[code-read]`** - not overwritten later:
- `ptatoFilter.R:30-31`: when the cutoff file has no usable value (NA - neither the Walker nor the profile
  estimate could be computed), the cell's cutoff **becomes** 0.5, silently; the header says `0.5 (NA - NA)`.
  Proposal: make it `params.thresholds.ptaprob_fallback` and report `cutoff_source = fallback` for that cell in the
  summary table.
- `ptatoCutoff` `ext.args '0.5'`: a different concept - the minimum Walker precision to trust the Walker
  estimate. Becomes `params.thresholds.walker_min_precision`.
- `PTATOplus.R` uses 0.5 as the indel "cutoff" (removed indels have PTAprob 1) - report only.
- Inconsistency: `PTATOplus.R` falls back to models 2/3 only on NA (correct), the pipeline's cutoff/filter also on
  0 - the post-QC report can use different scores than the filter did. Fixed together with the "== 0" fix.

## PTAprob == 0 fallback

`ptatoCutoff.R:28-29, 97-98` and `ptatoFilter.R:19-20` replace a model-1 score of exactly 0 (all trees vote "real")
with the less-informed model-2/3 score. How often does 0 occur? `[measured]` on the bundled model
(`randomforest_v1.0.0.rds`, aggregate only): out-of-bag PTA scores on its own training variants range from
0.105 to 0.91 (true noPTA median 0.36, true PTA median 0.63; OOB error ~26%), for all three models - none at 0.
So an exact 0 on new data is probably rare and the fix is a low-impact cleanup. Exact counts need the
aggregate script on real `*.snvs.ptato.vcf` output.

Side note for the cutoff discussion: the model's scores concentrate between ~0.1 and ~0.9 with overlapping
classes, and it was trained on ~1,500 variants (750 per class). The training labels are per **sample type**
(variant from a PTA sample = "PTA", from a non-PTA sample = "noPTA"), not per variant truth: real mutations in PTA
cells are labelled "PTA" too, so part of the ~26% out-of-bag error is label noise by design. This is why PTATO uses
a per-cell cutoff rather than 0.5.

## Impact of ASAP v1.1.0 (`CHANGES_ASAP_v1.1.0.md` items 1-30, code `ASAP_v1.1.0_261011`; reviewed 2026-10-12)

**Changes the PTATO plan:**
1. **gnomAD marker instead of an allele frequency (item 23).** ASAP adds `INFO/GNOMAD_COMMON` (Number=A): `1` = this exact
   allele is in the gnomAD v4.1.1 genomes set with faf95_grpmax >= 0.001; absent = not in that set. It is a yes/no flag,
   so the frequency threshold (0.001 faf95_grpmax, i.e. 0.1% in the most frequent genetic-ancestry group, lower 95%
   bound) is fixed when the resource is built, not in SMuRF. SMuRF S7 therefore becomes: FILTER `KnownVariant` when
   `GNOMAD_COMMON` = 1 for the record's ALT; no AF threshold key in `thresholds.ini` unless the group wants a different
   cutoff (then ASAP must provide a frequency instead of a flag - still a decision for later).
   - **Default off in Discovery** (`vcf_gnomad_annotation = false`), and Discovery is PTATO's input: it must be switched
     on in Discovery runs (ASAP-side default or run.config), otherwise SMuRF has nothing to filter on.
   - For other pipelines' VCFs PTATO reuses ASAP's annotation module (`BCFTOOLS_ANNOTATE_GNOMAD`, same resource), so both
     produce identical flags.
   - Order-of-magnitude estimate `[unverified]`: the share of real somatic SNVs that hit exactly such a common allele is
     well below 1% (somewhat higher at CpG C>T), so the loss is small.
   - Option for later (O1): use `GNOMAD_COMMON` instead of the rsID in PTATO's germline selection (SnpSift branch 1) -
     independent of dbSNP builds; changes the germline set, so before/after needed.
2. **Discovery calls the whole genome again; difficult regions are labelled, not skipped (items 22, 24).** ASAP adds
   `INFO/STRATIFICATION` (12 labels: GATK_excluded, ENCODE_blacklist, GIAB_segdups, GEM_lowmappability_150bp, GIAB_MHC,
   tandem repeats/homopolymers, satellites, PAR, ampliconic) and `INFO/GIAB_GC_BIN`. SMuRF and PTATO now see more
   candidates in repeats/blacklisted regions. **No full study needed (2026-10-12):** these are established difficult
   regions; a quick descriptive check on one or two batches is enough - per label, the share of PTATO calls there,
   their PTAprob, Walker support and mutation profile vs calls outside. Labels whose calls look artefact-like get a
   SMuRF FILTER (`exclude_stratification` list in `thresholds.ini`, empty by default); otherwise keep them (or use as
   a random-forest feature at retraining). Complements SMuRF's position blacklist (S1). Note: whatever is excluded
   must also be excluded from the callable genome used to normalise the mutation burden (CallableLoci), or burdens
   are underestimated.
3. **ASAP's `create_regenotyping_interval_list(_hpc).sh` reads PTATO's output directly.** It globs every
   `*.snvs.ptato.filtered.vcf.gz` / `*.indels.ptato.filtered.vcf.gz` of a patient (v1 layout, two path patterns for GCP
   and HPC) and takes **every record, without looking at FILTER**, and every cell found. Consequences for PTATO:
   - Keep the per-cell file names `*.snvs.ptato.filtered.vcf.gz` / `*.indels.ptato.filtered.vcf.gz`, and keep them
     "stage-3 candidates only". A flag written into FILTER of these files (e.g. `LowWalker`) is ignored by the script.
   - The new output folders change the paths: the script's two patterns must be updated (ASAP repo) or replaced -
     agree in `INTERFACE.md` section 3.
   - Bad cells are excluded today by removing files; better: an exclude-cells list. With the annotated donor VCF this
     becomes one command (`bcftools view -s ^<bad cells> -i 'FMT/PTATO_FT="PASS"'`).
4. **GATK is 4.6.2.0** (item 1) - plan corrected; O7's measurement still holds.

**Checked, no PTATO change needed** `[code-read]`:
- New INFO keys (`STRATIFICATION`, `GIAB_GC_BIN`, `GNOMAD_COMMON`): SMuRF reads only `MQ` (+ the inactive CSQ block) and
  its own keys; PTATO's R scripts read the VCF but use none of the input INFO keys. Standard types, parsed fine.
- dbNSFP trimmed to 23 columns, population AFs gone (item 26): confirms that SMuRF's old `dbNSFP_ExAC_AF` /
  `dbNSFP_1000Gp3_AF` fields cannot work; nothing else in PTATO reads CSQ.
- Output folders (items 17, 21): PTATO takes the VCF path from its samplesheet; only documentation (`INTERFACE.md`
  section 2: `vcf/01_annotated_vcf/`).
- Reused normal gVCF across batches (item 28): normal genotypes identical across batches - helps PTATO consistency.
- VQSR level 99.9, BQSR per sample, shard count 50 (items 2, 27, 29): small call-set differences between ASAP versions.
  Compare SMuRF/PTATO settings only on output of one ASAP version and configuration (the GQ comparison does this).
  Open ASAP question whether VQSR stays in Discovery: if it goes, SMuRF sees more sites - the GQ x QUAL comparison
  should be done on the ASAP configuration that will be used in production.

**Exchange files:** `CHANGES_ASAP_v1.1.0.md` refers to `INTERFACE.md` sections (run-to-run rows in section 4, section 5
item 5) and a `LOG.md` that are not in this folder; our `INTERFACE.md` copy (with the proposed section 9) is older.

## Open questions

- Which SMuRF ini does `resource_dir` hold, and what blacklist path does it resolve to on GCP?
- Walker: is skipping mate-pair linkage intended?
