# PTATO 2.0: the changes explained

Written 2026-11-10 for the group. For each change, this document explains:
- what that part of PTATO does;
- what the problem was in the current PTATO ("v1");
- what we changed and why;
- the evidence, and what it does to the results;
- how to switch it back.

Related documents:
- `v1_vs_v2_summary_short.md`: a one-page summary.
- `v1_vs_v2_changes_technical.md`: the technical version.

All numbers are aggregate counts from one test batch: 10 PTA single cells + 1 bulk normal, ~15x per cell (bulk
~30x). No sample names or data are in this document.

---

## 1. How PTATO works (the steps the changes refer to)

1. **Input.** One VCF with all samples of the batch (from ASAP: GATK HaplotypeCaller, joint genotyping) and the
   BAM files of the cells and the normal.
2. **Candidate selection (SMuRF).** SMuRF looks at every variant in the VCF and keeps the ones that look somatic:
   present in one or more cells but absent from the normal. It applies quality rules at two levels:
   - **site:** QUAL, mapping quality, blacklist;
   - **per cell:** genotype quality GQ, depth, number of reads with the variant, VAF.

   It writes one candidate list per cell.
3. **Germline reference points.** Heterozygous germline variants of the normal are selected. They serve three
   purposes:
   - **phasing:** deciding which allele sits on which chromosome copy (SHAPEIT);
   - **allelic imbalance:** measuring how unevenly PTA amplified the two chromosome copies around each candidate;
   - **linked reads (Walker):** testing whether a candidate is consistently linked to one chromosome copy.
4. **Scoring (random forest).** Each candidate SNV gets features and a random-forest score **PTAprob** (0 = looks
   like a true mutation, 1 = looks like a PTA artefact). The features are:
   - the sequence context;
   - replication timing, gene body and simple repeats;
   - the allelic imbalance from step 3.

   There are three models; when a feature is missing, a model without it is used.
5. **Cutoff per cell.** Each cell gets its own PTAprob cutoff from two halves:
   - **Walker half:** linked reads give a small set of confirmed true and false variants; the cutoff where
     precision equals recall is taken.
   - **Cosine half:** the mutation profile (96 types) is computed at cutoffs 0.1-0.8. The profiles are clustered,
     and the cutoff where the profile starts to change (the mean of "cluster 3") is taken.

   If the Walker half is reliable (precision >= 0.5), the cutoff is the mean of both halves, else the cosine half
   alone.
6. **Filter.** SNVs with PTAprob <= cutoff pass. Indels use a fixed rule: an exclude list, plus removal of C/T
   insertions in long homopolymers.
7. **Output.** The passing SNVs and indels per cell. ASAP uses them downstream (re-genotyping, burden).

---

## 2. How we tested

- **Equivalence first.** The new SMuRF (rewritten) was run with the old settings on a real batch. Its output was
  identical to production: 7.1 M records, and all 10 per-cell candidate lists.
- **One change at a time.** Each change that can alter results was compared before/after on the same batch, with
  the other settings fixed.
- **Two quality measures.** No truth set exists for somatic mutations in single cells, so we used:
  - **Linked reads (Walker):** for calls with informative reads, the share that linked reads contradict. Lower is
    cleaner. This share must not rise when calls are added.
  - **Germline heterozygous sites as a truth set:** they are present in the normal, so they must be present in every
    cell. They show how many true variants a rule keeps.

  We also compared mutation profiles: added calls should look like the existing good calls, not like the rejected
  ones.
- **Reproducibility.** The final version was run twice on the same data, to measure run-to-run variation.
- **Limitation.** One batch so far. A second batch with a different profile is recommended before release.

---

## 3. Changes that affect the results

### 3.1 Genotype quality for a variant in a cell: 99 -> 20
- **Context.** For each candidate, SMuRF decides per cell whether that cell carries the variant. One rule is the
  genotype quality (GQ) of the cell's heterozygous call: GATK's confidence that the genotype is right, on a scale of
  0-99.
- **Problem in v1.** v1 required GQ >= 99, the maximum possible value. At 15x coverage GQ depends strongly on depth:
  with 5-9 reads a correct heterozygous call rarely reaches 99. v1 therefore threw away most real variants at low
  depth. It also made cells look like they did not carry a variant they did carry.
- **Evidence.**
  - **Truth set:** germline heterozygous sites, 22.6 million cell-site pairs. The share of these true variants that
    passes the GQ rule:

    | Threshold | GQ 99 | GQ 60 | GQ 40 | GQ 20 |
    |---|---|---|---|---|
    | all depths | 60% | 80% | 91% | 96% |
    | depth 5-9 | 15% | 53% | 82% | 91% |

  - **Each threshold through the whole pipeline** (each with its own cutoffs):

    | | GQ 99 (v1) | GQ 60 | GQ 40 | GQ 20 |
    |---|---|---|---|---|
    | passing SNVs | baseline | +12% | +16% | +23% |
    | linked-read contradicted share | 0.35 | 0.30 | 0.28 | 0.29 |

  - **The added calls look real:** their mutation profile resembles the existing passing calls (cosine 0.85-0.87),
    not the rejected ones (0.29-0.35).
- **Decision.** GQ 20. It keeps 96% of true variants; quality is not worse (the contradicted share is even lower);
  and it is the same threshold ASAP uses (`GT_LowGQ`).
- **Result.** +23% passing SNVs; most gain in low-burden cells (+36%).
- **Alternative.** GQ 40: the same quality within the error margins, ~7% fewer calls. Choose it if a second batch
  is less convincing.
- **Not changed:** the GQ rules for the normal (99) and for indels (99). These were not tested.
- **Switch back:** `sample_gq_heterozygous = 99` in `thresholds.ini`.

### 3.2 Common population variants removed (gnomAD)
- **Context.** A real somatic mutation is new in that cell. A variant that is common in the population is far more
  likely germline (missed in the normal), contamination or an artefact.
- **Problem in v1.** v1 used rsIDs (dbSNP) only to select germline reference points, not to remove candidates.
  dbSNP presence is also a poor criterion: it contains rare variants, and many common variants found later have no
  rsID in the old dbSNP version.
- **Change.** PTATO marks every variant allele that is common in gnomAD v4.1.1 genomes. "Common" means the
  population frequency is at least 0.1% in some genetic ancestry group, taking the lower bound of the 95%
  confidence interval (`faf95_grpmax >= 0.001`). SMuRF removes those alleles. Same resource and annotation step as
  ASAP. PTATO does it itself, so it also works on VCFs from other pipelines.
- **Result.** Not measured on its own. Most likely the main reason for -4% passing indels: many common indels in
  repeats are germline or artefacts.
- **Open.**
  - Is the 0.1% threshold right?
  - A per-cell contamination check on these sites is designed but not built.
- **Switch back:** `gnomad_annotation = false` (run setting).

### 3.3 At least 2 reads with the variant in a cell
- **Context.** SMuRF counts, per cell, the reads that show the variant (from the BAM file).
- **Problem in v1.** There was no minimum. At depth 5-6, one read gives a VAF of 0.17-0.20, which passes the VAF
  rule (0.15). So a single read, possibly a sequencing or amplification error, could make a cell a carrier.
- **Change.** A cell with exactly 1 variant read is not counted as a carrier.
- **Result.** -0.1% of calls. A safety rule that rarely applies at current settings.
- **Switch back:** `min_alt_reads = 0`.

### 3.4 Site quality scales with the number of samples
- **Context.** QUAL is GATK's confidence that a variant exists at that site, computed over all samples together.
  More samples carrying evidence give a higher QUAL.
- **Problem in v1.** A fixed QUAL >= 100. With more samples per batch, the same evidence per cell gives a different
  QUAL, so the rule's strictness depended on batch size.
- **Change.** The threshold is `110 - 10 x log10(number of samples)`: ~100 at 10-11 samples (unchanged today), ~90
  at 100 samples.
- **Evidence.** A much lower threshold (QUAL 30) was also tested. It added 86-116% calls, but 80% of the added calls
  were contradicted by linked reads, so it was rejected.
- **Result.** None at the current batch size.
- **Switch back:** remove `qual_ref` from `thresholds.ini` (then `qual = 100` applies).

### 3.5 Only simple SNVs as germline reference points
- **Context.** The germline reference points (step 3 of section 1) drive phasing, the allelic-imbalance feature and
  the linked-read test.
- **Problem in v1.** Sites with more than one alternative allele (multi-allelic) were included, but every step read
  only the first alternative allele. A site where the normal carries the second allele could be treated as
  heterozygous for the wrong allele. That gave wrong reference points for phasing, allelic imbalance and the linked
  reads.
- **Change.** Only sites with one alternative allele that is a single-base change are used as reference points.
- **Result.** +8.7% passing SNVs; indels unchanged.
  - Most of the gain is in one cell, where the cutoff moved from 0.3625 to 0.4 (+1,423 calls); the other cells
    gained +1.3%.
  - The extra calls in that cell were borderline: contradicted by linked reads more often than average. This led to
    the next change.
- **Switch back:** `germline_biallelic_snvs = false`.

### 3.6 A more stable cutoff per cell
- **Context.** The cosine half of the cutoff (step 5 of section 1) comes from clustering mutation profiles.
- **Problem in v1.** In some cells this clustering was unstable: a tiny change in the scores made it pick a
  different cluster boundary.
  - **Test:** we added random noise of 0.005 to every score, far smaller than any real difference, and recomputed
    20 times. One cell got 0.3625 (3x), 0.375 (4x) or 0.3875 (13x).
  - **Why it matters:** that cell has ~430 calls per 0.0125 of PTAprob, so each step adds or removes hundreds of
    calls. The cutoff depended on chance, not on the data.
- **Change.** The cosine half is computed 25 times, each time with that tiny noise added (a fixed random seed, so
  the result is reproducible), and the middle value (median) is used. Each single computation is exactly the v1
  method. Everything else is unchanged.
- **Result.** -1.3% passing SNVs.
  - 7 of 10 cutoffs move, by at most 0.025.
  - The unstable cell now gets 0.3875, its most frequent value, in every run.
  - One other cell still switches between 0.3625 and 0.3875 between runs (~520 calls). Its profiles have two almost
    equally good cluster boundaries, so its cutoff is genuinely uncertain.
- **Open.** How to report a cell whose cutoff is uncertain? (The 25 values are in the log.)
- **Switch back:** `cutoff_replicates = 1`, `cutoff_noise_sd = 0`.

### 3.7 Linked-read contradiction is shown, not hidden
- **Context.** Walker looks at reads that cover both a candidate and a nearby germline variant. A true mutation is
  consistently linked to one chromosome copy. If the linked reads contradict that, the call is suspect (Walker
  score < 1).
- **Problem in v1.** The script had a line meant to remove contradicted calls, but its result was never used. So
  contradicted calls were never removed and never marked.
- **Change.** Contradicted calls are still kept (as in practice in v1), but now marked `WalkerContradicted`. Walker
  still informs the cutoff as before.
- **Result.** No change in calls; 5.9% of passing SNVs are marked.
- **Open.** Remove them, keep them marked, or leave them out of the burden?

### 3.8 Bug fixes in the scripts
All three were found by reading and testing the code.

- **Scores on the wrong variant.** After scoring, the scores were matched back to the variants by row number. If
  a variant had no features (e.g. on a contig outside the main chromosomes), its row moved to the end, and every
  later variant got its neighbour's score. Now matched by genome position.
  - In the test batch, one cell has 7 such variants. They were the last in the file, so nothing shifted: no effect
    here, but it can mis-score many calls in other data.
- **Indel types mixed up.** The same row-order problem could put the "homopolymer insertion, always removed" label
  on another indel. No effect in the test batch.
- **A score of exactly 0 treated as missing.** Then a fallback model was used instead. No effect in the test batch.
- **Smaller robustness fixes:**
  - cells with very few variants no longer stop the pipeline;
  - a threshold compared as text is now compared as a number.

### 3.9 Optional filter for ResolveOME kits
- **Context.** ResolveOME kits produce extra artefacts that PTATO's model was not trained on. The Barcelona group
  (Nadeu lab) uses a filter for them.
- **Change.** The same rules, built in, off by default. Before PTATO, a variant is removed if:
  1. it has fewer than 2 variant reads on a strand in every sample that has reads of it;
  2. its median VAF is below 0.15;
  3. its read start positions are too uniform (spread below 20 for kit v2, 10 for kit v1), a sign of
     amplification duplicates;
  4. it is a known RNA-editing site.

  Germline sites are filtered too.
- **Evidence.** The rebuilt filter and the original removed exactly the same 1,420,533 sites on the same data.
- **Switch:** `run.ResolveomeFilter = true` per run.

### 3.10 Multi-allelic sites: unchanged, but measured
- **Context.** Sites with two or more alternative alleles are not used as candidates (v1 and 2.0).
- **Measured.** At most ~7,000 extra cell-variant pairs (~7%) could be recovered.
  - 92% of these sites involve germline alleles.
  - 13,806 sites carry two different alleles in cells: likely artefact hotspots.
- **Decision.** Not changed for now; the random forest was never trained on such calls.

### 3.11 Rerunning gives slightly different results (found during testing; also in v1)
- **What we saw.** The same data with the same code, run twice:
  - same candidates;
  - ~20% of scores slightly different;
  - 6 of 10 cutoffs moved;
  - -2.3% passing SNVs, up to ~500 calls in one cell.
- **Cause.** Phasing. SHAPEIT estimates which allele sits on which chromosome copy by repeated random sampling, on
  several processor threads, for all samples together. The result depends on how many threads it gets. A slightly
  different phasing changes the allelic-imbalance feature, then the score, and for variants near the cutoff,
  pass/fail. Every other step gave identical output in both runs.
- **Plan.** Fix the random seed and the number of threads, so a rerun gives exactly the same result.
- **Meaning for interpretation.** Differences of a few percent between runs, or a few hundred calls in a dense
  cell, are within this noise. An equally valid phasing could give either result.

### 3.12 Mutation burden and callable genome move to ASAP
- **Context.** The burden per cell = passing mutations / the share of the genome where a mutation could have been
  found (the callable genome). v1 used the callable genome only in its post-QC report: a bar plot and a burden
  column.
  - **v1 settings:** GATK 3 CallableLoci, depth >= 8, in the cell only, up to 8 h per cell.
- **Change.** PTATO no longer computes it. ASAP calculates both after all analyses, from the per-sample gVCF files
  it already makes. A gVCF holds the depth of every base, and it is the same depth SMuRF uses, so no tool has to
  read the BAM files again.
- **Proposed rules (to agree with ASAP):**
  - depth 5-100 in the cell **and** in the normal. The normal's earlier standard was 10; 5 is used for now and may
    become stricter.
  - The maximum of 100 stays, because variants in regions of excess coverage are often not called.
  - Subtract the same blacklist SMuRF uses; autosomes only.
- **Open: sensitivity.** The callable genome corrects for coverage, not for variants that are missed in covered
  regions. A poorly amplified cell misses more.
  - Germline heterozygous sites measure the share each cell misses.
  - The linked-read confirmed calls measure what PTATO's filter removes.
  - Proposal: report a corrected burden next to the v1-style burden. Details: `TRANSFER2ASAP_callable_burden_sensitivity.md`.

---

## 4. Combined result on the test batch

| | v1 settings | PTATO 2.0 (two runs) | Change |
|---|---|---|---|
| SNV candidates (SMuRF) | 83,796 | 96,799 | +15.5% |
| Indel candidates (SMuRF) | 5,884 | 4,676 | -20.5% |
| **Passing SNVs** | **14,429** | **19,304 / 18,853** | **+31% to +34%** |
| **Passing indels** | **3,587** | **3,444** | **-4%** |
| Linked-read contradicted share (passing SNVs) | 0.318 | 0.304 / 0.297 | about equal |

- **SNVs:** the gain matches the genotype-quality change (+23%) and the cleaner germline reference points (+9%)
  together. Passing SNVs rose in 9 of 10 cells, by +26% to +46%. The tenth is the cell with an uncertain cutoff:
  on average unchanged.
- **Indels:** -3% to -6% in every cell.
- **Quality:** the share of calls contradicted by linked reads did not rise.
- **"v1 settings":** the new code with the old settings, which reproduces v1. It is not the production output
  itself.

---

## 5. Changes for speed, reliability and operation (calls unchanged)
- **Pipeline rewritten** in the current Nextflow version, in the same layout as ASAP:
  - all thresholds in one file;
  - one software version per tool, aligned with ASAP;
  - checks at start-up for the samplesheet, the thresholds and every resource file, so a missing file is caught
    before hours of computing.
- **SMuRF rewritten** on a maintained library (the old one is no longer maintained); identical results, faster.
- **SMuRF's two blacklists merged into one file** (15.7 M positions, none lost).
- **Walker reads only each cell's own BAM.** It ignored the others anyway; identical output confirmed in all 10
  cells.
- **The 25 cutoff computations** take about as long as v1's single one.
- **Google Cloud:** disk sizes are computed from the input files, and container images were fixed to start
  correctly.
- **New outputs:** one VCF with all cells (score, pass/fail and linked-read result per cell) and a summary table
  per batch.
- **Germline data** is only written out when switched on (consent).
- **Every change that can affect calls has a switch** that restores the v1 behaviour.

---

## 6. Points for decision
1. Genotype quality 20 (chosen) or the more conservative 40 (3.1)?
2. Common population variants: is the 0.1% threshold right; add a contamination check (3.2)?
3. Linked-read contradicted calls: keep marked, remove, or leave out of the burden (3.7)?
4. Cells with an uncertain cutoff: flag them, or choose a rule (3.6)?
5. Fix the phasing randomness (3.11)? Proposed: yes.
6. Burden in ASAP: depth rules for the normal, and a sensitivity-corrected burden (3.12)?
7. Multi-allelic sites: keep them out for now (3.10)?
8. Release: test on a second batch first (proposed: yes)?
