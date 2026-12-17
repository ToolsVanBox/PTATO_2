# Efficiency lessons from PTATO 2.0

General ideas behind PTATO 2.0's speed-up. They apply to most Nextflow pipelines, especially on Google Batch, where
every task gets its own VM. Details and checks: `CHANGELOG.md`.

**Result** (12-cell batch, HPC, including COBALT):

| | Wall time | CPU-h allocated | Tasks |
|---|---|---|---|
| v1 | ~9.2 h | ~245 | ~740 |
| v2 | 1.6 h | 39 | 210 |

Each change below was checked to give the same results (byte-identical, or the same records) before it was kept.

## 1. Fewer tasks: every task start has a cost

On Google Batch each task waits about 2 minutes for its VM. In the first cloud run, the time spent waiting for VMs
(8.2 h) was larger than the time spent computing (7.4 h). The fix was to merge steps that only exist as separate tasks
for convenience. Per cell, this went from 53 tasks to 13, and per batch from 80 to 57.

- **Compress and index in the task that writes the file.** The writing step now runs bgzip + tabix itself (pysam /
  Rsamtools / `bcftools index`). Separate `*_bgziptabix` tasks are not used.
  - Removed: nine tasks per cell and one per chromosome.
- **Merge chains of small tools into one script.** Seven bedtools tasks (sort, closest, groupby, intersect, ...) are
  now one `contextFeatures` task per cell, running the same commands.
- **Loop inside the task, not over tasks.** The allelic-balance table was 22 per-chromosome tasks plus a merge task.
  It is now one task per cell that runs the chromosomes 4 at a time and merges them.
  - To keep the out-of-memory retry working, the task must still fail with the child's exit code (137).
- **Fold filter steps into the step that already reads the file.** Germline het selection was three tasks (filter →
  SnpSift → bgzip/tabix, about 10 min on the critical path). It is now one `bcftools view` inside the annotation task.

What it gains: mainly cost (VM starts). Wall time improves only where the removed steps were on the chain of
dependent steps.

## 2. Read big files once

- **One pass over the genotype VCF.** The gnomAD and exclude-list annotations each read the full VCF. They are now
  built as key tables and applied in one pass: 1 h became 27 min.
- **Work from a small copy where possible.** The key tables are built from a sites-only BCF (no genotypes), written
  once, rather than from the full VCF several times.
- **Read blocks, not records.** The AB tables read the germline / phased VCF once per 5 Mb block, not once per
  somatic variant: about 4× faster.

## 3. Don't recompute what an earlier tool already produced

- SMuRF takes the cells' read counts from GATK's `FORMAT/AD` instead of counting reads in the BAMs again: 3 h 24 min
  became about 10 min.
- SMuRF only processes contigs that have records (the header lists 2,411 contigs). Each contig gets only its own
  blacklist positions.

## 4. Give each task only the inputs it needs

On the cloud, every input is copied to the task's VM. That copying costs time, disk and network.

- The read-support step (Walker, then Dioscuri) gets the one BAM of its cell, not all 11 BAMs of the batch.
- Each per-chromosome phasing task gets only its chromosome's genetic map and reference panel, not the full set.
- Disk size is computed from the input file sizes plus a margin, instead of a fixed amount. The fixed amount was
  either wasted or too small (full disk → a failure with no log).

## 5. Request what tasks actually use

- Requests are set from measured peaks (Nextflow trace, real batches) rather than generous defaults. Examples:
  - SMuRF: 62 → 23.5 GB.
  - Alignment metrics: 8 CPU / 62 GB → 1 / 7.
  - Small R and Python steps: 1 CPU / 3.5 GB.
- Rely on escalation rather than over-provisioning: an out-of-memory failure (exit 137) doubles the memory on retry.
  - Keep retries bounded, and only escalate for the right exit codes. A segfault (139) is not a memory problem;
    before this was fixed, it pushed requests up to 800 GB.
- Give CPUs only where they shorten the task. COBALT on 4 CPUs finishes in 24 min instead of 38–68 min, for about the
  same CPU-hours.

## 6. Prefer parallelism that doesn't change the result

Multi-threaded SHAPEIT5 is faster but not reproducible. PTATO runs it single-threaded with a fixed seed, and gets its
speed from running chromosomes in parallel instead.

## 7. Write and publish less

- Optional outputs are off by default (`publish_cobalt`, `publish_intermediate`, `publish_germline`).
- PreQC is off by default.
- Outputs nobody reads still cost storage and copy time.

## 8. How the changes were made safely

- **Measure first.** Use `nextflow_trace.txt` (realtime, %cpu, peak memory, queue time vs run time). Add timestamps
  per stage in `.command.err` for long tasks.
- **Check one change at a time.** Prove the output is unchanged (compare scripts, synthetic edge-case tests, stub runs
  that count tasks), and note "Results: unchanged" in the changelog.
- **Keep a switch back to the old behaviour** (e.g. `annotate_single_pass = false`, `germline_filter = 'snpsift'`),
  so before/after comparisons stay possible.
