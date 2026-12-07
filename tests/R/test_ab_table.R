#!/usr/bin/env Rscript
# Synthetic test of bin/ABscript.R (allelic-imbalance table):  Rscript tests/R/test_ab_table.R
# 30 germline hets around a candidate, phased het in the NORMAL at all of them; the cell is phased het at only 15
# (genotyped hom at the others, as happens at 10-12x with PTA imbalance). Default (7th argument absent): the cell's own
# phase -> 15 sites in the model. With the normal as phase sample: all 30 sites, the cell's allele depths.
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "helpers.R"))

set.seed(1)
samples <- c("NORMAL", "CELL_1")
ad_header <- '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">'
n <- 30
pos <- 1000000 + seq(-150000, 150000, length.out = n + 1)[-16]     # 30 positions, the candidate in the middle
pos <- as.integer(round(pos))
normal_phase <- ifelse(seq_len(n) %% 2 == 0, "0|1", "1|0")
cell_phase <- ifelse(seq_len(n) %% 2 == 1, normal_phase, "0|0")   # 15 cell hets on both sides of the candidate
# haplotype 1 (the first allele of the phased genotype) carries ~75% of the cell's reads
depth <- 20
hap1_reads <- rbinom(n, depth, 0.75)
first_allele <- substr(normal_phase, 1, 1)
ref_reads <- ifelse(first_allele == "0", hap1_reads, depth - hap1_reads)
alt_reads <- depth - ref_reads
germline <- write_vcf("germline.vcf", rep("chr1", n), pos, "A", "G", "GT:AD",
                      paste0("0/1:10,10\t0/1:", ref_reads, ",", alt_reads), ad_header, sample = samples)
phased <- write_vcf("phased.vcf", rep("chr1", n), pos, "A", "G", "GT",
                    paste0(normal_phase, "\t", cell_phase), sample = samples)
somatic <- write_vcf("somatic.vcf", "chr1", 1000000L, "C", "T", "GT:AD", "0/0:20,0\t0/1:5,15", ad_header,
                     sample = samples)

run_ab <- function(out, phase = character()) {
  res <- run_script("ABscript.R", c(somatic, germline, phased, "chr1", out, "BSgenome.Hsapiens.UCSC.hg38", phase))
  res
}
sites_used <- function(tab) {
  stopifnot(nrow(tab) == 1, tab$n_farther > 0)
  round(tab$n_farther / tab$p_farther)
}

res <- run_ab("ab_cell.txt")
check_ok(res, "ABscript.R (cell phase)")
cell <- read.table("ab_cell.txt", header = TRUE)
stopifnot(identical(as.character(cell$samplename), "CELL_1"), sites_used(cell) == 15, !is.na(cell$p_binom))

res <- run_ab("ab_normal.txt", "NORMAL")
check_ok(res, "ABscript.R (normal phase)")
norm <- read.table("ab_normal.txt", header = TRUE)
stopifnot(identical(as.character(norm$samplename), "CELL_1"), sites_used(norm) == 30, !is.na(norm$p_binom))

# an empty 7th argument = the cell's own phase (what the module passes for ab_phase_source = 'cell')
res <- run_ab("ab_empty.txt", "")
check_ok(res, "ABscript.R (empty phase argument)")
stopifnot(identical(read.table("ab_empty.txt", header = TRUE), cell))

# an unknown phase sample is an error
res <- run_ab("ab_bad.txt", "NOT_A_SAMPLE")
stopifnot(res$status != 0)

# candidates in different 5 Mb read blocks, on both sides of a block edge and near the chromosome start: each takes
# exactly the sites within 200 kb of it
cand <- as.integer(c(50000, 4999990, 5000010, 12000000))
offsets <- c(-250000, -199000, seq(-30000, 30000, length.out = 20), 199000, 250000)
pos2 <- sort(unique(as.integer(round(outer(offsets, c(50000, 5000000, 12000000), "+")))))
pos2 <- setdiff(pos2[pos2 > 0], cand)
m <- length(pos2)
depths <- function() { a <- rbinom(m, 20, 0.5); paste0("0/1:", 20 - a, ",", a) }
germline <- write_vcf("germline2.vcf", rep("chr1", m), pos2, "A", "G", "GT:AD", paste0(depths(), "\t", depths()),
                      ad_header, sample = samples)
phased <- write_vcf("phased2.vcf", rep("chr1", m), pos2, "A", "G", "GT", rep("0|1\t0|1", m), sample = samples)
somatic <- write_vcf("somatic2.vcf", rep("chr1", 4), cand, "C", "T", "GT:AD", rep("0/0:20,0\t0/1:10,10", 4),
                     ad_header, sample = samples)
res <- run_ab("ab_blocks.txt")
check_ok(res, "ABscript.R (several blocks)")
tab <- read.table("ab_blocks.txt", header = TRUE)
used <- round(tab$n_farther / tab$p_farther)
counts <- read.table("ab_blocks.txt", header = TRUE)$end
stopifnot(identical(as.integer(counts), cand))
informative <- tab$n_farther > 0
expected <- vapply(cand, function(p) sum(abs(pos2 - p) <= 200000), 0L)
stopifnot(sum(informative) >= 3, all(used[informative] <= expected[informative]),
          all(expected[informative] - used[informative] <= 2))   # sites with VAF 0 or 1 are left out by design
cat("ABscript.R: all checks passed\n")
