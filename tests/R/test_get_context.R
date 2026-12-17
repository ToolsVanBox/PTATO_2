#!/usr/bin/env Rscript
# Synthetic test of bin/get_context.R (needs BSgenome.Hsapiens.UCSC.hg38):  Rscript tests/R/test_get_context.R
# SNVs: 10 bases each side, pyrimidine strand (REF G/A: reverse complement, "-"); indels: a type in the name; the
# bed has chrom without "chr", 0-based start; VCF chrom names without "chr" are accepted too.
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "helpers.R"))
suppressMessages(library(BSgenome.Hsapiens.UCSC.hg38))
genome <- BSgenome.Hsapiens.UCSC.hg38
ref_genome <- "BSgenome.Hsapiens.UCSC.hg38"
base <- function(ch, p, w = 1) as.character(getSeq(genome, ch, p, p + w - 1))

# the first positions from 1,000,000 on chr2 with a C, a G, and an A (for the deletion)
s <- as.character(getSeq(genome, "chr2", 1e6, 1e6 + 999))
at <- function(b, from = 1) 1e6 - 1 + which(strsplit(s, "")[[1]] == b)[from]
pc <- at("C"); pg <- at("G"); pd <- at("A", 5)
del_ref <- base("chr2", pd, 3)
chrom <- rep("chr2", 3); pos <- c(pc, pg, pd)
ref <- c("C", "G", del_ref); alt <- c("T", "A", substr(del_ref, 1, 1))

run_ctx <- function(chrom_names, out) {
  vcf <- write_vcf(paste0(out, ".vcf"), chrom_names, pos, ref, alt, "GT", rep("0/1", 3))
  check_ok(run_script("get_context.R", c(vcf, out, ref_genome)), "get_context.R")
  read.table(out, sep = "\t", colClasses = "character")
}
bed <- run_ctx(chrom, "context.bed")
stopifnot(nrow(bed) == 3, all(bed$V1 == "2"))
snv <- bed[bed$V3 %in% c(pc, pg), ]
stopifnot(identical(as.integer(snv$V2), as.integer(snv$V3) - 1L))
rc <- function(x) as.character(reverseComplement(DNAString(x)))
want_c <- paste0(base("chr2", pc - 10, 10), "(C>T)", base("chr2", pc + 1, 10))
want_g <- paste0(rc(base("chr2", pg + 1, 10)), "(C>T)", rc(base("chr2", pg - 10, 10)))   # G>A on the C strand
stopifnot(identical(snv$V4[snv$V3 == pc], want_c), snv$V6[snv$V3 == pc] == "+",
          identical(snv$V4[snv$V3 == pg], want_g), snv$V6[snv$V3 == pg] == "-")
indel <- bed[bed$V3 == pd + 2, ]
stopifnot(nrow(indel) == 1, as.integer(indel$V2) == pd - 1, grepl("\\(2bp_deletion-[0-9]+\\+?\\)", indel$V4))

# chrom names without "chr" in the VCF: the same bed
bed2 <- run_ctx(sub("^chr", "", chrom), "context_nochr.bed")
stopifnot(identical(bed, bed2))
cat("get_context.R: all checks passed\n")
