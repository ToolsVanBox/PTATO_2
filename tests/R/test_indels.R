#!/usr/bin/env Rscript
# Synthetic test of bin/excludeIndels.R + bin/ptatoIndelFilter.R:  Rscript tests/R/test_indels.R
# excludeIndels: PTAprob 1 for indels in the exclude list (matched on CHROM:POS) and for C/T insertions in a
# homopolymer of 5+, else 0. ptatoIndelFilter keeps PTAprob <= 0.5.
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "helpers.R"))

#               chrom   pos   ref   alt    context type (NA = not in the context bed)
v <- list(
  excluded  = list("chr1", 1000, "AT", "A",  "1bp_deletion-1"),        # in the exclude list (other ALT there)
  c_ins5    = list("chr1", 2000, "A",  "AC", "C_insertion-5+"),
  t_ins5    = list("chr1", 2500, "A",  "AT", "T_insertion-5+"),
  t_ins4    = list("chr1", 2600, "A",  "AT", "T_insertion-4"),
  del       = list("chr1", 3000, "AT", "A",  "1bp_deletion-1"),
  no_ctx    = list("chr2", 4000, "A",  "AG", NA),
  big_del   = list("chr2", 5000, "ACGT", "A", "3bp_deletion-1")
)
g <- function(i) vapply(v, function(x) as.character(x[[i]]), "")
chrom <- g(1); pos <- as.integer(g(2)); ref <- g(3); alt <- g(4); type <- g(5)
key <- function(n) paste(chrom[match(n, names(v))], pos[match(n, names(v))], ref[match(n, names(v))],
                         alt[match(n, names(v))], sep = ":")
indels <- write_vcf("CELL_1.indels.vcf", chrom, pos, ref, alt, "GT", rep("0/1", length(v)))
exclude <- write_vcf("exclude.vcf", "chr1", 1000, "AT", "ATT", "GT", "0/1")
# context bed as get_context.R writes it (chrom without "chr", 0-based start, end), not in VCF order
has <- !is.na(type)
bed <- data.frame(sub("^chr", "", chrom), pos - 1L, pos + nchar(ref) - 1L,
                  paste0("AAAAAAAAAA(", type, ")CCCCCCCCCC"), ".", "+")[has, ][sum(has):1, ]
write.table(bed, "context.bed", sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

check_ok(run_script("excludeIndels.R", c(indels, "context.bed", exclude, "CELL_1.indels.ptato.vcf")), "excludeIndels.R")
out <- readVcf("CELL_1.indels.ptato.vcf")
stopifnot(identical(vcf_keys("CELL_1.indels.ptato.vcf"), key(names(v))[order(chrom, pos)]))
prob <- geno(out)$PTAprob[, 1, , drop = TRUE]               # variants x 3 models
rownames(prob) <- vcf_keys("CELL_1.indels.ptato.vcf")
one <- key(c("excluded", "c_ins5", "t_ins5"))
stopifnot(all(prob[one, ] == 1), all(prob[setdiff(rownames(prob), one), ] == 0))

check_ok(run_script("ptatoIndelFilter.R", c("CELL_1.indels.ptato.vcf", "filtered.vcf")), "ptatoIndelFilter.R")
stopifnot(identical(sort(vcf_keys("filtered.vcf")), sort(key(c("t_ins4", "del", "no_ctx", "big_del")))))

# a cell without indels (empty context bed too): header only through both steps
empty <- write_vcf("EMPTY.indels.vcf", character(), integer(), character(), character(), "", character())
invisible(file.create("empty.bed"))
check_ok(run_script("excludeIndels.R", c(empty, "empty.bed", exclude, "EMPTY.indels.ptato.vcf")), "excludeIndels.R (empty)")
check_ok(run_script("ptatoIndelFilter.R", c("EMPTY.indels.ptato.vcf", "empty_filtered.vcf")), "ptatoIndelFilter.R (empty)")
stopifnot(length(vcf_keys("empty_filtered.vcf")) == 0)
cat("excludeIndels.R + ptatoIndelFilter.R: all checks passed\n")
