#!/usr/bin/env Rscript
# Base-R test of bin/functions/indel_muttype.R:  Rscript tests/R/test_indel_muttype.R
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "..", "..", "bin", "functions", "indel_muttype.R"))
# VCF order (chrom, POS-1, end): an insertion and a deletion at the same start, a chr-prefixed name, one missing
vcf <- data.frame(chrom = c("chr2", "1", "1", "1"), start0 = c(499, 299, 99, 99), end = c(500, 300, 100, 103))
# context bed: sorted (not VCF order), names without chr, one indel missing (not in the bed)
bed <- data.frame(V1 = c("1", "1", "2"), V2 = c(99, 99, 499), V3 = c(100, 103, 500),
                  V4 = c("AAAAA(C_insertion-5+)TTTTT", "AAAAA(3bp_deletion)TTTTT", "GGGGG(T_insertion-1)CCCCC"))
got <- indel_muttype(vcf$chrom, vcf$start0, vcf$end, bed$V1, bed$V2, bed$V3, bed$V4)
stopifnot(identical(got, c("T_insertion-1", NA, "C_insertion-5+", "3bp_deletion")))
# the old merge(..., sort = FALSE) on the same data gives rows in another order than the VCF
old <- merge(data.frame(seqnames = sub("^chr", "", vcf$chrom), start = vcf$start0, end = vcf$end),
             data.frame(seqnames = bed$V1, start = bed$V2, end = bed$V3, muttype = gsub(".+\\((.+)\\).+", "\\1", bed$V4)),
             by = c("seqnames", "start", "end"), all.x = TRUE, sort = FALSE)
cat("old merge order (muttype):", paste(old$muttype, collapse = ", "), "\n")
cat("new, VCF order (muttype):  ", paste(got, collapse = ", "), "\n")
# merge moves the unmatched row to the end, so by position its types belong to other indels (the v1 bug)
stopifnot(!identical(old$muttype, got))
cat("indel_muttype: all checks passed\n")
