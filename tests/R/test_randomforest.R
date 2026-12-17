#!/usr/bin/env Rscript
# Synthetic test of bin/test_randomforest.R (needs randomForest):  Rscript tests/R/test_randomforest.R
# A tiny forest scores feature x = 1 as PTA (PTAprob ~1) and x = 0 as not (PTAprob ~0); x alternates along the VCF,
# so a score written to the wrong variant shows. One VCF variant has no feature row (as get_context.R drops
# multi-allelic and unknown-contig variants): it must get no PTAprob, and the variants after it keep their own.
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "helpers.R"))
suppressMessages(library(randomForest))

set.seed(1)
train <- data.frame(x = rep(0:1, 100) + rnorm(200, 0, 0.05), p_binom = rnorm(200))
train$label <- factor(ifelse(train$x > 0.5, "PTA", "other"))
m <- randomForest(label ~ x + p_binom, data = train, ntree = 50)
m2 <- randomForest(label ~ x, data = train, ntree = 50)   # like the real models 2/3: without allelic imbalance
saveRDS(list(all = m, ab = m2, repliseq = m2), "rf.rds")

n <- 10
chrom <- rep(c("1", "2"), each = n / 2); pos <- rep(seq(1000, by = 1000, length.out = n / 2), 2)
x <- rep(0:1, length.out = n)
vcf <- write_vcf("CELL_1.snvs.vcf", chrom, pos, "C", "T", "GT", rep("0/1", n))
missing <- 3                                          # the 3rd variant has no feature row
feat <- data.frame(CHROM = chrom, START = pos - 1, END = pos, DONOR_ID = "DONOR_1", x = x, p_binom = 0)[-missing, ]
feat$p_binom[1] <- -Inf                               # log(0): set to NA by the script, model 2/3 still score it
saveRDS(feat[nrow(feat):1, ], "rftable.rds")          # not in VCF order

check_ok(run_script("test_randomforest.R", c("rf.rds", "rftable.rds", vcf, "CELL_1.snvs.ptato.vcf")),
         "test_randomforest.R")
out <- readVcf("CELL_1.snvs.ptato.vcf")
stopifnot(nrow(out) == n)
prob <- geno(out)$PTAprob[, 1, 2]                      # model 2 (model 1 is NA where p_binom is NA)
key <- paste(seqnames(out), start(out))
want <- setNames(x, paste(chrom, pos))[key]
cat("PTAprob (model 2) by expected class: x=1", round(prob[want == 1], 2), "| x=0", round(prob[want == 0], 2), "\n")
stopifnot(is.na(prob[key == paste(chrom, pos)[missing]]))
ok <- key != paste(chrom, pos)[missing]
stopifnot(all(prob[ok & want == 1] > 0.8), all(prob[ok & want == 0] < 0.2))

# no variants and an empty table: header only
empty <- write_vcf("EMPTY.snvs.vcf", character(), integer(), character(), character(), "", character())
saveRDS(feat[0, ], "empty.rds")
check_ok(run_script("test_randomforest.R", c("rf.rds", "empty.rds", empty, "empty.ptato.vcf")), "test_randomforest.R (empty)")
stopifnot(length(vcf_keys("empty.ptato.vcf")) == 0)

# with the BSgenome (5th / 6th argument): INFO/HOMOPOLYMER_LEN and SBS57_CANDIDATE (T / A in a run >= 10).
# Runs found in hg38 chr1 with Biostrings, independently of bin/functions/homopolymer.R
suppressMessages(library(BSgenome.Hsapiens.UCSC.hg38))
g <- BSgenome.Hsapiens.UCSC.hg38
reg_start <- 2000001L
reg <- getSeq(g, "chr1", reg_start, reg_start + 999999L)
runs <- function(base) {               # maximal runs of one base: start (genome) and length
  r <- reduce(IRanges(start(matchPattern(base, reg)), width = 1))
  data.frame(start = start(r) + reg_start - 1L, len = width(r))
}
rt <- runs("T"); ra <- runs("A"); rc <- runs("C")
t12 <- rt[rt$len == 12, ][1, ]; a10 <- ra[ra$len == 10, ][1, ]; t5 <- rt[rt$len == 5, ][1, ]; c10 <- rc[rc$len >= 10, ][1, ]
single <- rt[rt$len == 1, ][1, ]
hp <- data.frame(pos = c(t12$start + 5L, a10$start, t5$start + 2L, c10$start + 1L, single$start),
                 ref = c("T", "A", "T", "C", "T"), alt = c("C", "C", "G", "T", "C"),
                 len = c(12L, 10L, 5L, c10$len, 1L), sbs57 = c(TRUE, TRUE, FALSE, FALSE, FALSE))
stopifnot(!anyNA(hp$pos))
hp_vcf <- write_vcf("CELL_1.hp.snvs.vcf", rep("1", nrow(hp)), hp$pos, hp$ref, hp$alt, "GT", rep("0/1", nrow(hp)))
saveRDS(data.frame(CHROM = "1", START = hp$pos - 1, END = hp$pos, DONOR_ID = "DONOR_1", x = 0, p_binom = 0), "hp.rds")
check_ok(run_script("test_randomforest.R", c("rf.rds", "hp.rds", hp_vcf, "hp.ptato.vcf", "BSgenome.Hsapiens.UCSC.hg38", "10")),
         "test_randomforest.R (homopolymer)")
ho <- readVcf("hp.ptato.vcf")
o <- match(start(ho), hp$pos)
stopifnot(identical(as.integer(info(ho)$HOMOPOLYMER_LEN), hp$len[o]), identical(info(ho)$SBS57_CANDIDATE, hp$sbs57[o]))
# threshold 13: the 12-T run no longer counts
check_ok(run_script("test_randomforest.R", c("rf.rds", "hp.rds", hp_vcf, "hp13.ptato.vcf", "BSgenome.Hsapiens.UCSC.hg38", "13")),
         "test_randomforest.R (homopolymer, 13)")
stopifnot(!any(info(readVcf("hp13.ptato.vcf"))$SBS57_CANDIDATE))
# empty VCF with the genome: header lines only
check_ok(run_script("test_randomforest.R", c("rf.rds", "empty.rds", empty, "empty_hp.ptato.vcf", "BSgenome.Hsapiens.UCSC.hg38", "10")),
         "test_randomforest.R (empty, homopolymer)")
stopifnot("SBS57_CANDIDATE" %in% rownames(info(header(readVcf("empty_hp.ptato.vcf")))))
cat("test_randomforest.R: all checks passed\n")
