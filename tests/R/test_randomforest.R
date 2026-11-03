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
cat("test_randomforest.R: all checks passed\n")
