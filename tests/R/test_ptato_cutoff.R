#!/usr/bin/env Rscript
# Synthetic test of bin/ptatoCutoff.R (linked-read half: Dioscuri classes as labels) (needs BSgenome.Hsapiens.UCSC.hg38):  Rscript tests/R/test_ptato_cutoff.R
# Variants at random hg38 positions: "true" calls are transitions with low PTAprob, "artefacts" transversions with
# high PTAprob, so the profiles change along the PTAprob grid and both cutoff halves can be computed. Checks the
# output format, the B1 / B4 rules, determinism (fixed seed) and the edge cases (no / few variants, indel file).
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "helpers.R"))
suppressMessages(library(BSgenome.Hsapiens.UCSC.hg38))
genome <- BSgenome.Hsapiens.UCSC.hg38
ref_genome <- "BSgenome.Hsapiens.UCSC.hg38"

set.seed(1)
chroms <- paste0("chr", 1:22)
n <- 3000
chrom <- sample(chroms, n, replace = TRUE)
pos <- vapply(chrom, function(ch) sample(2e6:(seqlengths(genome)[[ch]] - 2e6), 1), 0)
ctx <- as.character(getSeq(genome, GRanges(chrom, IRanges(pos - 1, pos + 1))))
keep <- !grepl("N", ctx)
chrom <- chrom[keep]; pos <- pos[keep]; ref <- substr(ctx[keep], 2, 2)
is_true <- seq_along(pos) <= 0.6 * length(pos)
transition <- c(A = "G", C = "T", G = "A", T = "C")
transversion <- c(A = "T", C = "A", G = "T", T = "A")
alt <- ifelse(is_true, transition[ref], transversion[ref])
prob <- ifelse(is_true, rbeta(length(pos), 2, 8), rbeta(length(pos), 8, 3))
p1 <- sprintf("%.4f", prob)
p1[sample(length(p1), 0.05 * length(p1))] <- "."           # model 1 missing: model 2 is used
ptaprob <- paste(p1, sprintf("%.4f", prob), sprintf("%.4f", prob), sep = ",")
# one variant next to the N block at the start of chr1 (an N in its context; mut_matrix leaves it out)
n_ref <- as.character(getSeq(genome, "chr1", 10001, 10001))
chrom <- c(chrom, "chr1"); pos <- c(pos, 10001); ref <- c(ref, n_ref); alt <- c(alt, transition[[n_ref]])
ptaprob <- c(ptaprob, "0.1,0.1,0.1"); is_true <- c(is_true, TRUE)

scored <- write_vcf("CELL_1.snvs.ptato.vcf", chrom, pos, ref, alt, "GT:PTAprob", paste0("0/1:", ptaprob),
                    ptaprob_header)
# Dioscuri: some true calls supported, some artefacts contradicted, the rest intermediate or not scored (NA)
dsc <- ifelse(is_true, sample(c("supported", "intermediate", NA), length(pos), TRUE, prob = c(0.3, 0.4, 0.3)),
              sample(c("contradicted", "intermediate", NA), length(pos), TRUE, prob = c(0.3, 0.4, 0.3)))
dioscuri <- write_dioscuri("CELL_1.dioscuri.vcf", chrom, pos, ref, alt, dsc)

cutoff <- function(vcf, prec = "0.5", extra = character(), table = "table.txt", dio = dioscuri) {
  res <- run_script("ptatoCutoff.R", c(vcf, dio, ref_genome, prec, table, extra))
  check_ok(res, "ptatoCutoff.R")
  tok <- strsplit(trimws(tail(res$out, 1)), "\\s+")[[1]]
  stopifnot(length(tok) == 3)
  list(tok = tok, num = suppressWarnings(as.numeric(tok)), err = res$err)
}

# default (25 replicates, sd 0.005): both halves, final = their mean, fast profiles used
a <- cutoff(scored)
cat("cutoff (final, dioscuri, cosine):", a$tok, "\n")
stopifnot(!anyNA(a$num), a$num[2] > 0.2, a$num[2] < 0.8, a$num[3] >= 0.1, a$num[3] <= 0.8,
          abs(a$num[1] - mean(a$num[2:3])) < 1e-9)
stopifnot(any(grepl("median of 25 computations \\(noise sd 0.005\\)", a$err)), !any(grepl("v1 route", a$err)))
tab <- read.table("table.txt", header = TRUE)
stopifnot(nrow(tab) == 101, identical(colnames(tab)[1:3], c("PTAprob_cutoff", "TP", "FP")))
# labels = Dioscuri classes: TP + FN = supported calls, FP + TN = contradicted calls (intermediate / unscored left out)
stopifnot(all(tab$TP + tab$FN == sum(dsc == "supported", na.rm = TRUE)),
          all(tab$FP + tab$TN == sum(dsc == "contradicted", na.rm = TRUE)))

# deterministic (fixed seed)
b <- cutoff(scored)
stopifnot(identical(a$tok, b$tok))

# calls in copy-number / LOH regions (DSR) are left out of the labels: all supported calls in a region -> no
# linked-read half (NA), the cosine half alone
dio_cnv <- write_dioscuri("CELL_1.cnv.dioscuri.vcf", chrom, pos, ref, alt, dsc,
                          region = ifelse(!is.na(dsc) & dsc == "supported", "CN3", NA))
n <- cutoff(scored, dio = dio_cnv, table = "table_cnv.txt")
stopifnot(is.na(n$num[2]), n$num[1] == n$num[3])
stopifnot(all(read.table("table_cnv.txt", header = TRUE)$TP == 0))
# no Dioscuri records at all: the cosine half alone
dio_none <- write_dioscuri("NONE.dioscuri.vcf", character(), integer(), character(), character(), character())
n0 <- cutoff(scored, dio = dio_none, table = "table_none.txt")
stopifnot(is.na(n0$num[2]), n0$num[1] == n0$num[3], n0$num[3] == a$num[3])

# known population variants (8th argument): left out of the calibration = the same result as without those records
kn <- seq_along(pos) %% 7 == 0
scored_k <- write_vcf("CELL_1.known.snvs.ptato.vcf", chrom, pos, ref, alt, "GT:PTAprob", paste0("0/1:", ptaprob),
                      c(ptaprob_header, gnomad_header), info = ifelse(kn, "GNOMAD_COMMON=1", "."))
scored_wo <- write_vcf("CELL_1.without.snvs.ptato.vcf", chrom[!kn], pos[!kn], ref[!kn], alt[!kn], "GT:PTAprob",
                       paste0("0/1:", ptaprob[!kn]), ptaprob_header)
k1 <- cutoff(scored_k, extra = c("25", "0.005", "GNOMAD_COMMON"), table = "table_k.txt")
k0 <- cutoff(scored_wo, extra = c("25", "0.005"), table = "table_wo.txt")
stopifnot(identical(k1$tok, k0$tok), any(grepl("Left out of the cutoff calibration", k1$err)))
# known key + fail flag, comma-separated (as modules.config passes them): a flagged record is left out as well
pon_header <- '##INFO=<ID=GATK_1000G_PON,Number=0,Type=Flag,Description="In the panel of normals">'
kp <- seq_along(pos) %% 7 == 3
scored_kp <- write_vcf("CELL_1.kp.snvs.ptato.vcf", chrom, pos, ref, alt, "GT:PTAprob", paste0("0/1:", ptaprob),
                       c(ptaprob_header, gnomad_header, pon_header),
                       info = ifelse(kn, "GNOMAD_COMMON=1", ifelse(kp, "GATK_1000G_PON", ".")))
scored_wo2 <- write_vcf("CELL_1.without2.snvs.ptato.vcf", chrom[!kn & !kp], pos[!kn & !kp], ref[!kn & !kp],
                        alt[!kn & !kp], "GT:PTAprob", paste0("0/1:", ptaprob[!kn & !kp]), ptaprob_header)
kp1 <- cutoff(scored_kp, extra = c("25", "0.005", "GNOMAD_COMMON,GATK_1000G_PON"), table = "table_kp.txt")
kp0 <- cutoff(scored_wo2, extra = c("25", "0.005", "-"), table = "table_wo2.txt")
stopifnot(identical(kp1$tok, kp0$tok))

# linked-read precision below the threshold: the cosine half alone (B1: compared as a number)
p <- cutoff(scored, prec = "1.01")
stopifnot(p$num[1] == p$num[3], p$num[2] == a$num[2])

# 1 replicate, no noise = the single v1 computation
s <- cutoff(scored, extra = c("1", "0"))
stopifnot(!is.na(s$num[3]), any(grepl("median of 1 computations \\(noise sd 0\\)", s$err)))

# few variants: no cosine clustering possible -> no crash, the linked-read half alone (or NA)
few <- head(order(is_true, decreasing = TRUE), 12)
few_vcf <- write_vcf("FEW.snvs.ptato.vcf", chrom[few], pos[few], ref[few], alt[few], "GT:PTAprob",
                     paste0("0/1:", ptaprob[few]), ptaprob_header)
f <- cutoff(few_vcf)
stopifnot(is.na(f$num[3]) || f$num[1] == f$num[3] || abs(f$num[1] - mean(f$num[2:3])) < 1e-9)

# no variants: "NA NA NA"
empty <- write_vcf("EMPTY.snvs.ptato.vcf", character(), integer(), character(), character(), "", character(),
                   ptaprob_header)
e <- cutoff(empty)
stopifnot(identical(e$tok, c("NA", "NA", "NA")))

# an indel file (name contains indels.ptato; not used by the pipeline): linked-read half only, printed as "linked linked NA"
indel_vcf <- file.path(work_dir, "CELL_1.indels.ptato.vcf.gz")
invisible(file.copy(c(scored, paste0(scored, ".tbi")), c(indel_vcf, paste0(indel_vcf, ".tbi"))))
i <- cutoff(indel_vcf)
stopifnot(i$tok[3] == "NA", i$tok[1] == i$tok[2], i$num[1] == a$num[2])
# the clustering table for the PostQC report: one row per cutoff of the grid, four clusters, a square similarity matrix
stopifnot(file.exists("table.txt.cosine.tsv"))
cos <- read.delim("table.txt.cosine.tsv", comment.char = "#", check.names = FALSE)
stopifnot(nrow(cos) == 29, ncol(cos) == 3 + 29, setequal(na.omit(unique(cos$cluster)), 1:4),
          grepl("^# cosine_cutoff", readLines("table.txt.cosine.tsv", n = 1)))
cat("ptatoCutoff.R: all checks passed\n")
