#!/usr/bin/env Rscript
# cutoff_stability.R - is a cell's PTAprob cutoff stable under tiny changes of its scores?
#
#   Rscript tools/cutoff_stability.R <cell>.snvs.ptato.vcf.gz <cell>.walker.vcf.gz <ptatoCutoff.R> \
#       [n = 20] [sd = 0.005] [ref_genome = BSgenome.Hsapiens.UCSC.hg38] [prec_cutoff = 0.5]
#
# Writes n copies of the scored VCF with every PTAprob (all three models) shifted by normal noise (sd, kept in 0-1,
# missing values stay missing), runs the given ptatoCutoff.R on each (unchanged), and prints the cutoffs: the
# original, each copy, and a summary (counts only, no variants). A stable method gives about the same cutoff every
# time; a cutoff that jumps between values under noise far below any real effect shows the method is unstable.
suppressMessages(library(VariantAnnotation))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: cutoff_stability.R scored.vcf.gz walker.vcf.gz ptatoCutoff.R [n] [sd] [ref_genome] [prec]")
scored <- args[1]; walker <- args[2]; cutoff_script <- args[3]
n <- if (length(args) >= 4) as.integer(args[4]) else 20L
noise_sd <- if (length(args) >= 5) as.numeric(args[5]) else 0.005
ref_genome <- if (length(args) >= 6) args[6] else "BSgenome.Hsapiens.UCSC.hg38"
prec <- if (length(args) >= 7) args[7] else "0.5"
set.seed(20261029)

run_cutoff <- function(vcf_path, tag) {
  out <- suppressWarnings(system2("Rscript", c(cutoff_script, vcf_path, walker, ref_genome, prec,
                                               file.path(tempdir(), paste0(tag, ".table.txt"))),
                                  stdout = TRUE, stderr = FALSE))
  v <- suppressWarnings(as.numeric(strsplit(trimws(tail(c("NA NA NA", out), 1)), "\\s+")[[1]]))
  c(v, NA, NA, NA)[1:3]
}

vcf <- readVcf(scored)
p <- geno(vcf)$PTAprob                                   # samples x 1 x 3 (Number=3)
res <- rbind(c(run = 0, run_cutoff(scored, "orig")))
for (i in seq_len(n)) {
  q <- p
  vals <- as.numeric(q)
  ok <- !is.na(vals)
  vals[ok] <- pmin(1, pmax(0, vals[ok] + rnorm(sum(ok), 0, noise_sd)))
  q[] <- vals
  v2 <- vcf
  geno(v2)$PTAprob <- q
  f <- file.path(tempdir(), sprintf("noise_%02d.vcf", i))
  writeVcf(v2, f)
  res <- rbind(res, c(run = i, run_cutoff(f, sprintf("noise_%02d", i))))
  unlink(f)
}
colnames(res) <- c("run", "cutoff", "cutoff_walker", "cutoff_cossim")
cat(sprintf("variants: %d; noise sd: %g; runs: %d\n", nrow(vcf), noise_sd, n))
print(as.data.frame(res), row.names = FALSE)
r <- res[res[, "run"] > 0, , drop = FALSE]
cat("\ncutoff over the noisy runs: distinct values:", paste(sort(unique(round(r[, "cutoff"], 4))), collapse = " "),
    "\n  min", min(r[, "cutoff"], na.rm = TRUE), " median", median(r[, "cutoff"], na.rm = TRUE),
    " max", max(r[, "cutoff"], na.rm = TRUE), " original", res[1, "cutoff"], "\n")
cat("cosine half: distinct values:", paste(sort(unique(round(r[, "cutoff_cossim"], 4))), collapse = " "), "\n")
