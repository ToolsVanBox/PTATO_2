#!/usr/bin/env Rscript
# bgzip + tabix (VCF preset) for each VCF given: <f> -> <f>.gz and <f>.gz.tbi, with Rsamtools (htslib; installed
# with VariantAnnotation in the ptato_r image). Runs at the end of the R steps, so the compressed copy no longer
# needs a separate TABIX_BGZIPTABIX task (on Google Batch every task waits ~2 min for its VM). Same records as
# `bgzip -c f > f.gz; tabix -p vcf f.gz`; the compressed bytes may differ (htslib version), the content does not.
#
#   bgzip_tabix.R a.vcf [b.vcf ...]
suppressMessages(library(Rsamtools))
paths <- commandArgs(trailingOnly = TRUE)
if (length(paths) == 0) stop("usage: bgzip_tabix.R file.vcf [file.vcf ...]")
for (f in paths) {
  gz <- bgzip(f, paste0(f, ".gz"), overwrite = TRUE)
  invisible(indexTabix(gz, format = "vcf"))
}
