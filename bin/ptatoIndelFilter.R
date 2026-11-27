#!/usr/bin/env Rscript
library(VariantAnnotation)
.getSourceDir <- function() {
  cmdArgs <- commandArgs(trailingOnly=FALSE)
  dirname(gsub("--file=", "", cmdArgs[grep("--file=", cmdArgs)]))
}
source(file.path(.getSourceDir(), "functions", "known_variant.R"))

# Get arguments
args = commandArgs(trailingOnly=TRUE)
ptato_vcf_fname <- args[1]
out_vcf_fname <- args[2]
# known population variants (e.g. GNOMAD_COMMON; optional): never PASS, counted in the header (as ptatoFilter.R)
known_key <- if (length(args) >= 3) args[3] else ""
if (known_key == "-") known_key <- ""
# fail flags (e.g. GATK_1000G_PON; optional, comma-separated, "-" = none): never PASS, counted in the header (as ptatoFilter.R)
fail_flag_keys <- if (length(args) >= 4) args[4] else ""

ptato_vcf <- readVcf( ptato_vcf_fname )

# A cell without indels: write the header only
if (nrow(ptato_vcf) == 0) {
  meta(header(ptato_vcf))$PTAprobCutoff <- DataFrame("Value" = '"0.5 (NA - NA)"', row.names = "PTAprobCutoff")
  outvcf <- file(out_vcf_fname, open="a")
  writeVcf(ptato_vcf, outvcf)
  quit(save = "no")
}

ptato_gr <- granges(ptato_vcf)
ptato_gr_df <- as.data.frame(ptato_gr)
PTAprob1 <- as.numeric(geno(ptato_vcf)$PTAprob[,,1])
PTAprob2 <- as.numeric(geno(ptato_vcf)$PTAprob[,,2])
PTAprob3 <- as.numeric(geno(ptato_vcf)$PTAprob[,,3])
PTAprob <- PTAprob1

ptato_gr_df$PTAprob <- PTAprob

PTAprob_cutoff <- 0.5
PTAprob_cutoff_conf <- "NA - NA"
known <- known_variant(ptato_vcf, known_key)
known_excluded <- sum(known & !is.na(ptato_gr_df$PTAprob) & ptato_gr_df$PTAprob <= PTAprob_cutoff)
would_pass <- !is.na(ptato_gr_df$PTAprob) & ptato_gr_df$PTAprob <= PTAprob_cutoff & !known
ff <- fail_flags(ptato_vcf, fail_flag_keys, would_pass)
myfilteredrows <- which(would_pass & !ff$fail)

ptatofilter_vcf <- ptato_vcf[myfilteredrows,]
meta(header(ptatofilter_vcf))$PTATO_FailFlagExcluded <- DataFrame("Value" = ff$header, row.names = "PTATO_FailFlagExcluded")
meta(header(ptatofilter_vcf))$PTATO_KnownVariantExcluded <- DataFrame(
  "Value" = paste0('"', known_excluded, ' (INFO/', known_key, ' >= 1, PTAprob <= 0.5; not PASS)"'),
  row.names = "PTATO_KnownVariantExcluded")

meta(header(ptatofilter_vcf))$PTAprobCutoff <- DataFrame("Value" = paste0('"', PTAprob_cutoff, ' (', PTAprob_cutoff_conf, ')', '"'), row.names = "PTAprobCutoff")

outvcf <- file(out_vcf_fname, open="a")
writeVcf(ptatofilter_vcf, outvcf)
