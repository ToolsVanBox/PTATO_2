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
walker_vcf_fname <- args[2]
ptaprob_cutoff_fname <- args[3]
out_vcf_fname <- args[4]
# WS below this = Walker contradicts (optional; thresholds.ini [PTATO] walker_contradicted_ws; default 1)
contradicted_ws <- if (length(args) >= 5) as.numeric(args[5]) else 1
# known population variants (e.g. GNOMAD_COMMON; optional): never PASS; the number that would have passed is written
# to the header (##PTATO_KnownVariantExcluded) - an estimate of germline leakage into the calls
known_key <- if (length(args) >= 6) args[6] else ""
if (known_key == "-") known_key <- ""
# fail flags (thresholds.ini [PTATO] fail_info_flags, e.g. GATK_1000G_PON; optional, comma-separated, "-" = none):
# never PASS; the number that would have passed is written to the header (##PTATO_FailFlagExcluded)
fail_flag_keys <- if (length(args) >= 7) args[7] else ""

ptato_vcf <- readVcf( ptato_vcf_fname )

# A cell without variants: write the header only
if (nrow(ptato_vcf) == 0) {
  meta(header(ptato_vcf))$PTAprobCutoff <- DataFrame("Value" = '"0.5 (NA - NA)"', row.names = "PTAprobCutoff")
  outvcf <- file(out_vcf_fname, open="a")
  writeVcf(ptato_vcf, outvcf)
  quit(save = "no")
}

walker_vcf <- readVcf( walker_vcf_fname )

ptato_gr <- granges(ptato_vcf)
ptato_gr_df <- as.data.frame(ptato_gr)
PTAprob1 <- as.numeric(geno(ptato_vcf)$PTAprob[,,1])
PTAprob2 <- as.numeric(geno(ptato_vcf)$PTAprob[,,2])
PTAprob3 <- as.numeric(geno(ptato_vcf)$PTAprob[,,3])
PTAprob <- PTAprob1
PTAprob[which(is.na(PTAprob))] <- PTAprob2[which(is.na(PTAprob))]
PTAprob[which(is.na(PTAprob))] <- PTAprob3[which(is.na(PTAprob))]

ptato_gr_df$PTAprob <- PTAprob

walker_gr <- granges(walker_vcf)
walker_gr_df <- as.data.frame(walker_gr)
walker_gr_df$WS <- as.numeric(geno(walker_vcf)$WS)

PTAprob_cutoff_values <- read.table(ptaprob_cutoff_fname)
PTAprob_cutoff <- as.numeric(PTAprob_cutoff_values[1])
if (is.na(PTAprob_cutoff)) {
  PTAprob_cutoff <- 0.5
}
PTAprob_cutoff_conf <- paste(as.numeric(PTAprob_cutoff_values[2]),'-',as.numeric(PTAprob_cutoff_values[3]))

known <- known_variant(ptato_vcf, known_key)
known_excluded <- sum(known & !is.na(ptato_gr_df$PTAprob) & ptato_gr_df$PTAprob <= PTAprob_cutoff)
would_pass <- !is.na(ptato_gr_df$PTAprob) & ptato_gr_df$PTAprob <= PTAprob_cutoff & !known
ff <- fail_flags(ptato_vcf, fail_flag_keys, would_pass)
myfilteredrows <- which(would_pass & !ff$fail)
ptatofilter_vcf <- ptato_vcf[myfilteredrows,]
meta(header(ptatofilter_vcf))$PTATO_FailFlagExcluded <- DataFrame("Value" = ff$header, row.names = "PTATO_FailFlagExcluded")
meta(header(ptatofilter_vcf))$PTATO_KnownVariantExcluded <- DataFrame(
  "Value" = paste0('"', known_excluded, ' (INFO/', known_key, ' >= 1, PTAprob <= cutoff; not PASS)"'),
  row.names = "PTATO_KnownVariantExcluded")

# Walker (linked reads): flag, do not filter (decided 2026-10-08). v1 had a line meant to remove WS < 1 calls whose
# result was never assigned, so it did nothing. Now a PASS call that Walker contradicts in this cell (WS < 1; no WS =
# no informative reads) gets INFO/WalkerContradicted. Matched on CHROM:POS:REF:ALT, not on row names.
vkey <- function(v) {
  rr <- rowRanges(v)
  paste(as.character(seqnames(rr)), start(rr), as.character(rr$REF),
        vapply(rr$ALT, function(x) as.character(x)[1], ""), sep = ":")
}
contradicted <- vkey(walker_vcf)[which(walker_gr_df$WS < contradicted_ws)]
flag_row <- DataFrame(Number = "0", Type = "Flag",
                      Description = paste0("Walker (linked reads) contradicts this variant in this cell (WS < ", contradicted_ws,
                                           "); flag only, not filtered"))
rownames(flag_row) <- "WalkerContradicted"
info(header(ptatofilter_vcf)) <- rbind(info(header(ptatofilter_vcf)), flag_row)
info(ptatofilter_vcf)$WalkerContradicted <- vkey(ptatofilter_vcf) %in% contradicted

meta(header(ptatofilter_vcf))$PTAprobCutoff <- DataFrame("Value" = paste0('"', PTAprob_cutoff, ' (', PTAprob_cutoff_conf, ')', '"'), row.names = "PTAprobCutoff")

outvcf <- file(out_vcf_fname, open="a")
writeVcf(ptatofilter_vcf, outvcf)
