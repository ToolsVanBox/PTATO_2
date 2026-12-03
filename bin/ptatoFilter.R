#!/usr/bin/env Rscript
library(VariantAnnotation)
.getSourceDir <- function() {
  cmdArgs <- commandArgs(trailingOnly=FALSE)
  dirname(gsub("--file=", "", cmdArgs[grep("--file=", cmdArgs)]))
}
source(file.path(.getSourceDir(), "functions", "known_variant.R"))
source(file.path(.getSourceDir(), "functions", "dioscuri.R"))

# Get arguments
#   ptatoFilter.R <snvs.ptato.vcf> <dioscuri.vcf> <ptaprobcutoff.txt> <out.vcf> [override [purity_warn [known_key [fail_flags]]]]
# override: True / False (thresholds.ini [PTATO] dioscuri_override; default True): Dioscuri decides the calls it scores
# (functions/dioscuri.R); purity_warn: admixture from which the cell gets a warning ([PTATO] dioscuri_purity_warn, 0.03)
args = commandArgs(trailingOnly=TRUE)
ptato_vcf_fname <- args[1]
dioscuri_vcf_fname <- args[2]
ptaprob_cutoff_fname <- args[3]
out_vcf_fname <- args[4]
override <- if (length(args) >= 5) toupper(args[5]) %in% c("TRUE", "T", "YES", "1") else TRUE
purity_warn <- if (length(args) >= 6) as.numeric(args[6]) else 0.03
# known population variants (e.g. GNOMAD_COMMON; optional): never PASS; the number that would have passed is written
# to the header (##PTATO_KnownVariantExcluded) - an estimate of germline leakage into the calls
known_key <- if (length(args) >= 7) args[7] else ""
if (known_key == "-") known_key <- ""
# fail flags (thresholds.ini [PTATO] fail_info_flags, e.g. GATK_1000G_PON; optional, comma-separated, "-" = none):
# never PASS; the number that would have passed is written to the header (##PTATO_FailFlagExcluded)
fail_flag_keys <- if (length(args) >= 8) args[8] else ""

ptato_vcf <- readVcf( ptato_vcf_fname )

# A cell without variants: write the header only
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
PTAprob[which(is.na(PTAprob))] <- PTAprob2[which(is.na(PTAprob))]
PTAprob[which(is.na(PTAprob))] <- PTAprob3[which(is.na(PTAprob))]

ptato_gr_df$PTAprob <- PTAprob

PTAprob_cutoff_values <- read.table(ptaprob_cutoff_fname)
PTAprob_cutoff <- as.numeric(PTAprob_cutoff_values[1])
if (is.na(PTAprob_cutoff)) {
  PTAprob_cutoff <- 0.5
}
PTAprob_cutoff_conf <- paste(as.numeric(PTAprob_cutoff_values[2]),'-',as.numeric(PTAprob_cutoff_values[3]))

# Dioscuri class and copy-number region of each record in this cell (matched on CHROM:POS:REF:ALT)
dio <- read_dioscuri(dioscuri_vcf_fname)
keys <- vkey(ptato_vcf)
m <- match(keys, dio$df$key)
cls <- dio$df$DSC[m]
region <- dio$df$DSR[m]
purity <- dioscuri_purity(dioscuri_vcf_fname, dio$sample)
if (!is.na(purity) && purity >= purity_warn) {
  message("ptatoFilter.R: WARNING admixture (Dioscuri purity) ", purity, " >= ", purity_warn)
}

pass_ptaprob <- !is.na(ptato_gr_df$PTAprob) & ptato_gr_df$PTAprob <= PTAprob_cutoff
decision <- dioscuri_decide(pass_ptaprob, cls, region, override = override)
known <- known_variant(ptato_vcf, known_key)
known_excluded <- sum(known & decision$pass)
would_pass <- decision$pass & !known
ff <- fail_flags(ptato_vcf, fail_flag_keys, would_pass)
final <- would_pass & !ff$fail
myfilteredrows <- which(final)
ptatofilter_vcf <- ptato_vcf[myfilteredrows,]
meta(header(ptatofilter_vcf))$PTATO_FailFlagExcluded <- DataFrame("Value" = ff$header, row.names = "PTATO_FailFlagExcluded")
meta(header(ptatofilter_vcf))$PTATO_KnownVariantExcluded <- DataFrame(
  "Value" = paste0('"', known_excluded, ' (INFO/', known_key, ' >= 1, would PASS; not PASS)"'),
  row.names = "PTATO_KnownVariantExcluded")

# Dioscuri per PASS record: class, copy-number region, what decided PASS; counts in the header
ptatofilter_vcf <- dioscuri_info_header(ptatofilter_vcf)
info(ptatofilter_vcf)$DIOSCURI_CLASS <- cls[myfilteredrows]
info(ptatofilter_vcf)$DIOSCURI_CNV <- region[myfilteredrows]
info(ptatofilter_vcf)$PASS_BASIS <- decision$basis[myfilteredrows]
hard <- known | ff$fail
ptatofilter_vcf <- dioscuri_meta(ptatofilter_vcf,
  rescued = sum(final & !pass_ptaprob),
  removed = sum(pass_ptaprob & !decision$pass & !hard),
  cnv_region = sum(!is.na(region) & region != "" & !is.na(cls)),
  purity = purity, purity_warn = purity_warn, override = override)

meta(header(ptatofilter_vcf))$PTAprobCutoff <- DataFrame("Value" = paste0('"', PTAprob_cutoff, ' (', PTAprob_cutoff_conf, ')', '"'), row.names = "PTAprobCutoff")

outvcf <- file(out_vcf_fname, open="a")
writeVcf(ptatofilter_vcf, outvcf)
