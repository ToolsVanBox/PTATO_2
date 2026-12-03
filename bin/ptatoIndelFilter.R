#!/usr/bin/env Rscript
library(VariantAnnotation)
.getSourceDir <- function() {
  cmdArgs <- commandArgs(trailingOnly=FALSE)
  dirname(gsub("--file=", "", cmdArgs[grep("--file=", cmdArgs)]))
}
source(file.path(.getSourceDir(), "functions", "known_variant.R"))
source(file.path(.getSourceDir(), "functions", "dioscuri.R"))

# Get arguments
#   ptatoIndelFilter.R <indels.ptato.vcf> <dioscuri.vcf> <out.vcf> [override [purity_warn [known_key [fail_flags]]]]
# Indel PTAprob is 0 or 1 (excludeIndels.R: 1 = on an indel exclude list or a C/T insertion of 5+ bases); PASS =
# PTAprob <= 0.5, then Dioscuri decides the indels it scores (functions/dioscuri.R; thresholds.ini [PTATO]
# dioscuri_override): contradicted -> not PASS; supported -> PASS, except an indel set to PTAprob 1 by a rule (the
# exclude lists are recurrent PTA artefacts, and in homopolymers the linked-read ALT / REF counts are least reliable).
args = commandArgs(trailingOnly=TRUE)
ptato_vcf_fname <- args[1]
dioscuri_vcf_fname <- args[2]
out_vcf_fname <- args[3]
override <- if (length(args) >= 4) toupper(args[4]) %in% c("TRUE", "T", "YES", "1") else TRUE
purity_warn <- if (length(args) >= 5) as.numeric(args[5]) else 0.03
# known population variants (e.g. GNOMAD_COMMON; optional): never PASS, counted in the header (as ptatoFilter.R)
known_key <- if (length(args) >= 6) args[6] else ""
if (known_key == "-") known_key <- ""
# fail flags (e.g. GATK_1000G_PON; optional, comma-separated, "-" = none): never PASS, counted in the header (as ptatoFilter.R)
fail_flag_keys <- if (length(args) >= 7) args[7] else ""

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
PTAprob <- PTAprob1

ptato_gr_df$PTAprob <- PTAprob

PTAprob_cutoff <- 0.5
PTAprob_cutoff_conf <- "NA - NA"

dio <- read_dioscuri(dioscuri_vcf_fname)
m <- match(vkey(ptato_vcf), dio$df$key)
cls <- dio$df$DSC[m]
region <- dio$df$DSR[m]
purity <- dioscuri_purity(dioscuri_vcf_fname, dio$sample)

pass_ptaprob <- !is.na(ptato_gr_df$PTAprob) & ptato_gr_df$PTAprob <= PTAprob_cutoff
decision <- dioscuri_decide(pass_ptaprob, cls, region, override = override,
                            rescue_ok = is.na(ptato_gr_df$PTAprob) | ptato_gr_df$PTAprob < 1)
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

ptatofilter_vcf <- dioscuri_info_header(ptatofilter_vcf)
info(ptatofilter_vcf)$DIOSCURI_CLASS <- cls[myfilteredrows]
info(ptatofilter_vcf)$DIOSCURI_CNV <- region[myfilteredrows]
info(ptatofilter_vcf)$PASS_BASIS <- decision$basis[myfilteredrows]
ptatofilter_vcf <- dioscuri_meta(ptatofilter_vcf,
  rescued = sum(final & !pass_ptaprob),
  removed = sum(pass_ptaprob & !decision$pass & !(known | ff$fail)),
  cnv_region = sum(!is.na(region) & region != "" & !is.na(cls)),
  purity = purity, purity_warn = purity_warn, override = override)

meta(header(ptatofilter_vcf))$PTAprobCutoff <- DataFrame("Value" = paste0('"', PTAprob_cutoff, ' (', PTAprob_cutoff_conf, ')', '"'), row.names = "PTAprobCutoff")

outvcf <- file(out_vcf_fname, open="a")
writeVcf(ptatofilter_vcf, outvcf)
