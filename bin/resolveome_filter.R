#!/usr/bin/env Rscript
# ResolveOME artefact filter - the filter step of BCN_Nadeu_CustomPTAFiltering/5_3_CustomFilter_filter.R (Nadeu lab),
# same rules and order, in base R (no dplyr / data.table / ggplot2; the statistics plots are left out).
#
#   resolveome_filter.R <samples,comma,separated> <median_vaf_min> <median_vaf_inclusive TRUE|FALSE>
#                       <sd_bpstart_min> <min_alt_reads_strand> <rna_editing_table> <out_prefix>
#
# Reads <sample>.pileup_2_vaf.txt and <sample>.pileup_2_bpstart.txt (resolveome_convert_pileup.py) in the working
# directory, one pair per sample (cells and the normal). A variant (CHROM_POS_REF_ALT) is REMOVED if:
#   1. in every sample with reads of it, it has < min_alt_reads_strand forward AND < min_alt_reads_strand reverse
#      reads, or no SD of the read start positions on either strand;
#   2. its median VAF over those samples is < median_vaf_min (inclusive: equal passes; the original removed equal,
#      with 0.16 - set inclusive FALSE to reproduce it);
#   3. its median SD_BPSTART is <= sd_bpstart_min on a strand that has one (10 for ResolveOME v1, 20 for v2);
#   4. it is an RNA-editing site (REDIportal table: Chrom Position Ref Alt, with header).
# Writes <out_prefix>.removed_sites.tsv (Chrom Position Ref Alt), <out_prefix>.all_variants.tsv and
# <out_prefix>.PASS_variants.tsv (as the original's statistics tables).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 7) stop("usage: resolveome_filter.R samples vaf_min vaf_inclusive sd_min min_alt_strand rna_table out_prefix")
samples        <- strsplit(args[1], ",")[[1]]
vaf_min        <- as.numeric(args[2])
vaf_inclusive  <- toupper(args[3]) %in% c("TRUE", "T", "YES", "1")
sd_min         <- as.numeric(args[4])
min_alt_strand <- as.numeric(args[5])
rna_table      <- args[6]
out_prefix     <- args[7]

read_table <- function(path) {
  d <- read.delim(path, stringsAsFactors = FALSE, colClasses = c(Chrom = "character", Ref = "character",
                                                                   Alt = "character"))
  for (col in c("Forw_SD", "Rev_SD", "VAF")) d[[col]] <- suppressWarnings(as.numeric(d[[col]]))
  d
}
median_by <- function(x, g) {
  m <- tapply(x, g, function(v) median(v, na.rm = TRUE))
  m[match(g, names(m))]
}

## 1. read the tables (VAF from the pile-up with overlap removal, SD_BPSTART from the one without)
cf <- do.call(rbind, lapply(samples, function(s) {
  d1 <- read_table(paste0(s, ".pileup_2_vaf.txt"))
  d2 <- read_table(paste0(s, ".pileup_2_bpstart.txt"))
  d1$Sample <- rep(s, nrow(d1))
  d1$VariantId <- paste(d1$Chrom, d1$Position, d1$Ref, d1$Alt, sep = "_")
  id2 <- paste(d2$Chrom, d2$Position, d2$Ref, d2$Alt, sep = "_")
  d1$Forw_SD <- d2$Forw_SD[match(d1$VariantId, id2)]
  d1$Rev_SD <- d2$Rev_SD[match(d1$VariantId, id2)]
  d1
}))
cat("rows (sample x variant with ALT reads):", nrow(cf), " variants:", length(unique(cf$VariantId)), "\n")
key <- cf[!duplicated(cf$VariantId), c("VariantId", "Chrom", "Position", "Ref", "Alt")]

## 2. median VAF per variant over all samples with ALT reads (before step 3, as the original)
median_vaf <- tapply(cf$VAF, cf$VariantId, function(v) median(v, na.rm = TRUE))

## 3. too few ALT reads on both strands (or no SD on either strand) in EVERY sample -> removed
weak <- (cf$Num_reads_F < min_alt_strand & cf$Num_reads_R < min_alt_strand) | (is.na(cf$Forw_SD) & is.na(cf$Rev_SD))
out_altdepth <- unique(cf$VariantId[weak])
cf <- cf[!weak, ]
out_altdepth <- setdiff(out_altdepth, cf$VariantId)

## 4. per variant (remaining rows): median SD_BPSTART per strand, median VAF
cf$Median_Forw_SD <- median_by(cf$Forw_SD, cf$VariantId)
cf$Median_Rev_SD <- median_by(cf$Rev_SD, cf$VariantId)
mu <- cf[!duplicated(cf$VariantId), ]
mu$Median_VAF <- as.numeric(median_vaf[mu$VariantId])
vaf_pass <- if (vaf_inclusive) mu$Median_VAF >= vaf_min else mu$Median_VAF > vaf_min
mu$Filter_VAF <- ifelse(!is.na(vaf_pass) & vaf_pass, "PASS", "OUT")
# PASS if every strand that has a median SD is above the cutoff (as the original's filter_sd; none -> PASS)
sd_ok <- mapply(function(f, r) all(c(f, r) > sd_min, na.rm = TRUE), mu$Median_Forw_SD, mu$Median_Rev_SD)
mu$Filter_SD_BPSTART <- ifelse(sd_ok, "PASS", "OUT")

## 5. RNA-editing sites
rna <- read.delim(rna_table, stringsAsFactors = FALSE, colClasses = "character")
rna_ids <- paste(rna[[1]], rna[[2]], rna[[3]], rna[[4]], sep = "_")
mu$Filter_RNAediting <- ifelse(mu$VariantId %in% rna_ids, "OUT", "PASS")

## 6. removed = any rule
out_ids <- unique(c(out_altdepth, mu$VariantId[mu$Filter_VAF == "OUT"], mu$VariantId[mu$Filter_SD_BPSTART == "OUT"],
                    mu$VariantId[mu$Filter_RNAediting == "OUT"]))
# the four columns of each removed variant, taken from the tables (not by splitting the id: contig names can
# contain '_', e.g. decoys)
removed <- key[match(out_ids, key$VariantId), c("Chrom", "Position", "Ref", "Alt")]
write.table(removed, paste0(out_prefix, ".removed_sites.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cols <- c("Chrom", "Position", "Ref", "Alt", "VariantId", "Median_VAF", "Median_Forw_SD", "Median_Rev_SD",
          "Filter_VAF", "Filter_SD_BPSTART", "Filter_RNAediting")
write.table(mu[, cols], paste0(out_prefix, ".all_variants.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
pass <- mu$Filter_VAF == "PASS" & mu$Filter_SD_BPSTART == "PASS" & mu$Filter_RNAediting == "PASS"
write.table(mu[pass, cols], paste0(out_prefix, ".PASS_variants.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cat("removed by ALT reads per strand:", length(out_altdepth), "\n")
cat("removed by median VAF:", sum(mu$Filter_VAF == "OUT"), "\n")
cat("removed by median SD_BPSTART:", sum(mu$Filter_SD_BPSTART == "OUT"), "\n")
cat("removed by RNA editing:", sum(mu$Filter_RNAediting == "OUT"), "\n")
cat("removed in total:", length(out_ids), " kept (PASS):", sum(pass), "\n")
