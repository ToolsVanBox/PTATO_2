#!/usr/bin/env Rscript
# This script is used to calculate sample-specific PTA probability cutoffs
# The final cutoffs are determined based on two complementary methods: the linked-read (Dioscuri) cutoff and the cosine
# similarity cutoff. Since 2026-12-02 Dioscuri decides the calls it scores (supported / contradicted; ptatoFilter.R), so
# this cutoff decides the rest: the calls without linked-read evidence, Dioscuri's intermediate class and calls in
# copy-number / LOH regions. The Dioscuri classes are still the labels that tell how well PTAprob ranks in this cell.

library(VariantAnnotation)
library(MutationalPatterns)
.getSourceDir <- function() {
  cmdArgs <- commandArgs(trailingOnly=FALSE)
  dirname(gsub("--file=", "", cmdArgs[grep("--file=", cmdArgs)]))
}
source(file.path(.getSourceDir(), "functions", "known_variant.R"))
source(file.path(.getSourceDir(), "functions", "dioscuri.R"))

# Get arguments
#   ptatoCutoff.R <snvs.ptato.vcf> <dioscuri.vcf> <BSgenome> <min_precision> <out_table> [n_replicates noise_sd [exclude_keys]]
args = commandArgs(trailingOnly=TRUE)
ptato_vcf_fname <- args[1]
dioscuri_vcf_fname = args[2]
ref_genome = args[3]
prec_cutoff = args[4]
out_table_fname = args[5]
# Phase B4 (optional; default 25 / 0.005): the cosine cutoff is the median over n_replicates computations on the
# cell's PTAprob plus normal noise (sd = noise_sd, seed fixed). 1 and 0 reproduce the single computation of v1.
n_replicates <- if (length(args) >= 6) as.integer(args[6]) else 25L
noise_sd <- if (length(args) >= 7) as.numeric(args[7]) else 0.005
# Labels: Dioscuri's per-cell classes (FORMAT/DSC; set by Dioscuri at thresholds.ini [Dioscuri] max_fdr / qc_ds_low):
# supported = true, contradicted = false; calls in copy-number / LOH regions (FORMAT/DSR) are left out.
# known population variants and fail flags (thresholds.ini [PTATO] known_variant_info, fail_info_flags, comma-separated;
# optional): left out of the calibration (germline leakage would otherwise count as supported, true calls)
known_key <- if (length(args) >= 8) args[8] else ""
if (known_key == "-") known_key <- ""

library( ref_genome, character.only = TRUE )
genome <- gsub(ref_genome, pattern = ".*\\.", replacement = "") # assuming the ref_genome is BSgenome object (eg BSgenome.Hsapiens.UCSC.hg38)

ptato_vcf <- readVcf( ptato_vcf_fname, genome = genome)
known <- known_variant(ptato_vcf, known_key)
if (any(known)) {
  message("Left out of the cutoff calibration: ", sum(known), " known population variants (INFO/", known_key, ")")
  ptato_vcf <- ptato_vcf[!known, ]
}

ptato_gr <- granges(ptato_vcf)

# A cell without variants: no cutoff can be determined (ptatoFilter then uses its 0.5 default)
if (nrow(ptato_vcf) == 0) {
  write.table( data.frame(), out_table_fname, quote=F, col.names=F, row.names=F)
  cat( "NA", "NA", "NA" )
  quit(save = "no")
}

ptato_gr_df <- as.data.frame(ptato_gr)
# For some variants, not all RF features can be determined. Therefore, PTATO calculates three PTAprobs for each variants: 1 =  RF with all features, 2 = RF without allelic imbalance and 3 = RF without repliseq and allelic imbalance. If PTAprob 1 cannot be determined, PTAprob 2 will be used (and PTAprob 3 if 2 can also not be determined)
PTAprob1 <- as.numeric(geno(ptato_vcf)$PTAprob[,,1])
PTAprob2 <- as.numeric(geno(ptato_vcf)$PTAprob[,,2])
PTAprob3 <- as.numeric(geno(ptato_vcf)$PTAprob[,,3])
PTAprob <- PTAprob1
PTAprob[which(is.na(PTAprob))] <- PTAprob2[which(is.na(PTAprob))]
PTAprob[which(is.na(PTAprob))] <- PTAprob3[which(is.na(PTAprob))]
ptato_gr_df$PTAprob <- PTAprob

# Dioscuri class per call, matched on CHROM:POS:REF:ALT (Walker was matched on CHROM:POS only)
dio <- read_dioscuri(dioscuri_vcf_fname)$df
dio <- dio[!is.na(dio$DSC) & (is.na(dio$DSR) | dio$DSR == ""), ]
m <- match(vkey(ptato_vcf), dio$key)
merged_df <- data.frame(PTAprob = ptato_gr_df$PTAprob, DSC = dio$DSC[m], stringsAsFactors = FALSE)
merged_df <- merged_df[!is.na(merged_df$DSC), ]
merged_df_scores <- merged_df[!is.na(merged_df$PTAprob) & merged_df$DSC %in% c("supported", "contradicted"), ]
is_true <- merged_df_scores$DSC == "supported"

# the linked read (Dioscuri) analysis determined a small set of true and false positive variants
# a range of PTAprob cutoff values is made, and for each cutoff the number of included and excluded linked-read based true and false positives is calculated (with precision, recall, specificity and accuracy)
# the cutoff with the smallest difference between precision and recall is taken as the final linked-read (Dioscuri) cutoff
myresult <- matrix(ncol=10)[-1,]
for (p in seq(0,1,0.01)) {
  TP <- sum(is_true & merged_df_scores$PTAprob <= p)
  FP <- sum(!is_true & merged_df_scores$PTAprob <= p)
  FN <- sum(is_true & merged_df_scores$PTAprob > p)
  TN <- sum(!is_true & merged_df_scores$PTAprob > p)
  precision <- TP / (TP + FP)
  recall <- TP / (TP + FN)
  specificity <- TN / (TN + FP)
  accuracy <- (TP + TN) / (TP + FP + FN + TN)
  F1 = 2 * (precision * recall) / (precision + recall)
  myresult <- rbind(myresult, c(p,TP,FP,FN,TN,precision,recall,specificity,accuracy,F1))
}
colnames(myresult) <- c("PTAprob_cutoff","TP","FP","FN","TN","precision","recall","specificity","accuracy","F1")
myresult <- as.data.frame(myresult)
write.table( myresult, out_table_fname, quote=F, col.names=T, row.names=F)

if (nrow(merged_df) == 0) {
  PTAprob_cutoff_linked <- "NA"
  prec_rec <- data.frame( "precision" = 0 )
} else {
  maxf1 <- myresult[which(myresult$p == min(myresult[which(myresult$F1 == max(na.omit(myresult$F1))),]$p)),]
  if (nrow(maxf1) == 0) {
    PTAprob_cutoff_linked <- "NA"
    prec_rec <- data.frame( "precision" = 0 )
  } else {
    myresult2 <- myresult[which( abs(myresult$recall-myresult$precision) > 0 ),]
    prec_rec <- myresult2[which(abs(myresult2$recall-myresult2$precision) == min(na.omit(abs(myresult2$recall-myresult2$precision)))),]
    # the prec-recall can be the same at multiple cutoffs, therefore take the mean of these cutoffs
    PTAprob_cutoff_linked <- mean(prec_rec$PTAprob_cutoff)
  }
}
if ( length(grep("indels.ptato",ptato_vcf_fname)) > 0 ) {
  PTAprob_cutoff <- c(as.numeric(PTAprob_cutoff_linked),'NA')
  cat( PTAprob_cutoff_linked, PTAprob_cutoff )
} else {
  chroms <- seqlevels(SeqinfoForBSGenome(genome = ref_genome))
  if ( grepl('chr', chroms[1], ignore.case = T) & !grepl('chr', as.character(seqnames(ptato_vcf)[1]), ignore.case = T) ) {
    seqlevels(ptato_vcf) <- paste0("chr", seqlevels(ptato_vcf))
  }
  if ( !grepl('chr', chroms[1], ignore.case = T) & grepl('chr', as.character(seqnames(ptato_vcf)[1]), ignore.case = T) ) {
    seqlevels(ptato_vcf) <- gsub("chr", "", seqlevels(ptato_vcf))
  }

  # the chroms in the ptato_gr should be the same as the chroms in the ref_genome
  ptato_vcf <- ptato_vcf[which(seqnames(ptato_vcf) %in% chroms),]
  ptato_gr <- rowRanges(ptato_vcf)
  seqlevels(ptato_gr) <- seqlevels(ptato_gr)[seqlevels(ptato_gr) %in% chroms]
  PTAprob1 <- as.numeric(geno(ptato_vcf)$PTAprob[,,1])
  PTAprob2 <- as.numeric(geno(ptato_vcf)$PTAprob[,,2])
  PTAprob3 <- as.numeric(geno(ptato_vcf)$PTAprob[,,3])
  PTAprob <- PTAprob1
  PTAprob[which(is.na(PTAprob))] <- PTAprob2[which(is.na(PTAprob))]
  PTAprob[which(is.na(PTAprob))] <- PTAprob3[which(is.na(PTAprob))]
  ptato_gr$PTAprob <- PTAprob

  # Makes a list with two mutation matrices. Each matrix contains the mutation profiles at different PTAprobsCutoffs. One matrix contains the mutations passing the filter (eg PTAprob of variant <= Cutoff), the other contains the mutations failing the filter (eg PTAprob of variant > Cutoff)
  # Additionally, the original PTAprobCutoff as determined by PTATO is also included in the list
  # Makes a list with two mutation matrices. Each matrix contains the mutation profiles at different PTAprobsCutoffs. One matrix contains the mutations passing the filter (eg PTAprob of variant <= Cutoff), the other contains the mutations failing the filter (eg PTAprob of variant > Cutoff)
  # Additionally, the original PTAprobCutoff as determined by PTATO is also included in the list
  # (v1 route; used only when the fast route below fails its self-check)
  calc_cosim_mutmat <- function(gr, cutoffs =  seq(0.1, 0.8, 0.025)){
    grl_cosim <- list()
    grl_removed <- list()
    for(cutoff in cutoffs){
      grl_cosim[[as.character(cutoff)]] <- gr[which(gr$PTAprob <= cutoff)]
      grl_removed[[as.character(cutoff)]] <- gr[which(gr$PTAprob > cutoff)]
    }
    mut_mat <- mut_matrix(vcf_list = grl_cosim, ref_genome = ref_genome)
    mut_mat_removed <- mut_matrix(vcf_list = grl_removed, ref_genome = ref_genome)
    mut_mat_sample <- list(PASS = mut_mat, FAIL = mut_mat_removed, PTAprobsCutoff = unique(gr$PTAprobCutoff))
    return(mut_mat_sample)
  }

  # The cosine-similarity cutoff from the PASS profiles at each cutoff of the grid (the v1 method, unchanged)
  cluster_cutoff <- function(mut_mat) {
    # Calculate the cosine similarities between all the mutation profiles (of the mutations < than that specific cutoff) at each different cutoff
    cos_sim_matrix <- cos_sim_matrix(mut_mat, mut_mat)
    # The first profiles are excluded, because they contain too few variants
    cos_sim_matrix_sub <- cos_sim_matrix[8:nrow(cos_sim_matrix),8:ncol(cos_sim_matrix)]
    na_rows <- which(rowSums(cos_sim_matrix_sub,na.rm = T) == 0)
    if ( length(na_rows) > 0) {
     cos_sim_matrix_sub <- cos_sim_matrix_sub[-na_rows,-na_rows]
    }
    # Cluster the mutation profiles of each different cutoff (code from MutationalPatterns)
    hc.sample <- hclust(dist(cos_sim_matrix_sub), method = "complete")
    # Divide the cosine similarity matrix in four clusters (1 = true pos (low number, low PTAprobs), 2 = mostly true pos, 3 = mix of true+false pos, 4 = false pos, high PTAprobs)
    sub_grp <- cutree(hc.sample, k = 4)
    # The mean value of the third cluster (containing a mix of true and false positives) is taken as the Cosine Similarity cutoff
    mean(as.numeric(names(sub_grp[sub_grp == 3])))
  }

  # Phase B4: fast PASS profiles. Each variant's 96-type (context + substitution) is determined once; a profile at a
  # cutoff is then a count of the types of the variants with PTAprob <= cutoff - the same as mut_matrix() on those
  # variants (checked below on all variants; if not equal, the v1 route is used).
  grid <- seq(0.1, 0.8, 0.025)
  fast_types <- tryCatch({
    tc <- type_context(ptato_gr, ref_genome)
    types96 <- paste0(substr(tc$context, 1, 1), "[", tc$types, "]", substr(tc$context, 3, 3))
    full <- mut_matrix(vcf_list = GRangesList(all = ptato_gr), ref_genome = ref_genome)
    # variants without a valid 96-type (e.g. an N in the reference context) get NA and are not counted, as mut_matrix()
    # leaves them out too (tabulate() ignores NA)
    counts <- tabulate(match(types96, rownames(full)), nbins = nrow(full))
    if (!identical(as.numeric(counts), as.numeric(full[, 1]))) {
      stop("fast 96-type counts differ from mut_matrix()")
    }
    list(index = match(types96, rownames(full)), names = rownames(full))
  }, error = function(e) {
    message("ptatoCutoff.R: fast profiles not used (", conditionMessage(e), "); v1 route")
    NULL
  })
  profiles_at <- function(prob) {
    if (is.null(fast_types)) {
      gr <- ptato_gr
      gr$PTAprob <- prob
      return(calc_cosim_mutmat(gr = gr, cutoffs = grid)[["PASS"]])
    }
    m <- vapply(grid, function(cut) tabulate(fast_types$index[which(prob <= cut)], nbins = length(fast_types$names)),
                numeric(length(fast_types$names)))
    dimnames(m) <- list(fast_types$names, as.character(grid))
    m
  }

  # Cosine-similarity cutoff. Phase B1: in tryCatch - with few variants the clustering can fail (too few profiles
  # for cutree(k = 4), or an empty cluster 3); then this half is NA instead of stopping the task.
  # Phase B4: the median over n_replicates computations on PTAprob + noise (seed fixed): a single computation could
  # land anywhere in a range (e.g. 0.3625 - 0.3875 for one cell under noise of sd 0.005), moving hundreds of calls.
  set.seed(20261102)
  base_prob <- ptato_gr$PTAprob
  replicate_cutoffs <- vapply(seq_len(max(1L, n_replicates)), function(r) {
    prob <- base_prob
    if (noise_sd > 0) {
      ok <- !is.na(prob)
      prob[ok] <- pmin(1, pmax(0, prob[ok] + rnorm(sum(ok), 0, noise_sd)))
    }
    tryCatch(cluster_cutoff(profiles_at(prob)), error = function(e) NA_real_)
  }, numeric(1))
  replicate_cutoffs[is.nan(replicate_cutoffs)] <- NA
  PTAprob_cutoff_cluster <- if (all(is.na(replicate_cutoffs))) NA else median(replicate_cutoffs, na.rm = TRUE)
  message(sprintf("ptatoCutoff.R: cosine cutoff = median of %d computations (noise sd %g): %s; range %s - %s",
                  length(replicate_cutoffs), noise_sd, format(PTAprob_cutoff_cluster),
                  format(suppressWarnings(min(replicate_cutoffs, na.rm = TRUE))),
                  format(suppressWarnings(max(replicate_cutoffs, na.rm = TRUE)))))
  if (all(is.na(replicate_cutoffs))) {
    message("ptatoCutoff.R: no cosine-similarity cutoff for this cell")
  }
  if (is.nan(PTAprob_cutoff_cluster)) PTAprob_cutoff_cluster <- NA

  # For the PostQC report: the cosine similarities between the PASS profiles of all cutoffs (without the added noise)
  # and the four clusters the cutoff rule makes of them. Written next to the ptatotable; changes no result.
  tryCatch({
    profiles <- profiles_at(base_prob)
    sim <- cos_sim_matrix(profiles, profiles)
    sub <- sim[8:nrow(sim), 8:ncol(sim)]
    empty <- which(rowSums(sub, na.rm = TRUE) == 0)
    if (length(empty) > 0) sub <- sub[-empty, -empty]
    clusters <- cutree(hclust(dist(sub), method = "complete"), k = 4)
    cl <- clusters[rownames(sim)]
    out <- data.frame(cutoff = grid, n_pass = colSums(profiles), cluster = unname(cl), round(sim, 5), check.names = FALSE)
    cosine_fname <- sub("ptatotable\\.txt$", "ptatocosine.tsv", out_table_fname)
    if (cosine_fname == out_table_fname) cosine_fname <- paste0(out_table_fname, ".cosine.tsv")
    writeLines(c(paste0("# cosine_cutoff\t", PTAprob_cutoff_cluster),
                 paste0("# replicate_cutoffs\t", paste(replicate_cutoffs, collapse = ","))), cosine_fname)
    suppressWarnings(write.table(out, cosine_fname, append = TRUE, quote = FALSE, sep = "\t", row.names = FALSE))
  }, error = function(e) message("ptatoCutoff.R: clustering table not written (", conditionMessage(e), ")"))

  # Calculate the final PTAprob cutoff.
  # If the precision-recall of the linked-read (Dioscuri) cutoff is too low (< prec_cutoff, thresholds.ini [PTATO] dioscuri_min_precision, normally 0.7), only the Cosine Similarity cutoff is taken as the final cutoff. Else the mean of the linked-read and cosine similarity cutoff is taken as the final PTAprob cutoff
  # Phase B1: prec_cutoff compared as a number (v1 compared with the string); if the cosine cutoff is NA and the
  # linked-read cutoff is usable, it is used alone; if neither, NA (ptatoFilter.R then uses 0.5).
  precision <- mean(prec_rec$precision)
  linked_usable <- !is.na(precision) && precision >= as.numeric(prec_cutoff) &&
                   !is.na(suppressWarnings(as.numeric(PTAprob_cutoff_linked)))
  if ( !linked_usable ) {
    PTAprob_cutoff_conf <- c(PTAprob_cutoff_linked,PTAprob_cutoff_cluster)
    PTAprob_cutoff <- PTAprob_cutoff_cluster
  } else if ( is.na(PTAprob_cutoff_cluster) ) {
    PTAprob_cutoff_conf <- c(as.numeric(PTAprob_cutoff_linked), NA)
    PTAprob_cutoff <- as.numeric(PTAprob_cutoff_linked)
  } else {
    PTAprob_cutoff_conf <- as.numeric(c(PTAprob_cutoff_linked,PTAprob_cutoff_cluster))
    PTAprob_cutoff <- mean(PTAprob_cutoff_conf)
  }

  cat( PTAprob_cutoff, PTAprob_cutoff_conf )
}
