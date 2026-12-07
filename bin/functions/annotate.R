# The complete annotated VCF of one cell (ptatoFilter.R, ptatoIndelFilter.R): every candidate with PTAprob, the cell's
# cutoff, the Dioscuri values and the PASS decision, so that other filtering strategies can be applied downstream.
# The filtered VCF is the PTATO_STATUS == "PASS" subset of it. Needs VariantAnnotation and dioscuri.R.
ptato_info_fields <- rbind(
  c("PTATO_STATUS", "1", "String", "PASS, or the first reason not to: No_PTAprob, PTAprob_above_cutoff, Dioscuri_contradicted, Known_variant (would otherwise PASS), Fail_flag (would otherwise PASS)"),
  c("PTATO_PTAPROB", "1", "Float", "PTAprob used (model 1, else 2, else 3 of FORMAT/PTAprob); higher = more likely an artefact"),
  c("PTATO_PTAPROB_MODEL", "1", "Integer", "Random forest model the used PTAprob comes from (1, 2 or 3)"),
  c("PTATO_CUTOFF", "1", "Float", "PTAprob cutoff of this cell"),
  c("PTATO_PASS_PTAPROB", "1", "Integer", "1 = PTAprob at or below the cutoff (before Dioscuri, known variants and fail flags), else 0"),
  c("PTATO_CONTEXT", "1", "String", "SNVs: trinucleotide context and substitution, pyrimidine strand (e.g. A[C>T]G)"),
  c("PASS_BASIS", "1", "String", "What decided pass / not pass before known variants and fail flags: Dioscuri or PTAprob"),
  c("DIOSCURI_CLASS", "1", "String", "Dioscuri class in this cell (supported / intermediate / contradicted; missing = no linked-read evidence)"),
  c("DIOSCURI_CNV", "1", "String", "Copy-number / LOH region of the cell (Dioscuri --cnv-table), for scored calls: PTAprob decides here"),
  c("DIOSCURI_DS", "1", "Float", "Dioscuri score: evidence from linked reads that the call is a true mutation"),
  c("DIOSCURI_DSP", "1", "Float", "Dioscuri: probability that the call is an artefact (from the prior set by [Dioscuri] artefact_prior)"),
  c("DIOSCURI_DSP_SINGLE", "1", "Float", "Dioscuri: artefact probability with one prior per cell"),
  c("DIOSCURI_CLASS_SINGLE", "1", "String", "Dioscuri class with one prior per cell"),
  c("DIOSCURI_DSP_CONTEXT", "1", "Float", "Dioscuri: artefact probability with context priors (C>T at CpG, other C>T, other)"),
  c("DIOSCURI_CLASS_CONTEXT", "1", "String", "Dioscuri class with context priors"),
  c("DIOSCURI_DSN", "1", "Integer", "Dioscuri: informative germline hets"),
  c("DIOSCURI_DSB", "1", "Integer", "Dioscuri: informative haplotype blocks"),
  c("DIOSCURI_DSF", "1", "Integer", "Dioscuri: informative fragments"),
  c("DIOSCURI_DSD", "1", "Float", "Dioscuri: discordant fraction"))

# trinucleotide context of SNVs from a BSgenome package name; NA for indels or where it cannot be read
snv_context <- function(vcf, genome) {
  out <- rep(NA_character_, nrow(vcf))
  if (nrow(vcf) == 0 || is.null(genome) || !nzchar(genome) || genome == "-") return(out)
  suppressMessages(library(genome, character.only = TRUE))
  bs <- get(genome)
  ref <- as.character(rowRanges(vcf)$REF)
  alt <- vapply(rowRanges(vcf)$ALT, function(x) as.character(x)[1], "")
  chrom <- as.character(seqnames(vcf))
  names_bs <- GenomeInfoDb::seqnames(bs)
  if (!any(chrom %in% names_bs)) chrom <- paste0("chr", sub("^chr", "", chrom))
  ok <- which(nchar(ref) == 1 & nchar(alt) == 1 & alt %in% c("A", "C", "G", "T") & chrom %in% names_bs)
  if (!length(ok)) return(out)
  tri <- as.character(BSgenome::getSeq(bs, chrom[ok], start(vcf)[ok] - 1, start(vcf)[ok] + 1))
  flip <- substr(tri, 2, 2) %in% c("A", "G")
  comp <- function(x) chartr("ACGT", "TGCA", x)
  rc <- function(x) vapply(strsplit(comp(x), ""), function(b) paste(rev(b), collapse = ""), "")
  if (any(flip)) tri[flip] <- rc(tri[flip])
  a <- alt[ok]
  a[flip] <- comp(a[flip])
  out[ok] <- paste0(substr(tri, 1, 1), "[", substr(tri, 2, 2), ">", a, "]", substr(tri, 3, 3))
  out
}

# dio: read_dioscuri() result; m: match of the VCF records in dio$df; decision: dioscuri_decide() result
annotate_ptato <- function(vcf, prob, model, cutoff, pass_ptaprob, decision, known, fail, dio_fname, dio, m, genome = "") {
  new <- ptato_info_fields[!(ptato_info_fields[, 1] %in% rownames(info(header(vcf)))), , drop = FALSE]
  info(header(vcf)) <- rbind(info(header(vcf)),
                             DataFrame(Number = new[, 2], Type = new[, 3], Description = new[, 4], row.names = new[, 1]))
  if (nrow(vcf) == 0) return(vcf)
  status <- rep("PASS", nrow(vcf))
  status[decision$pass & !known & fail] <- "Fail_flag"
  status[decision$pass & known] <- "Known_variant"
  not <- !decision$pass
  status[not] <- "PTAprob_above_cutoff"
  status[not & is.na(prob)] <- "No_PTAprob"
  status[not & decision$basis == "Dioscuri"] <- "Dioscuri_contradicted"
  info(vcf)$PTATO_STATUS <- status
  info(vcf)$PTATO_PTAPROB <- prob
  info(vcf)$PTATO_PTAPROB_MODEL <- as.integer(model)
  info(vcf)$PTATO_CUTOFF <- rep(cutoff, nrow(vcf))
  info(vcf)$PTATO_PASS_PTAPROB <- as.integer(pass_ptaprob)
  info(vcf)$PTATO_CONTEXT <- snv_context(vcf, genome)
  info(vcf)$PASS_BASIS <- decision$basis
  info(vcf)$DIOSCURI_CLASS <- dio$df$DSC[m]
  info(vcf)$DIOSCURI_CNV <- dio$df$DSR[m]
  info(vcf)$DIOSCURI_DS <- dio$df$DS[m]
  info(vcf)$DIOSCURI_DSP <- dio$df$DSP[m]
  info(vcf)$DIOSCURI_DSP_SINGLE <- dio$df$DSPS[m]
  info(vcf)$DIOSCURI_CLASS_SINGLE <- dio$df$DSCS[m]
  info(vcf)$DIOSCURI_DSP_CONTEXT <- dio$df$DSPX[m]
  info(vcf)$DIOSCURI_CLASS_CONTEXT <- dio$df$DSCX[m]
  extra <- readVcf(dio_fname)
  col <- if (ncol(extra) > 0) match(dio$sample, colnames(extra)) else NA
  for (f in c("DSN", "DSB", "DSF", "DSD")) {
    x <- rep(NA_real_, nrow(vcf))
    if (!is.na(col) && f %in% names(geno(extra))) x <- suppressWarnings(as.numeric(unlist(geno(extra)[[f]][, col])))[m]
    info(vcf)[[paste0("DIOSCURI_", f)]] <- if (f == "DSD") x else as.integer(x)
  }
  vcf
}
