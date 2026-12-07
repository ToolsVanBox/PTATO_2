# The germline and phased VCFs are read once per block of the chromosome (the block plus `flank` on both sides) and
# kept as plain vectors and matrices; each somatic variant takes its own window from them. Reading both files once for
# every variant, and then subsetting VCF objects, was most of the run time. Only GT and AD are read (phased: GT).
ab_block_size <- 5e6
.ab_cache <- new.env()

.read_ab_block <- function( chrom, block ) {
  key <- paste(chrom, block)
  if (!identical(.ab_cache$key, key)) {
    rng <- GRanges(chrom, IRanges(max(1, block * ab_block_size + 1 - flank), (block + 1) * ab_block_size + flank))
    germline <- readVcf(germline_vcf_fname, ref_genome,
                        ScanVcfParam(fixed = "ALT", info = NA, geno = c("GT", "AD"), which = rng))
    phased <- readVcf(phased_germline_vcf_fname, ref_genome,
                      ScanVcfParam(fixed = "ALT", info = NA, geno = "GT", which = rng))
    if (!identical(colnames(germline), colnames(phased))) {
      stop("the germline and phased VCFs do not list the same samples in the same order")
    }
    .ab_cache$germline <- list(start = start(germline), end = end(germline), ad = geno(germline)$AD)
    .ab_cache$phased <- list(start = start(phased), end = end(phased), gt = geno(phased)$GT)
    .ab_cache$key <- key
  }
}

AB_somatic <- function( somatic_mut ) {
  window_start <- start(somatic_mut) - flank
  window_end <- start(somatic_mut) + flank
  .read_ab_block(as.character(seqnames(somatic_mut)), (start(somatic_mut) - 1) %/% ab_block_size)
  germline <- .ab_cache$germline
  phased <- .ab_cache$phased

  # the records overlapping this variant's window (as a tabix query of the window returns them), then those whose
  # position is in both files
  in_germline <- which(germline$start <= window_end & germline$end >= window_start)
  in_phased <- which(phased$start <= window_end & phased$end >= window_start)
  keep_germline <- in_germline[germline$start[in_germline] %in% phased$start[in_phased]]
  keep_phased <- in_phased[phased$start[in_phased] %in% germline$start[keep_germline]]
  if (length(keep_germline) != length(keep_phased)) {
    stop("germline and phased records do not pair up near position ", start(somatic_mut))
  }

  # germline allele depths with the phased genotypes (PGT)
  sites <- list(start = germline$start[keep_germline], end = germline$end[keep_germline],
                ad = germline$ad[keep_germline, , drop = FALSE], pgt = phased$gt[keep_phased, , drop = FALSE])

  if (length(keep_germline) == 0 | length(somatic_vcf_chr) == 0) {
    message("Not enough mutations")
    return(0)
  }

  # Determine samples where variant is called
  gt <- geno(somatic_mut)$GT
  samples_present <- colnames(gt)[gt == "0|1" | gt == "0/1" | gt == "1|1" | gt == "1/1"]
  if (!is.na(phase_sample) && !(phase_sample %in% colnames(sites$pgt))) {
    stop("phase sample ", phase_sample, " is not in the phased VCF")
  }
  ab_tables_l <- lapply(samples_present, function(samplename) {
    .plot_AB_sample(sites, somatic_mut, samplename,
                    if (is.na(phase_sample)) samplename else phase_sample)
  })
  ab_table <- do.call(rbind, ab_tables_l)

  message("Create out table")
  return( na.omit( ab_table ) )
}


# phasename: the sample whose phased genotype defines the heterozygous sites and the haplotype of each allele (the
# cell itself by default; e.g. the normal with params.ab_phase_source = 'normal'); the allele depths are the cell's.
.plot_AB_sample <- function(sites, vcf_somatic, samplename, phasename = samplename) {
  var_start = start(vcf_somatic)
  var_end = end(vcf_somatic)
  varchr = as.character(seqnames(vcf_somatic))
  # filter out empty and non heterozygous variants
  pgt <- sites$pgt[,phasename]
  use <- which(sites$start == var_start | (pgt != ".|." & pgt != "1|1" & pgt != "0|0" & pgt != "."))

  if (length(use) == 0) {
    message("Not enough mutations after filtering out empty and non heterozygous variants")
    return(0)
  }
  # Determine allele of variants
  allele <- do.call(rbind, strsplit(unname(pgt[use]),"|"))[,1]

  # Switch ad for variants phased to allele 1.
  ad <- do.call(rbind, sites$ad[use,samplename])
  tmp_ad <- ad[allele == "1",2]
  ad[allele == "1",2] = ad[allele == "1",1]
  ad[allele == "1",1] = tmp_ad
  # tmp_ad <- ad[allele == "1",][,2]
  # ad[allele == "1",][,2] = ad[allele == "1",][,1]
  # ad[allele == "1",][,1] = tmp_ad

  # Calculate vaf
  vaf <- ad[,2]/rowSums(ad)

  # Create df for all variants
  mydf <- data.frame( "a0" = ad[,1], "a1" = ad[,2], "total_ad" = rowSums(ad), "allele" = allele, "vaf" = vaf, "start" = sites$start[use], "end" = sites$end[use])
  mydf <- mydf[which(mydf$vaf < 1 & mydf$vaf > 0),]

  ad_somatic = geno(vcf_somatic)$AD[,samplename][[1]]
  vardf <- data.frame("a0" = ad_somatic[1], "a1" = ad_somatic[2], "total_ad" = sum(ad_somatic), "allele" = NA, "vaf" = ad_somatic[2]/sum(ad_somatic), "start" = var_start, "end" = var_end)
  if (vardf$vaf == 0 | nrow(mydf) <= 10 | is.nan(vardf$vaf) ) {
    message("Mutation not in this sample, or not enough surrounding variants")
    return(0)
  }

  # Fit model
  mylo <- loess(vaf~start, weights = total_ad, data=mydf, degree = 2)

  # Add model predictions and 95%CI
  pred <- predict(mylo, mydf$start, se = TRUE)
  mydf$predicted_vaf <- pred$fit
  mydf$predicted_vaf_se <- pred$se.fit
  mydf$lower <- mydf$predicted_vaf - 1.96*mydf$predicted_vaf_se
  mydf$lower <- mydf$predicted_vaf + 1.96*mydf$predicted_vaf_se

  mydf$dist <- abs(mydf$vaf-mydf$predicted_vaf)

  # The allele of the somatic variant is unknown.
  # Switch vaf allele if that makes it closer to the predicted vaf.
  vardf$predicted_vaf <- predict(mylo, vardf$start)
  if ( is.na( vardf$predicted_vaf ) ) {
    message("Cannot predict vaf")
    return(0)
  }
  if ( vardf$predicted_vaf < 0 ) {
    vardf$predicted_vaf <- 0
  } else if ( vardf$predicted_vaf > 1 ) {
    vardf$predicted_vaf <- 1
  }
  if ((vardf$predicted_vaf > 0.5 & vardf$vaf < 0.5) | (vardf$predicted_vaf < 0.5 & vardf$vaf > 0.5)){
    vardf$vaf = 1-vardf$vaf
    a0 = vardf$a1
    vardf$a1 = vardf$a0
    vardf$a0 = a0
  }
  vardf$dist <- abs(vardf$vaf-vardf$predicted_vaf)

  message(paste0("Created model for sample: ", samplename))

  # Create figure of fit
  # vaf_fig <- ggplot(data = mydf, aes(y = vaf, x = pos)) +
  #   geom_point(data = vardf, aes(x = pos, y = vaf, size = total_ad), colour = "blue") +
  #   geom_point(aes(size = total_ad), colour = "darkgrey") +
  #   geom_line(aes(y = predicted_vaf)) +
  #   geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.5) +
  #   guides(colour = "none") +
  #   labs(size = "Allele depth") +
  #   theme_classic()

  # Determine if mutation is different based on predicted vaf
  pval_binom <- binom.test(vardf$a1, n = vardf$total_ad, p = vardf$predicted_vaf, alternative = "two.sided")$p.value

  # Create boxplot of vaf
  # box_fig <- ggplot(data=mydf,aes(y=dist)) +
  #   geom_boxplot() +
  #   geom_point(data=vardf,aes(y=dist),x=0,col="blue",size=3) +
  #   ylim(0,1) +
  #   theme_classic() +
  #   theme_bw()

  # message(paste0("Created figure for sample: ", samplename))

  # Save figure output
  #pdf(file.path(outdir, paste0(samplename, "_", varchr, "_", varpos, ".pdf")))
  #grid.arrange(vaf_fig, box_fig, ncol = 2, nrow = 1, widths = c(4, 1))
  #dev.off()

  # message(paste0("Wrote out figure for sample: ", samplename))

  # Create output table
  mytable <- data.frame("samplename" = samplename,
                        "chrom" = varchr,
                        "start" = var_start-1,
                        "end" = var_end,
                        "mean_dist" = mean(mydf$dist),
                        "median_dist" = median(mydf$dist),
                        "sd_dist" = sd(mydf$dist),
                        "vardist" = vardf$dist,
                        "n_farther" = length(which(mydf$dist > vardf$dist)),
                        "p_farther" = length(which(mydf$dist > vardf$dist))/nrow(mydf),
                        "p_binom" = pval_binom)
  return(mytable)
}
