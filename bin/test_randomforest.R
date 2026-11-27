#!/usr/bin/env Rscript
library(randomForest)
library(VariantAnnotation)
.getSourceDir <- function() {
  cmdArgs <- commandArgs(trailingOnly=FALSE)
  dirname(gsub("--file=", "", cmdArgs[grep("--file=", cmdArgs)]))
}
source(file.path(.getSourceDir(), "functions", "homopolymer.R"))

#   test_randomforest.R <rf.rds> <rf_table.rds> <somatic.vcf> <out.vcf> [<BSgenome> <sbs57_min_homopolymer>]
# with the BSgenome (params.ref_genome): INFO/HOMOPOLYMER_LEN and INFO/SBS57_CANDIDATE on every SNV (functions/homopolymer.R)
args <- commandArgs(trailingOnly = TRUE)
ref_genome <- if (length(args) >= 5 && nzchar(args[5]) && args[5] != "-") args[5] else ""
sbs57_min <- if (length(args) >= 6) as.integer(args[6]) else 10L
add_hp <- function(v) {
    if (!nzchar(ref_genome)) return(v)
    suppressMessages(library(ref_genome, character.only = TRUE))
    add_homopolymer_info(v, BSgenome::getBSgenome(ref_genome), sbs57_min)
}

rf <- readRDS( args[1] )
test.data <- readRDS( args[2] )
# colnames(test.data)[colnames(test.data) == "TSB"] <- "TSB2"
# colnames(test.data)[colnames(test.data) == "p_binom"] <- "rand_p_binom"
myvcf <- readVcf( args[3] )
out_file <- args[4]

if (!nrow(test.data) & !length(myvcf)){

    meta(header(myvcf))$PTArandomforest <- DataFrame("Value" = paste0('"', args[1], ' ', '"'), row.names = "PTArandomforest")

    infoheader <- rbind(info(header(myvcf)), "PTAprob" = DataFrame("Number" = "1", "Type" = "Float", "Description" = "PTA probability value"))
    rownames(infoheader) <- c(rownames(info(header(myvcf))),"PTAprob")
    info(header(myvcf)) <- infoheader
    info(myvcf)$PTAprob <- numeric()
    myvcf <- add_hp(myvcf)

    outvcf <- file(out_file, open="a")
    writeVcf(myvcf, outvcf)
} else{

    test.data[which(is.infinite(test.data$p_binom)),"p_binom"] <- NA

    ptable <- predict(rf$all, test.data, type='prob')
    test.data$PTAprob <- ptable[,"PTA"]
    test.data$PTAprob2 <- predict(rf$ab, test.data, type="prob")[,"PTA"]
    test.data$PTAprob3 <- predict(rf$repliseq, test.data, type="prob")[,"PTA"]

    # test.data[is.na(test.data$PTAprob),"PTAprob"] <- predict(rf$ab, test.data[is.na(test.data$PTAprob),], type="prob")[,"PTA"]
    # test.data[is.na(test.data$PTAprob),"PTAprob"] <- predict(rf$repliseq, test.data[is.na(test.data$PTAprob),], type="prob")[,"PTA"]

    gr <- granges(myvcf)
    gr.df <- as.data.frame(gr)
    colnames(gr.df)[c(1,3)] <- c("CHROM","END")
    # Back in VCF order after the merge (phase C): merge() moves VCF variants without a feature row (e.g. multi-
    # allelic ones, dropped by get_context.R) to the end, and v1 then gave every later variant its neighbour's
    # PTAprob. Unchanged when every variant has a feature row.
    gr.df$vcf_row <- seq_len(nrow(gr.df))
    gr.df.merged <- merge(gr.df, test.data, by = c("CHROM", "END"), all.x = TRUE, sort = FALSE)
    if (nrow(gr.df.merged) != nrow(gr.df)) {
        stop("test_randomforest.R: ", nrow(gr.df.merged) - nrow(gr.df), " extra rows after matching the feature table")
    }
    gr.df.merged <- gr.df.merged[order(gr.df.merged$vcf_row), ]
    n_unscored <- sum(is.na(gr.df.merged$PTAprob) & is.na(gr.df.merged$PTAprob2) & is.na(gr.df.merged$PTAprob3))
    if (n_unscored > 0) message("test_randomforest.R: ", n_unscored, " variant(s) without a feature row (no PTAprob)")

    # gr$PTAprob <- gr.df.merged$PTAprob
    # gr$PTAprob <- paste(gr.df.merged$PTAprob,gr.df.merged$PTAprob2,gr.df.merged$PTAprob3,sep=",")
    # gr$PTAprob <- gsub("NA",".",gr$PTA)
    PTAprob <- as.list(as.data.frame(mapply(c,gr.df.merged$PTAprob,gr.df.merged$PTAprob2,gr.df.merged$PTAprob3)))

    meta(header(myvcf))$PTArandomforest <- DataFrame("Value" = paste0('"', args[1], ' ', '"'), row.names = "PTArandomforest")
    #
    # infoheader <- rbind(info(header(myvcf)), "PTAprob" = DataFrame("Number" = "3", "Type" = "Float", "Description" = "PTA probability value"))
    # rownames(infoheader) <- c(rownames(info(header(myvcf))),"PTAprob")
    # info(header(myvcf)) <- infoheader
    # info(myvcf)$PTAprob <- gr$PTAprob
    geno(header(myvcf))["PTAprob",] = list("3","Float","PTA probability values")
    geno(myvcf)$PTAprob <- matrix(PTAprob,ncol=1)
    myvcf <- add_hp(myvcf)

    outvcf <- file(out_file, open="a")
    writeVcf(myvcf, outvcf)
}
