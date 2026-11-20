#!/usr/bin/env Rscript
.getSourceDir <- function() {
  cmdArgs <- commandArgs(trailingOnly=FALSE)
  match <- grep("--file=", cmdArgs)
  dirname(gsub("--file=", "", cmdArgs[match]))
}
source(file.path(.getSourceDir(), "functions", "indel_muttype.R"))
library(VariantAnnotation)

# Get arguments
args = commandArgs(trailingOnly=TRUE)
indels_vcf_fname <- args[1]
context_fname <- args[2]
excludeindellist_fname <- args[3]
out_vcf_fname <- args[4]

indels_vcf <- readVcf(indels_vcf_fname)
rownames(indels_vcf) <- paste(as.character(seqnames(indels_vcf)),start(indels_vcf),sep=":")

meta(header(indels_vcf))$PTArandomforest <- DataFrame("Value" = paste0('"', args[1], ' ', '"'), row.names = "PTArandomforest")
geno(header(indels_vcf))["PTAprob",] = list("3","Float","PTA probability values")

# A cell without indels (e.g. no somatic calls at all, then the context bed is empty too): write the header only
if (nrow(indels_vcf) == 0) {
  writeVcf(indels_vcf, out_vcf_fname)
  quit(save = "no")
}

# Exclude list: matched on CHROM:POS only. A tabix-indexed BED (.bed.gz, e.g. PTA_Indel_ExcludeList_positions_
# Middelkamp.bed.gz, ~3M positions) is queried at the candidates' positions only; a VCF is read as a whole (as before).
exclude_keys <- function(fname, vcf) {
  if (grepl("\\.bed\\.gz$", fname)) {
    tf <- Rsamtools::TabixFile(fname)
    q <- GRanges(as.character(seqnames(vcf)), IRanges(start(vcf), start(vcf)))
    q <- q[as.character(seqnames(q)) %in% Rsamtools::seqnamesTabix(tf)]
    if (length(q) == 0) return(character())
    lines <- unlist(Rsamtools::scanTabix(tf, param = q), use.names = FALSE)
    if (length(lines) == 0) return(character())
    f <- do.call(rbind, strsplit(lines, "\t"))
    return(unique(paste(f[, 1], as.integer(f[, 3]), sep = ":")))   # BED end = 1-based POS
  }
  ex <- readVcf(fname)
  paste(as.character(seqnames(ex)), start(ex), sep = ":")
}
excluded_keys <- exclude_keys(excludeindellist_fname, indels_vcf)

if (file.size(context_fname) > 0) {
  context_df <- read.table(context_fname)
} else {
  context_df <- data.frame(V1 = character(), V2 = integer(), V3 = integer(), V4 = character())
}
PTAprob <- rep(0,nrow(indels_vcf))
PTAprob[which(rownames(indels_vcf) %in% excluded_keys)] <- 1

# indel type per VCF record, in VCF order (phase B1: was merge(sort = FALSE), not in VCF order)
gr <- granges(indels_vcf)
muttype <- indel_muttype(seqnames(gr), start(gr) - 1, end(gr), context_df[, 1], context_df[, 2], context_df[, 3],
                         context_df[, 4])
PTAprob[which(muttype == "C_insertion-5+" | muttype == "T_insertion-5+")] <- 1

PTAprob <- as.list(as.data.frame(mapply(c,PTAprob,PTAprob,PTAprob)))

geno(indels_vcf)$PTAprob <- matrix(PTAprob,ncol=1)

writeVcf(indels_vcf, out_vcf_fname)
