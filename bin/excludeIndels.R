#!/usr/bin/env Rscript
.getSourceDir <- function() {
  cmdArgs <- commandArgs(trailingOnly=FALSE)
  match <- grep("--file=", cmdArgs)
  dirname(gsub("--file=", "", cmdArgs[match]))
}
source(file.path(.getSourceDir(), "functions", "indel_muttype.R"))
library(VariantAnnotation)

# Get arguments
#   excludeIndels.R <indels.vcf> <context.bed> <flags> <out.vcf>
# <flags>: comma-separated INFO flags that set PTAprob 1 (indel exclude lists, set on the batch VCF by
# annotate_exclude_lists.sh: MIDDELKAMP_RECURRENT_INDEL, CRITICAL_MASS_RECURRENT_INDEL; "-" = none). Every named flag
# must be declared in the VCF header: a list that was not annotated must not exclude nothing silently.
args = commandArgs(trailingOnly=TRUE)
indels_vcf_fname <- args[1]
context_fname <- args[2]
list_flags <- if (length(args) >= 3 && nzchar(args[3]) && args[3] != "-") strsplit(args[3], ",")[[1]] else character()
out_vcf_fname <- args[4]
HOMOPOLYMER_FLAG <- "PTA_HOMOPOLYMER_INSERTION"

indels_vcf <- readVcf(indels_vcf_fname)
rownames(indels_vcf) <- paste(as.character(seqnames(indels_vcf)),start(indels_vcf),sep=":")

meta(header(indels_vcf))$PTArandomforest <- DataFrame("Value" = paste0('"', args[1], ' ', '"'), row.names = "PTArandomforest")
geno(header(indels_vcf))["PTAprob",] = list("3","Float","PTA probability values")
if (!(HOMOPOLYMER_FLAG %in% rownames(info(header(indels_vcf))))) {
  info(header(indels_vcf)) <- rbind(info(header(indels_vcf)), DataFrame(Number = "0", Type = "Flag",
    Description = "C or T insertion in a homopolymer of 5+ bases (PTA artefact rule of PTATO v1): PTAprob 1, not PASS",
    row.names = HOMOPOLYMER_FLAG))
}
missing <- setdiff(list_flags, rownames(info(header(indels_vcf))))
if (length(missing) > 0) {
  stop("INFO flag(s) ", paste(missing, collapse = ", "), " not declared in ", indels_vcf_fname,
       ": the exclude-list annotation (annotate_exclude_lists.sh) did not run on this VCF")
}

# A cell without indels (e.g. no somatic calls at all, then the context bed is empty too): write the header only
if (nrow(indels_vcf) == 0) {
  writeVcf(indels_vcf, out_vcf_fname)
  quit(save = "no")
}

if (file.size(context_fname) > 0) {
  context_df <- read.table(context_fname)
} else {
  context_df <- data.frame(V1 = character(), V2 = integer(), V3 = integer(), V4 = character())
}
PTAprob <- rep(0,nrow(indels_vcf))
# on an indel exclude list (matched on the batch VCF, left-aligned; see annotate_exclude_lists.sh)
for (f in list_flags) {
  PTAprob[which(as.logical(info(indels_vcf)[[f]]))] <- 1
}

# indel type per VCF record, in VCF order (phase B1: was merge(sort = FALSE), not in VCF order)
gr <- granges(indels_vcf)
muttype <- indel_muttype(seqnames(gr), start(gr) - 1, end(gr), context_df[, 1], context_df[, 2], context_df[, 3],
                         context_df[, 4])
homopolymer <- muttype == "C_insertion-5+" | muttype == "T_insertion-5+"
homopolymer[is.na(homopolymer)] <- FALSE
info(indels_vcf)[[HOMOPOLYMER_FLAG]] <- homopolymer
PTAprob[which(homopolymer)] <- 1

PTAprob <- as.list(as.data.frame(mapply(c,PTAprob,PTAprob,PTAprob)))

geno(indels_vcf)$PTAprob <- matrix(PTAprob,ncol=1)

writeVcf(indels_vcf, out_vcf_fname)
