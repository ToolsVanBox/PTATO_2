# Indel type (e.g. "C_insertion-5+") of each indel, looked up in the sorted context bed by chrom:start0:end.
# Replaces excludeIndels.R's merge(..., sort = FALSE), whose row order is not the VCF order, so PTAprob = 1 for
# C/T insertions of 5+ bases could land on another indel (and duplicate keys added rows). Chromosome names are
# compared without a 'chr' prefix (get_context.R writes the bed without it). Base R only.
indel_muttype <- function(chrom, start0, end, ctx_chrom, ctx_start0, ctx_end, ctx_name) {
  norm <- function(x) sub("^chr", "", as.character(x), ignore.case = TRUE)
  key_vcf <- paste(norm(chrom), start0, end, sep = ":")
  key_ctx <- paste(norm(ctx_chrom), ctx_start0, ctx_end, sep = ":")
  muttype <- gsub(".+\\((.+)\\).+", "\\1", as.character(ctx_name))
  muttype[match(key_vcf, key_ctx)]
}
