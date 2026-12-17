# Homopolymer length at SNVs (decided 2026-11-27, criticalMass colleague's suggestion): SBS57 (COSMIC "possible
# sequencing artefact") is mostly T>C / T>G / T>A at T[T]T (34% of the signature in COSMIC v3.2), i.e. in poly-T
# (poly-A on the other strand).
# homopolymer_length(): per SNV, the length of the reference run of the REF base that contains the SNV (1 = no
# neighbour has the same base), read from a BSgenome; runs longer than 2 * flank + 1 are reported as that maximum.
# Contig names "1" / "MT" are translated to the genome's ("chr1" / "chrM") when needed; unknown contigs give NA.
homopolymer_length <- function(chrom, pos, ref, genome, flank = 50L) {
  n <- length(pos)
  out <- rep(NA_integer_, n)
  if (n == 0) return(out)
  gl <- GenomeInfoDb::seqlengths(genome)
  chr <- as.character(chrom)
  if (any(grepl("^chr", names(gl))) ) {
    chr <- ifelse(grepl("^chr", chr), chr, paste0("chr", chr))
    chr[chr == "chrMT"] <- "chrM"
  }
  ok <- chr %in% names(gl) & nchar(ref) == 1 & !is.na(pos)
  if (!any(ok)) return(out)
  s <- pmax(1L, as.integer(pos[ok]) - flank)
  e <- pmin(as.integer(gl[chr[ok]]), as.integer(pos[ok]) + flank)
  seqs <- toupper(as.character(Biostrings::getSeq(genome, names = chr[ok], start = s, end = e)))
  b <- toupper(ref[ok])
  centre <- as.integer(pos[ok]) - s + 1L
  out[ok] <- vapply(seq_along(seqs), function(i) {
    x <- strsplit(seqs[i], "")[[1]]
    c0 <- centre[i]
    if (x[c0] != b[i]) return(NA_integer_)        # REF does not match the genome
    l <- c0; while (l > 1 && x[l - 1] == b[i]) l <- l - 1
    r <- c0; while (r < length(x) && x[r + 1] == b[i]) r <- r + 1
    as.integer(r - l + 1)
  }, 0L)
  out
}

# INFO/HOMOPOLYMER_LEN (every SNV) and INFO/SBS57_CANDIDATE (REF T or A in a run of >= min_len) on a VCF
add_homopolymer_info <- function(vcf, genome, min_len) {
  hdr <- info(header(vcf))
  new <- DataFrame(Number = c("1", "0"), Type = c("Integer", "Flag"),
                   Description = c("Length of the reference homopolymer of the REF base that contains this SNV (1 = none; at most 101)",
                                   paste0("SBS57 candidate: a T (or A) substitution inside a reference poly-T (poly-A) of >= ",
                                          min_len, " bases (SBS57: possible sequencing artefact, mostly T>C / T>G at TTT); flag only")),
                   row.names = c("HOMOPOLYMER_LEN", "SBS57_CANDIDATE"))
  info(header(vcf)) <- rbind(hdr[setdiff(rownames(hdr), rownames(new)), , drop = FALSE], new)
  if (nrow(vcf) == 0) {
    info(vcf)$HOMOPOLYMER_LEN <- integer()
    info(vcf)$SBS57_CANDIDATE <- logical()
    return(vcf)
  }
  rr <- rowRanges(vcf)
  ref <- as.character(rr$REF)
  len <- homopolymer_length(seqnames(rr), start(rr), ref, genome)
  info(vcf)$HOMOPOLYMER_LEN <- len
  info(vcf)$SBS57_CANDIDATE <- !is.na(len) & len >= min_len & toupper(ref) %in% c("T", "A")
  vcf
}
