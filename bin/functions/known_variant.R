# Known population variants (e.g. INFO/GNOMAD_COMMON from the gnomAD annotation step, Number=A, 1 = common allele):
# TRUE for records whose first ALT allele has INFO/<key> >= min. Such candidates are no longer removed by SMuRF
# (decided 2026-11-20): PTATO leaves them out of the cutoff calibration and the PASS output, and counts them (germline
# leakage). key empty / absent from the header: no record is known.
known_variant <- function(vcf, key, min = 1) {
  if (is.null(key) || is.na(key) || !nzchar(key) || nrow(vcf) == 0 || !(key %in% rownames(info(header(vcf))))) {
    return(rep(FALSE, nrow(vcf)))
  }
  v <- info(vcf)[[key]]
  first <- if (is(v, "List")) vapply(as.list(v), function(x) if (length(x)) as.numeric(x[1]) else NA_real_, 0)
           else as.numeric(v)
  !is.na(first) & first >= min
}
