# Known population variants (e.g. INFO/GNOMAD_COMMON from the gnomAD annotation step, Number=A, 1 = common allele):
# TRUE for records whose first ALT allele has INFO/<key> >= min. Such candidates are no longer removed by SMuRF
# (decided 2026-11-20): PTATO leaves them out of the cutoff calibration and the PASS output, and counts them (germline
# leakage). key empty / "-" / absent from the header: no record is known.
# key may be a comma-separated list (any of them), and a key may be an INFO Flag (set = 1), e.g. GATK_1000G_PON.
known_variant <- function(vcf, key, min = 1) {
  keys <- if (is.null(key) || length(key) == 0 || is.na(key[1])) character() else strsplit(key[1], ",")[[1]]
  keys <- keys[nzchar(keys) & keys != "-"]
  hit <- rep(FALSE, nrow(vcf))
  for (k in keys) {
    if (nrow(vcf) == 0 || !(k %in% rownames(info(header(vcf))))) next
    v <- info(vcf)[[k]]
    first <- if (is(v, "List")) vapply(as.list(v), function(x) if (length(x)) as.numeric(x[1]) else NA_real_, 0)
             else as.numeric(v)
    hit <- hit | (!is.na(first) & first >= min)
  }
  hit
}

# Fail flags (thresholds.ini [PTATO] fail_info_flags, e.g. GATK_1000G_PON): INFO flags that keep a call out of PASS
# (the call stays in the scored VCF). Returns list(fail = logical per record, header = value for ##PTATO_FailFlagExcluded)
# from the records that would otherwise pass (would_pass). Flags not declared in the VCF are named in the header value.
fail_flags <- function(vcf, flags, would_pass) {
  keys <- if (is.null(flags) || length(flags) == 0 || is.na(flags[1])) character() else strsplit(flags[1], ",")[[1]]
  keys <- keys[nzchar(keys) & keys != "-"]
  fail <- rep(FALSE, nrow(vcf))
  parts <- character()
  for (k in keys) {
    if (!(k %in% rownames(info(header(vcf))))) {
      parts <- c(parts, paste0(k, " not in the VCF"))
      next
    }
    hit <- if (nrow(vcf) > 0) known_variant(vcf, k) else logical()
    parts <- c(parts, paste0(k, " ", sum(hit & would_pass)))
    fail <- fail | hit
  }
  list(fail = fail, n = sum(fail & would_pass),
       header = paste0('"', sum(fail & would_pass), ' (', if (length(parts)) paste(parts, collapse = ", ") else "none",
                       '; would otherwise PASS; not PASS)"'))
}
