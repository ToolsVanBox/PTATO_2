# Dioscuri (linked reads) in PTATO: reading a cell's Dioscuri VCF and the PASS decision (decided 2026-12-02).
#
# Decision rule ("option 3": Dioscuri overrides PTAprob for the variants it scores):
#   - DSC supported    -> PASS, whatever PTAprob says (in the cell's set at <= max_fdr expected FDR)
#   - DSC contradicted -> not PASS, whatever PTAprob says (DS < qc_ds_low: linked reads argue for an artefact)
#   - DSC intermediate, or no DS (no linked-read evidence) -> PTAprob <= the cell's cutoff decides
#   - inside a copy-number / LOH region of the cell (FORMAT/DSR, from --cnv-table) -> PTAprob decides: after a gain or
#     LOH a true mutation can sit on part of its haplotype's copies and look like an artefact
# Hard exclusions stay hard (applied by the caller after this decision): known population variants and fail flags
# (germline leakage and panel-of-normals sites look like true mutations to linked reads).
# Needs VariantAnnotation.

# CHROM:POS:REF:ALT of each record (first ALT)
vkey <- function(v) {
  if (nrow(v) == 0) return(character())
  rr <- rowRanges(v)
  paste(as.character(seqnames(rr)), start(rr), as.character(rr$REF),
        vapply(rr$ALT, function(x) as.character(x)[1], ""), sep = ":")
}

# The cell's Dioscuri values per record: data.frame(key, DS, DSP, DSC, DSR) plus the values of
# both priors (DSPS, DSCS single; DSPX, DSCX context; Dioscuri >= 1.1.0) (NA where missing) and the column used.
# The Dioscuri VCF keeps the samples of its input VCF; the cell is the column with the most DS values.
read_dioscuri <- function(fname) {
  v <- readVcf(fname)
  empty <- data.frame(key = character(), DS = numeric(), DSP = numeric(), DSC = character(), DSR = character(),
                      DSPS = numeric(), DSCS = character(), DSPX = numeric(), DSCX = character(), stringsAsFactors = FALSE)
  if (nrow(v) == 0 || ncol(v) == 0) return(list(df = empty, sample = NA_character_))
  g <- geno(v)
  col <- 1L
  if ("DS" %in% names(g) && ncol(g$DS) > 1) {
    col <- which.max(colSums(!is.na(g$DS)))
  }
  get <- function(f) {
    if (!(f %in% names(g))) return(rep(NA, nrow(v)))
    x <- as.vector(g[[f]][, col])
    x[x %in% c("", ".")] <- NA
    x
  }
  df <- data.frame(key = vkey(v), DS = as.numeric(get("DS")), DSP = as.numeric(get("DSP")),
                   DSC = as.character(get("DSC")), DSR = as.character(get("DSR")),
                   DSPS = as.numeric(get("DSPS")), DSCS = as.character(get("DSCS")),
                   DSPX = as.numeric(get("DSPX")), DSCX = as.character(get("DSCX")), stringsAsFactors = FALSE)
  list(df = df, sample = colnames(v)[col])
}

# '##' header lines of a (b)gzipped or plain VCF
vcf_meta_lines <- function(fname) {
  con <- gzfile(fname, "r")
  on.exit(close(con))
  out <- character()
  repeat {
    chunk <- readLines(con, n = 10000)
    if (length(chunk) == 0) break
    h <- startsWith(chunk, "##")
    out <- c(out, chunk[h])
    if (!all(h)) break
  }
  out
}

# The cell's purity (admixture c) from ##dioscuriArtefactModel (SNV fit; NA if the model was not fitted)
dioscuri_purity <- function(fname, sample = NA_character_) {
  lines <- grep("^##dioscuriArtefactModel=<", vcf_meta_lines(fname), value = TRUE)
  lines <- lines[grepl("Type=SNV", lines, fixed = TRUE) & grepl("Purity=", lines, fixed = TRUE)]
  if (!is.na(sample)) {
    s <- lines[grepl(paste0("Sample=", sample, ","), lines, fixed = TRUE)]
    if (length(s)) lines <- s
  }
  if (length(lines) == 0) return(NA_real_)
  suppressWarnings(as.numeric(sub(".*Purity=([^,>]*).*", "\\1", lines[1])))
}

# PASS decision. pass_ptaprob: PTAprob <= cutoff (FALSE where PTAprob is missing); cls / region: DSC / DSR per record
# (NA = none); override: apply the rule above (FALSE = PTAprob only); rescue_ok: records Dioscuri may bring into PASS
# (e.g. not indels set to PTAprob 1 by an exclude list). Returns list(pass, basis = "Dioscuri" / "PTAprob").
dioscuri_decide <- function(pass_ptaprob, cls, region, override = TRUE, rescue_ok = TRUE) {
  n <- length(pass_ptaprob)
  rescue_ok <- rep_len(rescue_ok, n)
  in_region <- !is.na(region) & region != ""
  decisive <- override & !in_region & !is.na(cls)
  sup <- decisive & cls == "supported" & rescue_ok
  con <- decisive & cls == "contradicted"
  pass <- pass_ptaprob
  pass[sup] <- TRUE
  pass[con] <- FALSE
  basis <- rep("PTAprob", n)
  basis[sup | con] <- "Dioscuri"
  list(pass = pass, basis = basis)
}

# Header lines and INFO fields the filters add (VariantAnnotation objects)
dioscuri_info_header <- function(v) {
  rows <- DataFrame(
    Number = c("1", "1", "1"), Type = c("String", "String", "String"),
    Description = c("Dioscuri class in this cell (supported / intermediate / contradicted; missing = no linked-read evidence)",
                    "Copy-number / LOH region of the cell (Dioscuri --cnv-table): PTAprob decides here",
                    "What decided PASS in this cell: Dioscuri (class supported) or PTAprob (<= the cell's cutoff)"),
    row.names = c("DIOSCURI_CLASS", "DIOSCURI_CNV", "PASS_BASIS"))
  keep <- !(rownames(rows) %in% rownames(info(header(v))))
  info(header(v)) <- rbind(info(header(v)), rows[keep, ])
  v
}

# Counts for the header of the filtered VCF (read by ptato_summary.py)
dioscuri_meta <- function(v, rescued, removed, cnv_region, purity, purity_warn, override) {
  m <- function(name, value) DataFrame("Value" = value, row.names = name)
  # pipeline version (env PTATO_VERSION, set in nextflow.config) for traceability
  meta(header(v))$PTATO_version <- m("PTATO_version", Sys.getenv("PTATO_VERSION", "unknown"))
  meta(header(v))$PTATO_DioscuriOverride <- m("PTATO_DioscuriOverride", if (override) "on" else "off")
  meta(header(v))$PTATO_DioscuriRescued <- m("PTATO_DioscuriRescued",
    paste0('"', rescued, ' (Dioscuri supported, PTAprob above the cutoff: PASS)"'))
  meta(header(v))$PTATO_DioscuriRemoved <- m("PTATO_DioscuriRemoved",
    paste0('"', removed, ' (Dioscuri contradicted, PTAprob at or below the cutoff: not PASS)"'))
  meta(header(v))$PTATO_DioscuriCNV <- m("PTATO_DioscuriCNV",
    paste0('"', cnv_region, ' (scored in a copy-number / LOH region: PTAprob decides)"'))
  warn <- !is.na(purity) && purity >= purity_warn
  meta(header(v))$PTATO_DioscuriPurity <- m("PTATO_DioscuriPurity",
    paste0('"', if (is.na(purity)) "NA" else format(purity), if (warn) paste0(" WARNING admixture >= ", purity_warn,
           ": supported calls are fewer, contradicted calls less certain") else "", '"'))
  v
}
