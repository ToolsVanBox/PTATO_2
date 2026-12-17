# Shared helpers for the R tests in tests/R (sourced by each test_*.R). Synthetic data only; genome positions are
# taken from the public hg38 reference (BSgenome.Hsapiens.UCSC.hg38).
suppressMessages(library(VariantAnnotation))
bin_dir <- normalizePath(file.path(here, "..", "..", "bin"))
work_dir <- tempfile("ptato_rtest"); dir.create(work_dir); setwd(work_dir)

# Writes a one-sample VCF (bgzipped + tabix index, as the pipeline passes them) and returns the .vcf.gz path.
# fmt: FORMAT keys (e.g. "GT:PTAprob"); values: one FORMAT string per record; header: extra ## lines.
# info: INFO column per record (default ".")
write_vcf <- function(name, chrom, pos, ref, alt, fmt, values, header = character(), sample = "CELL_1", info = ".") {
  chroms <- unique(chrom)
  # real VCFs (GATK/SMuRF) always carry contig lines, also without records
  lines <- c("##fileformat=VCFv4.2",
             paste0("##contig=<ID=", if (length(chroms)) chroms else "chr1", ">"),
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             header,
             paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", sample), collapse = "\t"))
  if (length(pos) > 0) {
    o <- order(match(chrom, chroms), pos)
    lines <- c(lines, paste(chrom, pos, ".", ref, alt, "100", "PASS", info, fmt, values, sep = "\t")[o])
  }
  txt <- file.path(work_dir, name)
  writeLines(lines, txt)
  gz <- Rsamtools::bgzip(txt, paste0(txt, ".gz"), overwrite = TRUE)
  Rsamtools::indexTabix(gz, format = "vcf")
  unlink(txt)
  gz
}
ptaprob_header <- '##FORMAT=<ID=PTAprob,Number=3,Type=Float,Description="PTA probability values">'
gnomad_header <- '##INFO=<ID=GNOMAD_COMMON,Number=A,Type=Integer,Description="Common gnomAD allele">'
# Dioscuri VCF (FORMAT DS / DSP / DSC / DSR; ##dioscuriArtefactModel with the cell's purity, as Dioscuri 1.0.0 writes it)
dioscuri_header <- function(purity = 0, sample = "CELL_1") {
  c('##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dioscuri score">',
    '##FORMAT=<ID=DSP,Number=1,Type=Float,Description="Dioscuri P(artefact)">',
    '##FORMAT=<ID=DSC,Number=1,Type=String,Description="Dioscuri class">',
    '##FORMAT=<ID=DSR,Number=1,Type=String,Description="Dioscuri copy-number region">',
    '##FORMAT=<ID=DSPS,Number=1,Type=Float,Description="Dioscuri P(artefact), single prior">',
    '##FORMAT=<ID=DSCS,Number=1,Type=String,Description="Dioscuri class, single prior">',
    sprintf(paste0('##dioscuriArtefactModel=<Sample=%s,Type=SNV,Status="fitted",Candidates=500,Prior=0.4,MeanPhi=0.5,',
                   'PhiGrid="0.1 0.5",PhiWeights="0.2 0.8",Purity=%s,MaxFDR=0.1,FdrThreshold=0.2,Supported=100>'),
            sample, purity))
}
# one record per class: cls = supported / intermediate / contradicted / NA (not scored: no record); region = DSR or NA
write_dioscuri <- function(name, chrom, pos, ref, alt, cls, region = NA, purity = 0) {
  region <- rep_len(region, length(pos)); ref <- rep_len(ref, length(pos)); alt <- rep_len(alt, length(pos))
  s <- !is.na(cls)
  ds <- c(supported = "25", intermediate = "5", contradicted = "0.2")[cls[s]]
  dsp <- c(supported = "0.01", intermediate = "0.4", contradicted = "0.95")[cls[s]]
  write_vcf(name, chrom[s], pos[s], ref[s], alt[s], "GT:DS:DSP:DSC:DSR:DSPS:DSCS", paste0("0/1:", ds, ":", dsp, ":", cls[s], ":", ifelse(is.na(region[s]), ".", region[s]), ":", dsp, ":", cls[s]),
            dioscuri_header(purity))
}

# Runs bin/<script> with Rscript; returns stdout lines, stderr lines and the exit status.
run_script <- function(script, args) {
  err <- tempfile(tmpdir = work_dir)
  out <- suppressWarnings(system2("Rscript", c(file.path(bin_dir, script), args), stdout = TRUE, stderr = err))
  status <- attr(out, "status")
  list(out = out, err = if (file.exists(err)) readLines(err) else character(),
       status = if (is.null(status)) 0L else status)
}
check_ok <- function(res, what) {
  if (res$status != 0) {
    cat(res$err, sep = "\n")
    stop(what, " exited with status ", res$status)
  }
}

# CHROM:POS:REF:ALT of each record of a VCF file
vcf_keys <- function(path) {
  v <- readVcf(path)
  if (nrow(v) == 0) return(character())
  rr <- rowRanges(v)
  paste(as.character(seqnames(rr)), start(rr), as.character(rr$REF),
        vapply(rr$ALT, function(x) as.character(x)[1], ""), sep = ":")
}
