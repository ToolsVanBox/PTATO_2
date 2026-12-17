#!/usr/bin/env Rscript
# Synthetic test of bin/ptatoFilter.R:  Rscript tests/R/test_ptato_filter.R
# PTAprob: model 1, else 2, else 3; NA cutoff -> 0.5. Dioscuri overrides PTAprob for the calls it scores (2026-12-02):
# supported -> PASS, contradicted -> not PASS; intermediate / unscored / in a copy-number region (DSR) -> PTAprob decides.
# Known population variants and fail flags are never PASS.
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "helpers.R"))

#              pos   PTAprob (1,2,3)    DSC (NA = not scored)  DSR
v <- list(
  pass       = list(100,  "0.1,0.2,0.3",    NA,             NA),
  fail       = list(200,  "0.9,0.1,0.1",    NA,             NA),     # model 1 decides, not the lower models 2/3
  fallback2  = list(300,  ".,0.2,0.9",      NA,             NA),
  fallback3  = list(400,  ".,.,0.35",       NA,             NA),
  equal      = list(500,  "0.4,0.4,0.4",    NA,             NA),     # <= cutoff: PASS
  missing    = list(600,  ".,.,.",          NA,             NA),     # no PTAprob, not scored: never PASS
  rescued    = list(700,  "0.9,0.9,0.9",    "supported",    NA),     # Dioscuri: PASS
  removed    = list(800,  "0.2,0.2,0.2",    "contradicted", NA),     # Dioscuri: not PASS
  inter_pass = list(900,  "0.2,0.2,0.2",    "intermediate", NA),     # PTAprob decides: PASS
  inter_fail = list(1000, "0.9,0.9,0.9",    "intermediate", NA),     # PTAprob decides: FAIL
  cnv_contra = list(1100, "0.2,0.2,0.2",    "contradicted", "CN3"),  # copy-number region: PTAprob decides (PASS)
  cnv_sup    = list(1200, "0.9,0.9,0.9",    "supported",    "LOH"),  # copy-number region: PTAprob decides (FAIL)
  missing_sup = list(1300, ".,.,.",         "supported",    NA),     # no PTAprob, Dioscuri supported: PASS
  sup_low    = list(1400, "0.1,0.1,0.1",    "supported",    NA),     # both agree: PASS, basis Dioscuri
  between    = list(1500, "0.45,0.45,0.45", NA,             NA)      # PASS only with the 0.5 default
)
pos <- vapply(v, `[[`, 0, 1)
cls <- vapply(v, function(x) as.character(x[[3]]), "")
reg <- vapply(v, function(x) as.character(x[[4]]), "")
key <- function(n) paste0("chr1:", pos[n], ":C:T")
scored <- write_vcf("CELL_1.snvs.ptato.vcf", rep("chr1", length(v)), pos, "C", "T", "GT:PTAprob",
                    paste0("0/1:", vapply(v, `[[`, "", 2)), ptaprob_header)
dio <- write_dioscuri("CELL_1.dioscuri.vcf", rep("chr1", length(v)), pos, "C", "T", cls, reg, purity = 0.01)
dio_admixed <- write_dioscuri("CELL_1.admixed.dioscuri.vcf", rep("chr1", length(v)), pos, "C", "T", cls, reg, purity = 0.05)

run_filter <- function(cutoff_line, out, extra = character(), dioscuri = dio, vcf = scored) {
  cut <- file.path(work_dir, paste0(out, ".cutoff.txt"))
  writeLines(cutoff_line, cut)
  res <- run_script("ptatoFilter.R", c(vcf, dioscuri, cut, out, extra))
  check_ok(res, "ptatoFilter.R")
  list(vcf = readVcf(out), err = res$err)
}
hdr <- function(f, name) meta(header(f))[[name]]$Value

# default (override on)
r <- run_filter("0.4 0.38 0.42", "filtered.vcf")
f <- r$vcf
got <- vcf_keys("filtered.vcf")
want <- key(c("pass", "fallback2", "fallback3", "equal", "rescued", "inter_pass", "cnv_contra", "missing_sup", "sup_low"))
stopifnot(identical(sort(got), sort(want)))
basis <- setNames(info(f)$PASS_BASIS, got)
stopifnot(identical(sort(names(basis)[basis == "Dioscuri"]), sort(key(c("rescued", "missing_sup", "sup_low")))),
          all(basis[setdiff(got, key(c("rescued", "missing_sup", "sup_low")))] == "PTAprob"))
dcls <- setNames(info(f)$DIOSCURI_CLASS, got)
stopifnot(dcls[key("cnv_contra")] == "contradicted", is.na(dcls[key("pass")]),
          setNames(info(f)$DIOSCURI_CNV, got)[key("cnv_contra")] == "CN3")
stopifnot(any(grepl("0.4 \\(0.38 - 0.42\\)", hdr(f, "PTAprobCutoff"))),
          grepl("^\"?2 ", hdr(f, "PTATO_DioscuriRescued")),         # rescued, missing_sup
          grepl("^\"?1 ", hdr(f, "PTATO_DioscuriRemoved")),         # removed
          grepl("^\"?2 ", hdr(f, "PTATO_DioscuriCNV")),
          hdr(f, "PTATO_DioscuriOverride") == "on",
          grepl("^\"?0.01\"?$", hdr(f, "PTATO_DioscuriPurity")))

# override off: PTAprob alone (the classes are still written)
r0 <- run_filter("0.4 0.38 0.42", "filtered_off.vcf", extra = "False")
want0 <- key(c("pass", "fallback2", "fallback3", "equal", "removed", "inter_pass", "cnv_contra", "sup_low"))
stopifnot(identical(sort(vcf_keys("filtered_off.vcf")), sort(want0)),
          all(info(r0$vcf)$PASS_BASIS == "PTAprob"), hdr(r0$vcf, "PTATO_DioscuriOverride") == "off",
          grepl("^\"?0 ", hdr(r0$vcf, "PTATO_DioscuriRescued")))

# admixed cell: same calls, a warning in the header and on stderr
ra <- run_filter("0.4 0.38 0.42", "filtered_admixed.vcf", extra = c("True", "0.03"), dioscuri = dio_admixed)
stopifnot(identical(sort(vcf_keys("filtered_admixed.vcf")), sort(want)),
          grepl("0.05 WARNING", hdr(ra$vcf, "PTATO_DioscuriPurity")), any(grepl("WARNING admixture", ra$err)))
# a higher warning threshold: no warning
rb <- run_filter("0.4 0.38 0.42", "filtered_admixed2.vcf", extra = c("True", "0.1"), dioscuri = dio_admixed)
stopifnot(!grepl("WARNING", hdr(rb$vcf, "PTATO_DioscuriPurity")))

# known population variants (INFO/GNOMAD_COMMON = 1, 7th argument): never PASS, even when Dioscuri supports them
known <- c("pass", "rescued")
scored_k <- write_vcf("CELL_1.known.snvs.ptato.vcf", rep("chr1", length(v)), pos, "C", "T", "GT:PTAprob",
                      paste0("0/1:", vapply(v, `[[`, "", 2)), c(ptaprob_header, gnomad_header),
                      info = ifelse(names(v) %in% known, "GNOMAD_COMMON=1", "."))
rk <- run_filter("0.4 0.38 0.42", "filtered_known.vcf", extra = c("True", "0.03", "GNOMAD_COMMON"), vcf = scored_k)
stopifnot(identical(sort(vcf_keys("filtered_known.vcf")), sort(setdiff(want, key(known)))),
          grepl("^\"?2 ", hdr(rk$vcf, "PTATO_KnownVariantExcluded")),
          grepl("^\"?1 ", hdr(rk$vcf, "PTATO_DioscuriRescued")))         # missing_sup only
# without the key: the INFO field is ignored
invisible(run_filter("0.4 0.38 0.42", "filtered_known0.vcf", extra = c("True", "0.03"), vcf = scored_k))
stopifnot(identical(sort(vcf_keys("filtered_known0.vcf")), sort(want)))

# fail flags (8th argument, e.g. GATK_1000G_PON): never PASS, even when Dioscuri supports them; counted in the header
pon_header <- '##INFO=<ID=GATK_1000G_PON,Number=0,Type=Flag,Description="In the panel of normals">'
pon <- c("pass", "fail", "sup_low")                    # "fail" fails anyway: not counted
scored_p <- write_vcf("CELL_1.pon.snvs.ptato.vcf", rep("chr1", length(v)), pos, "C", "T", "GT:PTAprob",
                      paste0("0/1:", vapply(v, `[[`, "", 2)), c(ptaprob_header, gnomad_header, pon_header),
                      info = ifelse(names(v) %in% pon, "GATK_1000G_PON",
                                    ifelse(names(v) == "equal", "GNOMAD_COMMON=1", ".")))
rp <- run_filter("0.4 0.38 0.42", "filtered_pon.vcf", extra = c("True", "0.03", "GNOMAD_COMMON", "GATK_1000G_PON"),
                 vcf = scored_p)
stopifnot(identical(sort(vcf_keys("filtered_pon.vcf")), sort(setdiff(want, key(c("pass", "sup_low", "equal"))))),
          grepl("^\"?2 \\(GATK_1000G_PON 2;", hdr(rp$vcf, "PTATO_FailFlagExcluded")),
          grepl("^\"?1 ", hdr(rp$vcf, "PTATO_KnownVariantExcluded")))
# a fail flag the VCF does not declare: nothing excluded, named in the header
r3 <- run_filter("0.4 0.38 0.42", "filtered_pon3.vcf", extra = c("True", "0.03", "-", "GATK_1000G_PON"), vcf = scored_k)
stopifnot(identical(sort(vcf_keys("filtered_pon3.vcf")), sort(want)),
          grepl("GATK_1000G_PON not in the VCF", hdr(r3$vcf, "PTATO_FailFlagExcluded")))

# no usable cutoff (NA) -> 0.5
invisible(run_filter("NA NA NA", "filtered_na.vcf"))
stopifnot(identical(sort(vcf_keys("filtered_na.vcf")), sort(c(want, key("between")))))

# a Dioscuri VCF without records (no gHets in reach): PTAprob decides everything
dio_empty <- write_dioscuri("EMPTY.dioscuri.vcf", character(), integer(), character(), character(), character())
invisible(run_filter("0.4 0.38 0.42", "filtered_nodio.vcf", dioscuri = dio_empty))
stopifnot(identical(sort(vcf_keys("filtered_nodio.vcf")), sort(want0)))

# a cell without variants: header only, exit 0
empty <- write_vcf("EMPTY.snvs.ptato.vcf", character(), integer(), character(), character(), "", character(),
                   ptaprob_header)
cut <- file.path(work_dir, "empty.cutoff.txt"); writeLines("NA NA NA", cut)
check_ok(run_script("ptatoFilter.R", c(empty, dio, cut, "empty_out.vcf")), "ptatoFilter.R (empty)")
stopifnot(length(vcf_keys("empty_out.vcf")) == 0)
cat("ptatoFilter.R: all checks passed\n")

# the complete annotated VCF (9th argument): every candidate, with status, PTAprob, cutoff and the Dioscuri values;
# the filtered VCF is its PASS subset
ra <- run_filter("0.4 0.38 0.42", "f_sub.vcf", extra = c("True", "0.03", "-", "-", "all.vcf", "BSgenome.Hsapiens.UCSC.hg38"))
all <- readVcf("all.vcf")
st <- setNames(info(all)$PTATO_STATUS, vcf_keys("all.vcf"))
stopifnot(nrow(all) == length(v), identical(sort(names(st)[st == "PASS"]), sort(vcf_keys("f_sub.vcf"))),
          st[key("removed")] == "Dioscuri_contradicted", st[key("fail")] == "PTAprob_above_cutoff",
          st[key("missing")] == "No_PTAprob", st[key("rescued")] == "PASS")
at <- function(field, n) info(all)[[field]][match(key(n), vcf_keys("all.vcf"))]
stopifnot(all(abs(info(all)$PTATO_CUTOFF - 0.4) < 1e-6), abs(at("PTATO_PTAPROB", "fallback2") - 0.2) < 1e-6,
          at("PTATO_PTAPROB_MODEL", "fallback3") == 3, at("PTATO_PASS_PTAPROB", "rescued") == 0,
          at("PTATO_PASS_PTAPROB", "removed") == 1, at("DIOSCURI_DS", "rescued") == 25, at("DIOSCURI_CLASS", "removed") == "contradicted",
          all(grepl("^[ACGT]\\[[CT]>[ACGT]\\][ACGT]$|N", na.omit(info(all)$PTATO_CONTEXT))), !is.na(at("PTATO_CONTEXT", "pass")))
# both priors are carried over; fields Dioscuri did not write (here the context ones) stay empty
stopifnot(at("DIOSCURI_CLASS_SINGLE", "removed") == "contradicted", at("DIOSCURI_DSP_SINGLE", "rescued") == at("DIOSCURI_DSP", "rescued"),
          is.na(at("DIOSCURI_CLASS_CONTEXT", "removed")))
cat("ptatoFilter.R: annotated VCF checks passed\n")
