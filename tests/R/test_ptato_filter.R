#!/usr/bin/env Rscript
# Synthetic test of bin/ptatoFilter.R:  Rscript tests/R/test_ptato_filter.R
# PASS = PTAprob <= cutoff (model 1, else 2, else 3); NA cutoff -> 0.5; Walker WS < 1 -> INFO/WalkerContradicted.
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "helpers.R"))

#            PTAprob (1,2,3)   WS (NA = not in the Walker VCF)
v <- list(
  pass      = list(100, "0.1,0.2,0.3",  1000),
  fail      = list(200, "0.9,0.1,0.1",  1000),   # model 1 decides, not the lower models 2/3
  fallback2 = list(300, ".,0.2,0.9",    NA),
  fallback3 = list(400, ".,.,0.35",     NA),
  equal     = list(500, "0.4,0.4,0.4",  NA),     # <= cutoff: PASS
  missing   = list(600, ".,.,.",        NA),     # no PTAprob at all: never PASS
  contra    = list(700, "0.2,0.2,0.2",  0),      # PASS, Walker contradicts -> flagged
  walker_10 = list(800, "0.2,0.2,0.2",  10),     # 1 <= WS < 1000: not flagged
  between   = list(900, "0.45,0.45,0.45", NA)    # PASS only with the 0.5 default
)
pos <- vapply(v, `[[`, 0, 1)
key <- function(n) paste0("chr1:", pos[n], ":C:T")
scored <- write_vcf("CELL_1.snvs.ptato.vcf", rep("chr1", length(v)), pos, "C", "T", "GT:PTAprob",
                    paste0("0/1:", vapply(v, `[[`, "", 2)), ptaprob_header)
ws <- vapply(v, `[[`, 0, 3)
w <- !is.na(ws)
walker <- write_vcf("CELL_1.walker.vcf", rep("chr1", sum(w)), pos[w], "C", "T", "GT:WS", paste0("0/1:", ws[w]), ws_header)

run_filter <- function(cutoff_line, out, extra = character()) {
  cut <- file.path(work_dir, paste0(out, ".cutoff.txt"))
  writeLines(cutoff_line, cut)
  check_ok(run_script("ptatoFilter.R", c(scored, walker, cut, out, extra)), "ptatoFilter.R")
  readVcf(out)
}

f <- run_filter("0.4 0.38 0.42", "filtered.vcf")
got <- vcf_keys("filtered.vcf")
want <- key(c("pass", "fallback2", "fallback3", "equal", "contra", "walker_10"))
stopifnot(identical(sort(got), sort(want)))
flagged <- got[info(f)$WalkerContradicted]
stopifnot(identical(flagged, key("contra")))
stopifnot(any(grepl("0.4 \\(0.38 - 0.42\\)", meta(header(f))$PTAprobCutoff$Value)))

# contradicted threshold as 5th argument (thresholds.ini walker_contradicted_ws): WS 10 < 15 is flagged too
f15 <- run_filter("0.4 0.38 0.42", "filtered_ws15.vcf", extra = "15")
got15 <- vcf_keys("filtered_ws15.vcf")
stopifnot(identical(sort(got15[info(f15)$WalkerContradicted]), sort(key(c("contra", "walker_10")))))
stopifnot(grepl("WS < 15", info(header(f15))["WalkerContradicted", "Description"]))
# explicit 1 = the default
f1 <- run_filter("0.4 0.38 0.42", "filtered_ws1.vcf", extra = "1")
stopifnot(identical(vcf_keys("filtered_ws1.vcf")[info(f1)$WalkerContradicted], key("contra")))

# known population variants (INFO/GNOMAD_COMMON = 1, 6th argument): never PASS, counted in the header
known <- c("pass", "contra")
scored_k <- write_vcf("CELL_1.known.snvs.ptato.vcf", rep("chr1", length(v)), pos, "C", "T", "GT:PTAprob",
                      paste0("0/1:", vapply(v, `[[`, "", 2)), c(ptaprob_header, gnomad_header),
                      info = ifelse(names(v) %in% known, "GNOMAD_COMMON=1", "."))
cut_k <- file.path(work_dir, "known.cutoff.txt"); writeLines("0.4 0.38 0.42", cut_k)
check_ok(run_script("ptatoFilter.R", c(scored_k, walker, cut_k, "filtered_known.vcf", "1", "GNOMAD_COMMON")),
         "ptatoFilter.R (known variants)")
fk <- readVcf("filtered_known.vcf")
stopifnot(identical(sort(vcf_keys("filtered_known.vcf")), sort(setdiff(want, key(known)))))
stopifnot(grepl("^\"?2 ", meta(header(fk))$PTATO_KnownVariantExcluded$Value))
# without the key: the INFO field is ignored (as before)
check_ok(run_script("ptatoFilter.R", c(scored_k, walker, cut_k, "filtered_known0.vcf", "1")), "ptatoFilter.R (no key)")
stopifnot(identical(sort(vcf_keys("filtered_known0.vcf")), sort(want)))

# fail flags (INFO flag, 7th argument; thresholds.ini fail_info_flags, e.g. GATK_1000G_PON): never PASS, counted in
# the header; together with a known key, and "-" for an unused known key
pon_header <- '##INFO=<ID=GATK_1000G_PON,Number=0,Type=Flag,Description="In the panel of normals">'
pon <- c("pass", "fail", "equal")                       # "fail" fails anyway: not counted
scored_p <- write_vcf("CELL_1.pon.snvs.ptato.vcf", rep("chr1", length(v)), pos, "C", "T", "GT:PTAprob",
                      paste0("0/1:", vapply(v, `[[`, "", 2)), c(ptaprob_header, gnomad_header, pon_header),
                      info = ifelse(names(v) %in% pon, "GATK_1000G_PON",
                                    ifelse(names(v) == "contra", "GNOMAD_COMMON=1", ".")))
check_ok(run_script("ptatoFilter.R", c(scored_p, walker, cut_k, "filtered_pon.vcf", "1", "GNOMAD_COMMON", "GATK_1000G_PON")),
         "ptatoFilter.R (fail flags)")
fp <- readVcf("filtered_pon.vcf")
stopifnot(identical(sort(vcf_keys("filtered_pon.vcf")), sort(setdiff(want, key(c("pass", "equal", "contra"))))))
stopifnot(grepl("^\"?2 \\(GATK_1000G_PON 2;", meta(header(fp))$PTATO_FailFlagExcluded$Value))
stopifnot(grepl("^\"?1 ", meta(header(fp))$PTATO_KnownVariantExcluded$Value))
check_ok(run_script("ptatoFilter.R", c(scored_p, walker, cut_k, "filtered_pon2.vcf", "1", "-", "GATK_1000G_PON")),
         "ptatoFilter.R (fail flags, no known key)")
stopifnot(identical(sort(vcf_keys("filtered_pon2.vcf")), sort(setdiff(want, key(c("pass", "equal"))))))
# a fail flag the VCF does not declare: nothing excluded, named in the header
check_ok(run_script("ptatoFilter.R", c(scored_k, walker, cut_k, "filtered_pon3.vcf", "1", "-", "GATK_1000G_PON")),
         "ptatoFilter.R (undeclared fail flag)")
stopifnot(identical(sort(vcf_keys("filtered_pon3.vcf")), sort(want)),
          grepl("GATK_1000G_PON not in the VCF", meta(header(readVcf("filtered_pon3.vcf")))$PTATO_FailFlagExcluded$Value))

# no usable cutoff (NA) -> 0.5
invisible(run_filter("NA NA NA", "filtered_na.vcf"))
stopifnot(identical(sort(vcf_keys("filtered_na.vcf")), sort(c(want, key("between")))))

# a cell without variants: header only, exit 0
empty <- write_vcf("EMPTY.snvs.ptato.vcf", character(), integer(), character(), character(), "", character(),
                   ptaprob_header)
cut <- file.path(work_dir, "empty.cutoff.txt"); writeLines("NA NA NA", cut)
check_ok(run_script("ptatoFilter.R", c(empty, walker, cut, "empty_out.vcf")), "ptatoFilter.R (empty)")
stopifnot(length(vcf_keys("empty_out.vcf")) == 0)
cat("ptatoFilter.R: all checks passed\n")
