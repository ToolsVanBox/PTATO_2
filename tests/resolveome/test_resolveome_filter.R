#!/usr/bin/env Rscript
# Synthetic test of bin/resolveome_filter.R (base R only):  Rscript tests/resolveome/test_resolveome_filter.R
# Each variant is built to hit one rule; the expected outcome is checked.
script <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))),
                                  "..", "..", "bin", "resolveome_filter.R"))
dir <- tempfile("resolveome_test"); dir.create(dir); setwd(dir)
hdr <- c("Chrom", "Position", "Ref", "Alt", "Depth", "Alt_depth", "VAF", "Num_reads_F", "Num_reads_R", "Forw_SD", "Rev_SD")
row <- function(chrom, pos, alt, vaf, f, r, fsd, rsd) list(chrom, pos, "A", alt, 20, f + r, vaf, f, r, fsd, rsd)
write_tab <- function(path, rows) {
  lines <- c(paste(hdr, collapse = "\t"),
             vapply(rows, function(x) paste(vapply(x, function(v) if (is.na(v)) "" else as.character(v), ""),
                                            collapse = "\t"), ""))
  writeLines(lines, path)
}
# variant                                          S1 (vaf, F, R, fSD, rSD)        S2                      NORMAL
v <- list(
  pass      = list(c("1", 100, "C"), list(0.50, 3, 3, 30, 30), list(0.40, 2, 2, 25, 40), NULL),
  weak_all  = list(c("1", 200, "C"), list(0.50, 1, 1, NA, NA), list(0.50, 1, 0, NA, NA), NULL),   # rule 1
  weak_one  = list(c("1", 300, "C"), list(0.50, 1, 1, NA, NA), list(0.50, 3, 3, 30, 30), NULL),   # kept
  low_vaf   = list(c("1", 400, "C"), list(0.10, 3, 3, 30, 30), list(0.12, 3, 3, 30, 30), NULL),   # rule 2
  vaf_equal = list(c("1", 500, "C"), list(0.15, 3, 3, 30, 30), NULL, NULL),                     # 0.15: inclusive
  low_sd    = list(c("1", 600, "C"), list(0.50, 3, 3, 10, 30), list(0.50, 3, 3, 12, 35), NULL),   # rule 3 (fw 11)
  sd_one    = list(c("1", 700, "C"), list(0.50, 3, 1, 30, NA), NULL, NULL),                     # rev NA: PASS
  rna       = list(c("1", 800, "G"), list(0.50, 3, 3, 30, 30), NULL, NULL),                     # rule 4
  germline  = list(c("2", 100, "C"), list(0.50, 3, 3, 30, 30), list(0.50, 3, 3, 30, 30), list(0.50, 5, 5, 40, 40)),
  decoy     = list(c("chrUn_KI270742v1", 50, "C"), list(0.05, 3, 3, 30, 30), NULL, NULL)        # '_' in contig
)
for (i in 1:3) {
  s <- c("S1", "S2", "NORMAL")[i]
  rows <- list()
  for (x in v) if (!is.null(x[[i + 1]])) rows[[length(rows) + 1]] <- do.call(row, c(list(x[[1]][1], as.integer(x[[1]][2]), x[[1]][3]), x[[i + 1]]))
  write_tab(paste0(s, ".pileup_2_vaf.txt"), rows); write_tab(paste0(s, ".pileup_2_bpstart.txt"), rows)
}
writeLines(c("Chrom\tPosition\tRef\tAlt", "1\t800\tA\tG"), "rna.txt")
run <- function(inclusive) {
  st <- system2("Rscript", c(script, "S1,S2,NORMAL", "0.15", inclusive, "20", "2", "rna.txt", "out"), stdout = TRUE)
  r <- read.delim("out.removed_sites.tsv", colClasses = "character")
  sort(paste(r$Chrom, r$Position, sep = ":"))
}
got <- run("TRUE")
want <- sort(c("1:200", "1:400", "1:600", "1:800", "chrUn_KI270742v1:50"))
stopifnot(identical(got, want))
got_strict <- run("FALSE")                                  # the original's '>' : 0.15 itself is removed
stopifnot(identical(got_strict, sort(c(want, "1:500"))))
cat("resolveome_filter.R: all checks passed\n")
