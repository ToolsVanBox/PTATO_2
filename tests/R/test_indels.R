#!/usr/bin/env Rscript
# Synthetic test of bin/excludeIndels.R + bin/ptatoIndelFilter.R:  Rscript tests/R/test_indels.R
# excludeIndels: PTAprob 1 for indels with an exclude-list INFO flag (set on the batch VCF by annotate_exclude_lists.sh;
# named in the 3rd argument) and for C/T insertions in a homopolymer of 5+ (INFO/PTA_HOMOPOLYMER_INSERTION), else 0.
# ptatoIndelFilter keeps PTAprob <= 0.5, then Dioscuri decides the indels it scores (contradicted: not PASS; supported:
# PASS, but not over PTAprob 1 from a rule), and leaves out known variants (6th argument) and fail flags (7th argument).
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "helpers.R"))

#               chrom   pos   ref   alt    context type (NA = not in the context bed), INFO
v <- list(
  middelkamp = list("chr1", 1000, "AT", "A",  "1bp_deletion-1", "MIDDELKAMP_RECURRENT_INDEL"),
  both       = list("chr1", 1500, "AT", "A",  "1bp_deletion-1", "MIDDELKAMP_RECURRENT_INDEL;CRITICAL_MASS_RECURRENT_INDEL"),
  c_ins5     = list("chr1", 2000, "A",  "AC", "C_insertion-5+", "."),
  t_ins5     = list("chr1", 2500, "A",  "AT", "T_insertion-5+", "."),
  t_ins4     = list("chr1", 2600, "A",  "AT", "T_insertion-4",  "."),
  del        = list("chr1", 3000, "AT", "A",  "1bp_deletion-1", "."),
  pon        = list("chr1", 3500, "AT", "A",  "1bp_deletion-1", "GATK_1000G_PON"),
  no_ctx     = list("chr2", 4000, "A",  "AG", NA,               "."),
  big_del    = list("chr2", 5000, "ACGT", "A", "3bp_deletion-1", "CRITICAL_MASS_RECURRENT_INDEL")
)
g <- function(i) vapply(v, function(x) as.character(x[[i]]), "")
chrom <- g(1); pos <- as.integer(g(2)); ref <- g(3); alt <- g(4); type <- g(5); info_col <- g(6)
key <- function(n) paste(chrom[match(n, names(v))], pos[match(n, names(v))], ref[match(n, names(v))],
                         alt[match(n, names(v))], sep = ":")
flag_header <- c(
  '##INFO=<ID=MIDDELKAMP_RECURRENT_INDEL,Number=0,Type=Flag,Description="Middelkamp list">',
  '##INFO=<ID=CRITICAL_MASS_RECURRENT_INDEL,Number=0,Type=Flag,Description="criticalMass list">',
  '##INFO=<ID=GATK_1000G_PON,Number=0,Type=Flag,Description="Panel of normals">')
indels <- write_vcf("CELL_1.indels.vcf", chrom, pos, ref, alt, "GT", rep("0/1", length(v)), flag_header,
                    info = info_col)
# context bed as get_context.R writes it (chrom without "chr", 0-based start, end), not in VCF order
has <- !is.na(type)
bed <- data.frame(sub("^chr", "", chrom), pos - 1L, pos + nchar(ref) - 1L,
                  paste0("AAAAAAAAAA(", type, ")CCCCCCCCCC"), ".", "+")[has, ][sum(has):1, ]
write.table(bed, "context.bed", sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

flags <- "MIDDELKAMP_RECURRENT_INDEL,CRITICAL_MASS_RECURRENT_INDEL"
check_ok(run_script("excludeIndels.R", c(indels, "context.bed", flags, "CELL_1.indels.ptato.vcf")), "excludeIndels.R")
out <- readVcf("CELL_1.indels.ptato.vcf")
stopifnot(identical(vcf_keys("CELL_1.indels.ptato.vcf"), key(names(v))[order(chrom, pos)]))
prob <- geno(out)$PTAprob[, 1, , drop = TRUE]               # variants x 3 models
rownames(prob) <- vcf_keys("CELL_1.indels.ptato.vcf")
one <- key(c("middelkamp", "both", "c_ins5", "t_ins5", "big_del"))
stopifnot(all(prob[one, ] == 1), all(prob[setdiff(rownames(prob), one), ] == 0))
# homopolymer rule as its own flag; the list flags are kept as they came
hp <- setNames(info(out)$PTA_HOMOPOLYMER_INSERTION, rownames(prob))
stopifnot(identical(sort(names(hp)[hp]), sort(key(c("c_ins5", "t_ins5")))))
stopifnot("PTA_HOMOPOLYMER_INSERTION" %in% rownames(info(header(out))))
mk <- setNames(info(out)$MIDDELKAMP_RECURRENT_INDEL, rownames(prob))
stopifnot(identical(sort(names(mk)[mk]), sort(key(c("middelkamp", "both")))))

# Dioscuri classes: t_ins4 contradicted (removed), del supported, middelkamp supported (PTAprob 1 by a list: not rescued),
# no_ctx intermediate (PTAprob decides), pon supported (fail flag wins), c_ins5 contradicted; the rest not scored
dsc <- c(t_ins4 = "contradicted", del = "supported", middelkamp = "supported", no_ctx = "intermediate",
         pon = "supported", c_ins5 = "contradicted")[names(v)]
dio <- write_dioscuri("CELL_1.dioscuri.vcf", chrom, pos, ref, alt, unname(dsc))
check_ok(run_script("ptatoIndelFilter.R", c("CELL_1.indels.ptato.vcf", dio, "filtered.vcf")), "ptatoIndelFilter.R")
fi <- readVcf("filtered.vcf")
stopifnot(identical(sort(vcf_keys("filtered.vcf")), sort(key(c("del", "pon", "no_ctx")))))
stopifnot(identical(setNames(info(fi)$PASS_BASIS, vcf_keys("filtered.vcf"))[key(c("del", "no_ctx"))],
                    setNames(c("Dioscuri", "PTAprob"), key(c("del", "no_ctx")))))
stopifnot(grepl("^\"?1 ", meta(header(fi))$PTATO_DioscuriRemoved$Value),
          grepl("^\"?0 ", meta(header(fi))$PTATO_DioscuriRescued$Value))
# override off: PTAprob alone (as before Dioscuri)
check_ok(run_script("ptatoIndelFilter.R", c("CELL_1.indels.ptato.vcf", dio, "filtered_off.vcf", "False")),
         "ptatoIndelFilter.R (override off)")
stopifnot(identical(sort(vcf_keys("filtered_off.vcf")), sort(key(c("t_ins4", "del", "pon", "no_ctx")))))
# the panel of normals as fail flag: not PASS (also when Dioscuri supports it), counted
check_ok(run_script("ptatoIndelFilter.R", c("CELL_1.indels.ptato.vcf", dio, "filtered_pon.vcf", "True", "0.03", "-",
                                            "GATK_1000G_PON")),
         "ptatoIndelFilter.R (fail flag)")
stopifnot(identical(sort(vcf_keys("filtered_pon.vcf")), sort(key(c("del", "no_ctx")))))
stopifnot(grepl("^\"?1 \\(GATK_1000G_PON 1;", meta(header(readVcf("filtered_pon.vcf")))$PTATO_FailFlagExcluded$Value))

# only one list named: the other list's flag does not set PTAprob
check_ok(run_script("excludeIndels.R", c(indels, "context.bed", "MIDDELKAMP_RECURRENT_INDEL", "CELL_1.indels.m.ptato.vcf")),
         "excludeIndels.R (one list)")
prob_m <- geno(readVcf("CELL_1.indels.m.ptato.vcf"))$PTAprob[, 1, , drop = TRUE]
rownames(prob_m) <- rownames(prob)
stopifnot(all(prob_m[key("big_del"), ] == 0), all(prob_m[key("both"), ] == 1))
# "-": no list
check_ok(run_script("excludeIndels.R", c(indels, "context.bed", "-", "CELL_1.indels.none.ptato.vcf")), "excludeIndels.R (-)")
prob_n <- geno(readVcf("CELL_1.indels.none.ptato.vcf"))$PTAprob[, 1, , drop = TRUE]
rownames(prob_n) <- rownames(prob)
stopifnot(identical(names(which(prob_n[, 1] == 1)), key(c("c_ins5", "t_ins5"))))
# a named list flag that the VCF does not declare (annotation did not run): fail instead of excluding nothing
plain <- write_vcf("CELL_1.plain.indels.vcf", chrom, pos, ref, alt, "GT", rep("0/1", length(v)))
stopifnot(run_script("excludeIndels.R", c(plain, "context.bed", flags, "CELL_1.indels.bad.ptato.vcf"))$status != 0)

# known population variants in the indel filter (6th argument): never PASS (also when Dioscuri supports them), counted
iv <- readVcf("CELL_1.indels.ptato.vcf")
info(header(iv)) <- rbind(info(header(iv)), DataFrame(Number = "A", Type = "Integer", Description = "Common gnomAD allele",
                                                    row.names = "GNOMAD_COMMON"))
gk <- vcf_keys("CELL_1.indels.ptato.vcf") == key("del")
info(iv)$GNOMAD_COMMON <- IntegerList(lapply(gk, function(x) if (x) 1L else integer()))
writeVcf(iv, "CELL_1.indels.known.ptato.vcf")
check_ok(run_script("ptatoIndelFilter.R", c("CELL_1.indels.known.ptato.vcf", dio, "filtered_known.vcf", "True", "0.03",
                                            "GNOMAD_COMMON")),
         "ptatoIndelFilter.R (known variants)")
stopifnot(identical(sort(vcf_keys("filtered_known.vcf")), sort(key(c("pon", "no_ctx")))))
stopifnot(grepl("^\"?1 ", meta(header(readVcf("filtered_known.vcf")))$PTATO_KnownVariantExcluded$Value))

# a cell without indels (empty context bed too): header only through both steps
empty <- write_vcf("EMPTY.indels.vcf", character(), integer(), character(), character(), "", character(), flag_header)
invisible(file.create("empty.bed"))
check_ok(run_script("excludeIndels.R", c(empty, "empty.bed", flags, "EMPTY.indels.ptato.vcf")), "excludeIndels.R (empty)")
check_ok(run_script("ptatoIndelFilter.R", c("EMPTY.indels.ptato.vcf", dio, "empty_filtered.vcf", "True", "0.03", "-",
                                            "GATK_1000G_PON")),
         "ptatoIndelFilter.R (empty)")
stopifnot(length(vcf_keys("empty_filtered.vcf")) == 0)
cat("excludeIndels.R + ptatoIndelFilter.R: all checks passed\n")
