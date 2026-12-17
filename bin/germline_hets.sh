#!/usr/bin/env bash
# Germline heterozygous SNVs for the germline path (SHAPEIT -> AB tables, Dioscuri gHets, CNV BAF), in ONE bcftools
# pass, bgzipped + indexed (2026-12-12; replaces GERMLINE_BIALLELIC_SNVS -> SnpSift -> bgzip/tabix, three tasks).
#
#   germline_hets.sh <batch.vcf.gz> <out.vcf.gz> <threads> <all|biallelic> <normal> [<normal> ...]
#
# Same rule, and the same records, as the SnpSift filter it replaces (modules/local/ShortVariants/SnpSift; checked
# against SnpSift 4.3.1t on synthetic VCFs with every genotype / AD edge case, tests/tools/test_germline_hets.sh):
#   biallelic SNVs (with 'biallelic'; params.germline_biallelic_snvs), and
#   ( known population SNP: INFO/GNOMAD_COMMON[0] = 1 (only if the header declares it), het in every normal )
#   or ( normal VAF AD[1] / (AD[0] + 0.001 + AD[1]) > 0.3, het in every normal, a variant genotype in >= N samples )
#   with N = number of samples - 1 (the SnpSift module counted the spaces between the sample names).
# Two SnpSift semantics are kept on purpose, so the selected sites do not change:
#   - "het" includes half-missing genotypes (./1, 1/., ./0, 0/. and phased): SnpSift's isHet() compares the two alleles
#     and a missing allele differs from a called one;
#   - a variant genotype is one with an ALT allele, half-missing ones included (SnpSift's countVariant()).
# Inside N_PASS() the per-sample OR is '|' ('||' there made the condition true for every record).
set -euo pipefail

if [ $# -lt 5 ]; then
    echo "usage: germline_hets.sh <in.vcf.gz> <out.vcf.gz> <threads> <all|biallelic> <normal> [<normal> ...]" >&2
    exit 1
fi
in=$1; out=$2; threads=$3; mode=$4; shift 4
case "$mode" in all|biallelic) ;; *) echo "germline_hets.sh: mode must be all or biallelic (got '$mode')" >&2; exit 1;; esac

samples=$(bcftools query -l "$in")
n_samples=$(printf '%s\n' "$samples" | grep -c .)
N=$(( n_samples - 1 ))

het=(); vaf=()
for normal in "$@"; do
    hits=$(printf '%s\n' "$samples" | grep -c -x -F -- "$normal" || true)
    if [ "$hits" -ne 1 ]; then
        echo "ERROR: normal sample ${normal} found ${hits} times among the VCF samples (need exactly 1)" >&2
        exit 1
    fi
    k=$(( $(printf '%s\n' "$samples" | grep -n -x -F -- "$normal" | cut -d: -f1) - 1 ))     # 0-based column
    g="GT[$k]"
    het+=("($g=\"het\" || $g=\"./1\" || $g=\"1/.\" || $g=\"./0\" || $g=\"0/.\" || $g=\".|1\" || $g=\"1|.\" || $g=\".|0\" || $g=\"0|.\")")
    vaf+=("FMT/AD[$k:1]/(FMT/AD[$k:0]+0.001+FMT/AD[$k:1])>0.3")
done
join_and() { local s; s=$(printf ' && %s' "$@"); printf '%s' "${s# && }"; }
hets=$(join_and "${het[@]}")
vafs=$(join_and "${vaf[@]}")
variant='GT="alt" | GT="./1" | GT="1/." | GT=".|1" | GT="1|."'
expr="(${vafs} && ${hets} && N_PASS(${variant})>=${N})"
if bcftools view -h "$in" | grep -q '^##INFO=<ID=GNOMAD_COMMON,'; then
    expr="(INFO/GNOMAD_COMMON[0]=1 && ${hets}) || ${expr}"
fi

types=()
if [ "$mode" = biallelic ]; then types=(-m2 -M2 -v snps); fi
echo "germline_hets.sh: ${n_samples} samples, normal(s) $*; filter: ${expr}" >&2
bcftools view --no-version --threads "$threads" ${types[@]+"${types[@]}"} -i "$expr" -Oz -o "$out" "$in"
bcftools index -f -t "$out"
echo "germline_hets.sh: $(bcftools index -n "$out") germline het sites" >&2
