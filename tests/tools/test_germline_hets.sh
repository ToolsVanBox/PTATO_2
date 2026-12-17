#!/usr/bin/env bash
# bin/germline_hets.sh selects exactly the records the old SnpSift filter selected (modules/local/ShortVariants/
# SnpSift, SnpSift 4.3.1t). Synthetic VCFs (tests/tools/germline_hets/make_vcf.py) with the edge cases: half-missing
# and haploid genotypes, missing / short / zero AD, VAF at 0.3, GNOMAD_COMMON 1 / 0 / absent / no header, variant
# counts at the threshold, multi-allelic records and indels. The expected_*.txt files hold CHROM POS REF ALT of the
# records SnpSift kept (made once with the SnpSift jar, see the README). Needs bcftools.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
d=$here/germline_hets
script=$here/../../bin/germline_hets.sh
tmp=${TMPDIR:-/tmp}; [ -d "$tmp" ] && [ -w "$tmp" ] || tmp=/tmp   # a host TMPDIR may not exist inside a container
w=$(mktemp -d "$tmp/germline_hets.XXXXXX")   # 6 X: BusyBox mktemp (bcftools image) needs them
trap 'rm -rf "$w"' EXIT
fail=0

check() {   # name vcf mode normals...
    local name=$1 vcf=$2 mode=$3; shift 3
    "$script" "$d/$vcf" "$w/out.vcf.gz" 1 "$mode" "$@" 2> "$w/err" || { echo "FAIL $name: script failed"; cat "$w/err"; fail=1; return; }
    if [ ! -s "$w/out.vcf.gz.tbi" ]; then echo "FAIL $name: no index"; fail=1; return; fi
    if bcftools view -H "$w/out.vcf.gz" | cut -f1-5 | cmp -s - "$d/expected_${name}.txt"; then
        echo "ok   $name ($(wc -l < "$d/expected_${name}.txt" | tr -d ' ') records)"
    else
        echo "FAIL $name: $(bcftools view -H "$w/out.vcf.gz" | wc -l | tr -d ' ') records, expected $(wc -l < "$d/expected_${name}.txt" | tr -d ' ')"
        fail=1
    fi
}

check a_biallelic_NORMAL    a.vcf.gz biallelic NORMAL
check a_biallelic_NORMAL_C1 a.vcf.gz biallelic NORMAL C1
check a_biallelic_C3        a.vcf.gz biallelic C3
check a_all_NORMAL          a.vcf.gz all NORMAL
check b_biallelic_NORMAL    b.vcf.gz biallelic NORMAL     # no GNOMAD_COMMON header

# a normal that is not in the VCF must stop the script
if "$script" "$d/a.vcf.gz" "$w/x.vcf.gz" 1 biallelic NOPE 2> "$w/err"; then
    echo "FAIL missing normal: no error"; fail=1
elif grep -q "found 0 times" "$w/err"; then echo "ok   missing normal stops"; else echo "FAIL missing normal: wrong message"; fail=1; fi

[ $fail -eq 0 ] && echo "all germline_hets checks passed" || { echo "germline_hets checks FAILED"; exit 1; }
