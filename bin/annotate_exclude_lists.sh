#!/usr/bin/env bash
# Exclude-list flags on the batch VCF (before SMuRF), decided 2026-11-27:
#
#   annotate_exclude_lists.sh <in.vcf.gz> <reference.fasta> <out.vcf.gz> FLAG:KIND:FILE [FLAG:KIND:FILE ...]
#   (env THREADS = bcftools threads of the output; env KEYS_ONLY=1 = write flag_keys.tsv, header_flags.txt, flag_cols.txt and stop)
#
# Every record of <in.vcf.gz> is split into one row per ALT allele and left-aligned against the reference
# (bcftools norm -f -m -any), and each row is matched in that form:
#   KIND indel_positions  FILE = position BED (.bed.gz + .tbi; end = the 1-based POS, e.g. PTA_Indel_ExcludeList_
#                         positions_Middelkamp_v2.bed.gz): an indel allele whose left-aligned POS is listed
#   KIND pon              FILE = VCF (.vcf.gz + .tbi, e.g. GATK's 1000g_pon.hg38.vcf.gz), itself split and left-aligned
#                         here: a SNV allele by CHROM, POS, REF and ALT, an indel allele by its left-aligned POS (any
#                         indel of the panel there)
# A record with a matching allele gets the INFO flag FLAG (Number=0, record level: SMuRF passes only biallelic records
# on, so for a candidate the record is the allele). The records themselves, their order, FILTER and genotypes are not
# changed (checked: record count); the header declares every FLAG, also when nothing matches.
# Contig names: the lists may differ from the VCF in the "chr" prefix (1 vs chr1); names are translated. A list
# without any autosome (1-22 or chr1-chr22) cannot match anything and stops the script.
# Only bcftools, tabix, bgzip and plain awk (the bcftools 1.17 container's awk is busybox: no 'f (' concatenation and
# no parenthesised 'in' tests).
set -euo pipefail
export LC_ALL=C

if [ $# -lt 4 ]; then
    echo "usage: $0 <in.vcf.gz> <reference.fasta> <out.vcf.gz> FLAG:KIND:FILE [...]" >&2
    exit 2
fi
in=$1
fasta=$2
out=$3
shift 3

stamp() { echo "[$(date '+%H:%M:%S')]   exclude-list keys: $*" >&2; }
stamp "sites"
# 1. sites, the record number in ID, one allele per row, left-aligned
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$in" > orig_keys.tsv
bcftools view -G "$in" \
    | awk 'BEGIN { FS = OFS = "\t" } /^#/ { print; next } { n++; $3 = n; print }' \
    | bcftools norm -f "$fasta" -m -any -c w -Ob -o norm_sites.bcf 2> norm_sites.log
bcftools view -v indels -Ou norm_sites.bcf | bcftools query -f '%ID\t%CHROM\t%POS\n' > cand_indels.tsv
bcftools view -v snps -Ou norm_sites.bcf | bcftools query -f '%ID\t%CHROM\t%POS\t%REF\t%ALT\n' > cand_snvs.tsv
stamp "normalised"
echo "candidates: $(wc -l < orig_keys.tsv | tr -d ' ') records; $(wc -l < cand_snvs.tsv | tr -d ' ') SNV and" \
     "$(wc -l < cand_indels.tsv | tr -d ' ') indel alleles after splitting; bcftools norm:" \
     "$(grep -h '^Lines' norm_sites.log | cut -f2 || true) (total/split/joined/realigned/...)"
grep -v '^Lines' norm_sites.log | head -5 >&2 || true
cut -f2 cand_indels.tsv > c1.txt; cut -f2 cand_snvs.tsv >> c1.txt; sort -u c1.txt > vcf_contigs.txt; rm -f c1.txt

# "chr" translation, VCF style -> list style: 1 = add "chr", 0 = strip it, -1 = none
chr_mode() {   # $1 = file with the list's contig names
    local list_chr vcf_chr
    list_chr=$(grep -c '^chr' "$1" || true)
    vcf_chr=$(grep -c '^chr' vcf_contigs.txt || true)
    if [ "$list_chr" -gt 0 ] && [ "$vcf_chr" -eq 0 ] && [ -s vcf_contigs.txt ]; then echo 1
    elif [ "$list_chr" -eq 0 ] && [ "$vcf_chr" -gt 0 ]; then echo 0
    else echo -1; fi
}
check_autosomes() {   # $1 = contig names of the list, $2 = list file (for the message)
    if ! grep -qE '^(chr)?([1-9]|1[0-9]|2[0-2])$' "$1"; then
        echo "ERROR: exclude list $2 has no autosome (1-22 or chr1-chr22); contigs e.g. $(head -3 "$1" | tr '\n' ' ')" >&2
        exit 1
    fi
}
# VCF name -> list name (two columns), for the candidates' contigs
rename_table() {   # $1 = mode
    awk -v m="$1" 'BEGIN { OFS = "\t" } { t = $1; if (m == 1 && t !~ /^chr/) t = "chr" t; if (m == 0) sub(/^chr/, "", t); print $1, t }' vcf_contigs.txt
}
# regions (list names, 1-based, POS-1 .. POS+pad) around the candidates of a table (chrom column c, pos column p)
regions() {   # $1 = table, $2 = chrom column, $3 = pos column, $4 = rename table, $5 = pad
    awk -v c="$2" -v p="$3" -v pad="$5" 'BEGIN { FS = OFS = "\t" }
        NR == FNR { to[$1] = $2; next }
        { s = $p - 1; if (s < 1) s = 1; print to[$c], s, $p + pad }' "$4" "$1" | sort -u -k1,1 -k2,2n
}
# record numbers of the candidates (ID, CHROM, POS, ...) whose CHROM POS is in a table of CHROM POS (VCF names)
match_positions() {   # $1 = CHROM POS table, $2 = candidates
    awk 'BEGIN { FS = OFS = "\t" } NR == FNR { s[$1 SUBSEP $2] = 1; next } { k = $2 SUBSEP $3; if (k in s) print $1 }' "$1" "$2"
}

flags=()
header=header_flags.txt
: > "$header"
for spec in "$@"; do
    flag=${spec%%:*}
    rest=${spec#*:}
    kind=${rest%%:*}
    file=${rest#*:}
    if [ -z "$flag" ] || [ -z "$kind" ] || [ -z "$file" ] || [ "$kind" = "$rest" ]; then
        echo "ERROR: list spec '$spec' is not FLAG:KIND:FILE" >&2
        exit 2
    fi
    if [ ! -s "$file" ] || [ ! -s "$file.tbi" ]; then
        echo "ERROR: exclude list $file or its index $file.tbi is missing or empty" >&2
        exit 1
    fi
    tabix -l "$file" > "list_contigs.$flag.txt"
    check_autosomes "list_contigs.$flag.txt" "$file"
    mode=$(chr_mode "list_contigs.$flag.txt")
    rename_table "$mode" > "rename.$flag.txt"
    : > "ids.$flag.txt"
    name=$(basename "$file")
    case "$kind" in
    indel_positions)
        case "$file" in *.bed.gz) ;; *) echo "ERROR: $flag: KIND indel_positions needs a .bed.gz (got $file)" >&2; exit 2 ;; esac
        if [ -s cand_indels.tsv ]; then
            regions cand_indels.tsv 2 3 "rename.$flag.txt" 1 > "regions.$flag.txt"
            # list names back to VCF names; BED end = POS
            tabix -R "regions.$flag.txt" "$file" \
                | awk 'BEGIN { FS = OFS = "\t" } NR == FNR { back[$2] = $1; next } { if ($1 in back) print back[$1], $3 }' \
                      "rename.$flag.txt" - | sort -u > "listed.$flag.tsv"
            match_positions "listed.$flag.tsv" cand_indels.tsv | sort -u > "ids.$flag.txt"
        fi
        desc="An indel allele of this record is, left-aligned, at a position of $name (indel exclude list; record level)"
        ;;
    pon)
        case "$file" in *.vcf.gz) ;; *) echo "ERROR: $flag: KIND pon needs a .vcf.gz (got $file)" >&2; exit 2 ;; esac
        cat cand_snvs.tsv > pon_cand.tsv
        awk 'BEGIN { FS = OFS = "\t" } { print $1, $2, $3, ".", "." }' cand_indels.tsv >> pon_cand.tsv
        if [ -s pon_cand.tsv ]; then
            # panel records near the candidates (a record that left-aligns onto a candidate starts at or right of it),
            # renamed to the VCF's contig names (= the reference's), split and left-aligned
            regions pon_cand.tsv 2 3 "rename.$flag.txt" 200 > "regions.$flag.txt"
            awk 'BEGIN { OFS = "\t" } { print $2, $1 }' "rename.$flag.txt" > "rename_back.$flag.txt"
            bcftools view -R "regions.$flag.txt" -Ou "$file" \
                | bcftools annotate --rename-chrs "rename_back.$flag.txt" -Ou \
                | bcftools norm -f "$fasta" -m -any -c w -Ou 2> "norm.$flag.log" \
                | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' | sort -u > "panel.$flag.tsv"
            awk 'BEGIN { FS = OFS = "\t" } length($3) == 1 && length($4) == 1 && $4 ~ /^[ACGT]$/ { print }' \
                "panel.$flag.tsv" > "panel_snvs.$flag.tsv"
            awk 'BEGIN { FS = OFS = "\t" } length($3) != length($4) && $4 !~ /[<>*\[\]]/ { print $1, $2 }' \
                "panel.$flag.tsv" | sort -u > "panel_indels.$flag.tsv"
            {
                awk 'BEGIN { FS = OFS = "\t" } NR == FNR { s[$1 SUBSEP $2 SUBSEP $3 SUBSEP $4] = 1; next }
                     { k = $2 SUBSEP $3 SUBSEP $4 SUBSEP $5; if (k in s) print $1 }' "panel_snvs.$flag.tsv" cand_snvs.tsv
                match_positions "panel_indels.$flag.tsv" cand_indels.tsv
            } | sort -u > "ids.$flag.txt"
        fi
        desc="A SNV allele of this record is in $name (same CHROM, POS, REF, ALT), or an indel allele is, left-aligned, at the position of an indel there (both sides split and left-aligned; record level)"
        ;;
    *)
        echo "ERROR: $flag: unknown KIND '$kind' (indel_positions or pon)" >&2
        exit 2
        ;;
    esac
    echo "##INFO=<ID=$flag,Number=0,Type=Flag,Description=\"$desc\">" >> "$header"
    flags+=("$flag")
    echo "$flag ($kind, $name): $(wc -l < "ids.$flag.txt" | tr -d ' ') records flagged (contig translation: $mode)"
done

stamp "lists matched"
# 2. one row per flagged record: CHROM POS REF ALT and 1/0 per flag (records with the same key: either sets it)
: > hits.tsv
i=0
for f in "${flags[@]}"; do
    i=$((i + 1))
    awk -v i="$i" 'BEGIN { OFS = "\t" } { print $1, i }' "ids.$f.txt" >> hits.tsv
done
awk -v nf="${#flags[@]}" 'BEGIN { FS = OFS = "\t" }
    NR == FNR { hit[$1 SUBSEP $2] = 1; any[$1] = 1; next }
    { n++
      if (n in any) {
          k = $1 OFS $2 OFS $3 OFS $4
          if (k in seen) { } else { seen[k] = 1; m++; order[m] = k }
          for (i = 1; i <= nf; i++) { h = n SUBSEP i; if (h in hit) set[k SUBSEP i] = 1 }
      } }
    END { for (j = 1; j <= m; j++) { k = order[j]; line = k
            for (i = 1; i <= nf; i++) { s = k SUBSEP i; x = 0; if (s in set) x = 1; line = line OFS x }
            print line } }' hits.tsv orig_keys.tsv > flag_keys.tsv

# 3. annotate (exact key CHROM, POS, REF, full ALT string, as the gnomAD step)
cols="CHROM,POS,REF,ALT"
for f in "${flags[@]}"; do cols="$cols,INFO/$f"; done
if [ -n "${KEYS_ONLY:-}" ]; then
    # used by annotate_batch_vcf.sh, which applies flag_keys.tsv together with the gnomAD keys in one pass: stop here
    echo "$cols" > flag_cols.txt
    for f in "${flags[@]}"; do echo "$f: $(wc -l < "ids.$f.txt" | tr -d ' ') records flagged"; done
    exit 0
fi
if [ -s flag_keys.tsv ]; then
    bgzip -c flag_keys.tsv > flag_keys.tsv.gz
    tabix -f -s1 -b2 -e2 flag_keys.tsv.gz
    bcftools annotate -a flag_keys.tsv.gz -h "$header" -c "$cols" --threads "${THREADS:-1}" -Oz -o "$out" "$in"
else
    echo "no record matches any exclude list"
    bcftools annotate -h "$header" --threads "${THREADS:-1}" -Oz -o "$out" "$in"
fi
bcftools index -t -f --threads "${THREADS:-1}" "$out"

n_in=$(wc -l < orig_keys.tsv | tr -d ' ')
n_out=$(bcftools view -H "$out" | wc -l | tr -d ' ')
if [ "$n_in" != "$n_out" ]; then
    echo "ERROR: record count changed by the annotation: $n_in in, $n_out out" >&2
    exit 1
fi
for f in "${flags[@]}"; do
    echo "$f: $(bcftools view -H -i "INFO/$f=1" "$out" | wc -l | tr -d ' ') records in the output"
done
