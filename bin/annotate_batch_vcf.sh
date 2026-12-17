#!/usr/bin/env bash
# gnomAD marker and exclude-list flags on the batch VCF in ONE pass over the genotypes (instead of two annotation steps
# one after the other, each reading and writing the whole VCF):
#
#   annotate_batch_vcf.sh <in.vcf.gz> <out.vcf.gz> <reference.fasta> <gnomad.vcf.gz or -> <threads> [FLAG:KIND:FILE ...]
#
# 0. the sites (no genotypes) are written once, sites.bcf;
# 1. the key tables are built from them, in parallel and in separate folders: gnomad_keys.sh (gnomAD; skipped with "-")
#    and annotate_exclude_lists.sh with KEYS_ONLY=1 (skipped without list specs);
# 2. one bcftools pipeline writes the output: annotate (gnomAD) | annotate (flags). The result equals the two steps one after
#    the other (same keys, same header lines in the same order); only the ##bcftools_annotateCommand lines differ;
# 3. the output is indexed and its record count checked against the input's (counted while the keys were built).
# Timestamps go to stderr (so the time per stage can be read in .command.err).
set -euo pipefail
export LC_ALL=C
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
if [ $# -lt 5 ]; then
    echo "usage: $0 <in.vcf.gz> <out.vcf.gz> <reference.fasta> <gnomad.vcf.gz|-> <threads> [FLAG:KIND:FILE ...]" >&2
    exit 2
fi
abs() { case "$1" in /*) echo "$1" ;; *) echo "$PWD/$1" ;; esac; }
in=$(abs "$1"); out=$2; fasta=$(abs "$3"); gnomad=$4; threads=$5
shift 5
specs=()
for spec in "$@"; do        # FLAG:KIND:FILE with an absolute FILE (the keys are built in another folder)
    flag=${spec%%:*}; rest=${spec#*:}; kind=${rest%%:*}; file=${rest#*:}
    specs+=("$flag:$kind:$(abs "$file")")
done
[ "$gnomad" = "-" ] || gnomad=$(abs "$gnomad")
if [ "$gnomad" = "-" ] && [ ${#specs[@]} -eq 0 ]; then
    echo "ERROR: neither a gnomAD resource nor an exclude list given: nothing to annotate" >&2
    exit 2
fi
stamp() { echo "[$(date '+%H:%M:%S')] $*" >&2; }

# the key tables need the sites only: write them ONCE (no genotypes, small), instead of every key step reading all genotypes
# of the batch VCF again (the first measurement, 6.4 M records: the key steps took 20 of the 27 minutes)
stamp "sites: start"
bcftools view -G --threads "$threads" -Ob -o sites.bcf "$in"
bcftools index -f sites.bcf
sites=$PWD/sites.bcf
stamp "sites: done"
stamp "keys: start"
pids=()
if [ "$gnomad" != "-" ]; then
    mkdir -p keys_gnomad
    ( cd keys_gnomad && "$here/gnomad_keys.sh" "$sites" "$gnomad" ) & pids+=($!)
fi
if [ ${#specs[@]} -gt 0 ]; then
    mkdir -p keys_flags
    ( cd keys_flags && KEYS_ONLY=1 "$here/annotate_exclude_lists.sh" "$sites" "$fasta" unused.vcf.gz "${specs[@]}" ) & pids+=($!)
fi
fail=0
for pid in "${pids[@]}"; do wait "$pid" || fail=1; done
[ "$fail" -eq 0 ] || { echo "ERROR: building the key tables failed" >&2; exit 1; }
stamp "keys: done"

# annotate stages (gnomAD first, flags second, as the two steps ran one after the other)
stage_cmds=()
n_in=""
if [ "$gnomad" != "-" ]; then
    n_in=$(cat keys_gnomad/n_records.txt)
    if [ -s keys_gnomad/gnomad_keys.tsv ]; then
        bgzip -c keys_gnomad/gnomad_keys.tsv > keys_gnomad/gnomad_keys.tsv.gz
        tabix -f -s1 -b2 -e2 keys_gnomad/gnomad_keys.tsv.gz
        stage_cmds+=("-a keys_gnomad/gnomad_keys.tsv.gz -h keys_gnomad/header_gnomad.txt -c CHROM,POS,REF,ALT,INFO/GNOMAD_COMMON")
    else
        echo "WARNING: no allele of any record is in the gnomAD resource" >&2
        stage_cmds+=("-h keys_gnomad/header_gnomad.txt")
    fi
fi
if [ ${#specs[@]} -gt 0 ]; then
    n_flags=$(wc -l < keys_flags/orig_keys.tsv | tr -d ' ')
    if [ -n "$n_in" ] && [ "$n_in" != "$n_flags" ]; then
        echo "ERROR: the two key steps counted different numbers of records: $n_in, $n_flags" >&2
        exit 1
    fi
    n_in=$n_flags
    if [ -s keys_flags/flag_keys.tsv ]; then
        bgzip -c keys_flags/flag_keys.tsv > keys_flags/flag_keys.tsv.gz
        tabix -f -s1 -b2 -e2 keys_flags/flag_keys.tsv.gz
        stage_cmds+=("-a keys_flags/flag_keys.tsv.gz -h keys_flags/header_flags.txt -c $(cat keys_flags/flag_cols.txt)")
    else
        echo "no record matches any exclude list"
        stage_cmds+=("-h keys_flags/header_flags.txt")
    fi
fi

stamp "annotate: start (${#stage_cmds[@]} stage(s))"
if [ ${#stage_cmds[@]} -eq 2 ]; then
    bcftools annotate ${stage_cmds[0]} --threads "$threads" -Ou "$in" \
        | bcftools annotate ${stage_cmds[1]} --threads "$threads" -Oz -o "$out"
else
    bcftools annotate ${stage_cmds[0]} --threads "$threads" -Oz -o "$out" "$in"
fi
stamp "annotate: done"
bcftools index -t -f --threads "$threads" "$out"
n_out=$(bcftools index -n "$out")      # our own index: it has the record counts
if [ "$n_in" != "$n_out" ]; then
    echo "ERROR: record count changed by the annotation: $n_in in, $n_out out" >&2
    exit 1
fi
echo "annotated $n_out records"
if [ "$gnomad" != "-" ]; then bcftools view -H -i 'INFO/GNOMAD_COMMON[*]=1' "$out" | wc -l | sed 's/^ *//; s/$/ records with a GNOMAD_COMMON allele/'; fi
stamp "all done"
