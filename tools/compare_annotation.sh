#!/usr/bin/env bash
# Compares the two-step annotation (BCFTOOLS_ANNOTATE_GNOMAD + ANNOTATE_EXCLUDE_LISTS: <run_id>.excl.vcf.gz) with the one-pass
# annotation (ANNOTATE_BATCH_VCF: <run_id>.annotated.vcf.gz) of the same batch VCF:
#   compare_annotation.sh <two_step.vcf.gz> <one_pass.vcf.gz>
# Records (all columns, INFO order and values, genotypes) and header lines must be identical, except the ##bcftools_ command lines.
# Needs bcftools (e.g. singularity exec <bcftools image> tools/compare_annotation.sh ...). Prints counts only.
set -euo pipefail
a=$1; b=$2
# scratch dir: $TMPDIR if writable (inside a container it can point to a read-only /scratch), else /tmp, else here
for t in "${TMPDIR:-}" /tmp .; do
    [ -n "$t" ] && w=$t/cmp_annotation.$$ && mkdir -p "$w" 2>/dev/null && break
done
trap 'rm -rf "$w"' EXIT
for f in a b; do
    v=${!f}
    bcftools view -H "$v" | md5sum | cut -d' ' -f1 > "$w/$f.md5"
    bcftools view -H "$v" | wc -l | tr -d ' ' > "$w/$f.n"
    bcftools view -h "$v" | grep -v '^##bcftools_' > "$w/$f.header"
done
echo "records: two-step $(cat "$w/a.n"), one-pass $(cat "$w/b.n")"
if [ "$(cat "$w/a.md5")" = "$(cat "$w/b.md5")" ]; then echo "records: IDENTICAL"; else echo "records: DIFFER"; fail=1; fi
if cmp -s "$w/a.header" "$w/b.header"; then echo "header (without ##bcftools_ lines): IDENTICAL"; else echo "header: DIFFERS"; diff "$w/a.header" "$w/b.header" | head -20; fail=1; fi
exit ${fail:-0}
