#!/usr/bin/env bash
# Synthetic test of bin/annotate_exclude_lists.sh (needs bcftools, tabix, bgzip, python3):
#   bash tests/tools/test_annotate_exclude_lists.sh
# A 300-bp contig "1" with a homopolymer; candidates written left- and right-aligned, a multi-allelic record, two
# position BEDs (one with "chr" names) and a panel of normals with "chr" names.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
script="$here/../../bin/annotate_exclude_lists.sh"
work=$(mktemp -d "${TMPDIR:-/tmp}/test_annotate_exclude_lists.XXXXXX")
trap 'rm -rf "$work"' EXIT
cd "$work"

python3 - <<'PY'
import random
random.seed(1)
seq = [random.choice('ACGT') for _ in range(300)]
seq[49] = 'G'                       # POS 50 = G, then AAAAAA at 51-56, then C
seq[50:56] = list('AAAAAA')
seq[56] = 'C'
seq[99:102] = list('TCC')           # POS 100-102
seq[139:141] = list('GA')           # POS 140-141
seq[159:161] = list('TG')           # POS 160-161
s = ''.join(seq)
with open('ref.fa', 'w') as f:
    f.write('>1\n' + '\n'.join(s[i:i + 60] for i in range(0, 300, 60)) + '\n')
    f.write('>2\n' + 'ACGT' * 25 + '\n')
b = lambda p: s[p - 1]
rows = [
    (56, 'A', 'AA'),                        # A insertion written right-aligned; left-aligned = 50 G>GA (Middelkamp)
    (100, 'TC', 'T'),                       # deletion at 100 (criticalMass list)
    (120, b(120), 'A' if b(120) != 'A' else 'C'),        # SNV, same allele in the panel
    (130, b(130), 'A' if b(130) != 'A' else 'C'),        # SNV, panel has another ALT here
    (140, 'GA', 'G,TA'),                    # deletion + SNV G>T in padded form; panel has 140 G>T
    (160, 'TG', 'T'),                       # deletion; panel has an insertion at 160
    (170, b(170), 'A' if b(170) != 'A' else 'C'),        # SNV at a listed position of the indel list: not flagged
    (200, b(200), b(200) + 'GG'),           # insertion, nothing
]
with open('in.vcf', 'w') as f:
    f.write('##fileformat=VCFv4.2\n##contig=<ID=1,length=300>\n##contig=<ID=2,length=100>\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCELL_1\n')
    for p, r, a in rows:
        assert s[p - 1:p - 1 + len(r)] == r, (p, r)
        f.write('1\t%d\t.\t%s\t%s\t.\tPASS\t.\tGT\t0/1\n' % (p, r, a))
with open('pon.vcf', 'w') as f:
    f.write('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=300>\n##contig=<ID=chr2,length=100>\n'
            '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
    for p, r, a in [(120, b(120), rows[2][2]),
                    (130, b(130), 'G' if rows[3][2] != 'G' and b(130) != 'G' else 'T'),
                    (140, 'G', 'T'), (160, 'T', 'TCC')]:
        f.write('chr1\t%d\t.\t%s\t%s\t.\t.\t.\n' % (p, r, a))
PY
samtools faidx ref.fa 2>/dev/null || python3 - <<'PY'
# minimal .fai if samtools is absent
import os
off = 0; out = []
with open('ref.fa', 'rb') as f:
    data = f.read().decode()
pos = 0
for block in data.split('>')[1:]:
    name, *lines = block.split('\n')
    lines = [l for l in lines if l]
    start = pos + 1 + len(name) + 1
    out.append('%s\t%d\t%d\t%d\t%d' % (name, sum(map(len, lines)), start, len(lines[0]), len(lines[0]) + 1))
    pos += 1 + len(block)
open('ref.fa.fai', 'w').write('\n'.join(out) + '\n')
PY
bgzip -f in.vcf && tabix -f in.vcf.gz
bgzip -f pon.vcf && tabix -f pon.vcf.gz
printf '1\t49\t50\n1\t169\t170\n2\t5\t6\n' | bgzip > middelkamp.bed.gz && tabix -p bed middelkamp.bed.gz
printf 'chr1\t99\t100\nchr2\t5\t6\n' | bgzip > criticalmass.bed.gz && tabix -p bed criticalmass.bed.gz
printf 'chrUn_decoy\t9\t10\n' | bgzip > bad.bed.gz && tabix -p bed bad.bed.gz

bash "$script" in.vcf.gz ref.fa out.vcf.gz \
    MIDDELKAMP_RECURRENT_INDEL:indel_positions:middelkamp.bed.gz \
    CRITICAL_MASS_RECURRENT_INDEL:indel_positions:criticalmass.bed.gz \
    GATK_1000G_PON:pon:pon.vcf.gz > log.txt
got=$(bcftools query -f '%POS\t%INFO/MIDDELKAMP_RECURRENT_INDEL\t%INFO/CRITICAL_MASS_RECURRENT_INDEL\t%INFO/GATK_1000G_PON[\t%GT]\n' -s CELL_1 out.vcf.gz | tr '\t' ' ')
want='56 1 . . 0/1
100 . 1 . 0/1
120 . . 1 0/1
130 . . . 0/1
140 . . 1 0/1
160 . . 1 0/1
170 . . . 0/1
200 . . . 0/1'
if [ "$got" != "$want" ]; then
    echo "FAIL: flags differ"; echo "got:"; echo "$got"; echo "want:"; echo "$want"; cat log.txt; exit 1
fi
bcftools view -h out.vcf.gz | grep -q '^##INFO=<ID=GATK_1000G_PON,Number=0,Type=Flag' || { echo "FAIL: header"; exit 1; }
# no match at all: the header still declares the flag
bash "$script" in.vcf.gz ref.fa out2.vcf.gz X_FLAG:indel_positions:criticalmass.bed.gz > /dev/null
printf 'chr2\t5\t6\nchr1\t5\t6\n' | bgzip > none.bed.gz && tabix -p bed none.bed.gz
bash "$script" in.vcf.gz ref.fa out3.vcf.gz NONE_FLAG:indel_positions:none.bed.gz > /dev/null
bcftools view -h out3.vcf.gz | grep -q '^##INFO=<ID=NONE_FLAG,' || { echo "FAIL: header without matches"; exit 1; }
[ "$(bcftools view -H -i 'INFO/NONE_FLAG=1' out3.vcf.gz | wc -l | tr -d ' ')" = 0 ] || { echo "FAIL: NONE_FLAG set"; exit 1; }
# a list without autosomes and a bad spec must fail
if bash "$script" in.vcf.gz ref.fa out4.vcf.gz BAD:indel_positions:bad.bed.gz > /dev/null 2>&1; then
    echo "FAIL: a list without autosomes was accepted"; exit 1
fi
if bash "$script" in.vcf.gz ref.fa out5.vcf.gz BAD:pon:middelkamp.bed.gz > /dev/null 2>&1; then
    echo "FAIL: a BED as panel was accepted"; exit 1
fi
echo "annotate_exclude_lists.sh: all checks passed"
