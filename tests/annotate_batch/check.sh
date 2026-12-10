#!/usr/bin/env bash
# Synthetic check that bin/annotate_batch_vcf.sh (one pass) gives the same records, INFO values and header lines as the two
# steps (gnomAD key table + annotate_exclude_lists.sh, then annotate). Needs bcftools, bgzip, tabix, python3. Run from anywhere:
#   bash tests/annotate_batch/check.sh
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); bin=$here/../../bin
work=${TMPDIR:-/tmp}/annotate_batch_check; rm -rf "$work"; mkdir -p "$work"; cd "$work"
python3 - <<'PY'
import random
random.seed(1)
seq = ''.join(random.choice('ACGT') for _ in range(2000))
seq = seq[:300] + 'AAAAAAAA' + seq[308:]          # a homopolymer to left-align in
open('ref.fa', 'w').write('>chr1\n' + seq + '\n')
open('ref.fa.fai', 'w').write('chr1\t%d\t6\t%d\t%d\n' % (len(seq), len(seq), len(seq) + 1))
hdr = ['##fileformat=VCFv4.2', '##contig=<ID=chr1,length=%d>' % len(seq),
       '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
       '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tN\tC1']
rows = []
def rec(pos, ref, alt): rows.append((pos, '\t'.join(['chr1', str(pos), '.', ref, alt, '100', 'PASS', '.', 'GT', '0/1', '0/0'])))
for pos in range(50, 1900, 37):                    # SNVs
    r = seq[pos - 1]; a = 'ACGT'[('ACGT'.index(r) + 1) % 4]
    rec(pos, r, a)
rec(299, seq[298], seq[298] + 'A')                 # insertion at a homopolymer edge
rec(450, seq[449:452], seq[449])                   # deletion
rec(500, seq[499], seq[499] + 'T,' + 'G')          # multiallelic: insertion + SNV
rec(700, seq[699:702], seq[699] + ',' + seq[699] + 'C')
rows.sort()
open('in.vcf', 'w').write('\n'.join(hdr + [r for _, r in rows]) + '\n')
# gnomAD resource: some of the SNVs (exact allele), the multiallelic SNV allele, one wrong ALT
res = ['##fileformat=VCFv4.2', '##contig=<ID=chr1,length=%d>' % len(seq), '##INFO=<ID=GNOMAD_COMMON,Number=0,Type=Flag,Description="x">',
       '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO']
n = 0
for pos in range(50, 1900, 37):
    n += 1
    r = seq[pos - 1]; a = 'ACGT'[('ACGT'.index(r) + 1) % 4]
    if n % 3 == 0: res.append('\t'.join(['chr1', str(pos), '.', r, a, '.', '.', 'GNOMAD_COMMON']))
    if n % 7 == 0: res.append('\t'.join(['chr1', str(pos), '.', r, 'ACGT'[('ACGT'.index(r) + 2) % 4], '.', '.', 'GNOMAD_COMMON']))
res.append('\t'.join(['chr1', '450', '.', seq[449:452], seq[449], '.', '.', 'GNOMAD_COMMON']))
body = sorted(res[4:], key=lambda l: int(l.split('\t')[1]))
open('gnomad.vcf', 'w').write('\n'.join(res[:4] + body) + '\n')
# exclude lists: indel positions (BED, end = POS); the second list shares no position
open('mid.bed', 'w').write('chr1\t298\t299\nchr1\t449\t450\n')
open('crit.bed', 'w').write('chr1\t699\t700\n')
PY
bgzip -f gnomad.vcf; bcftools index -t gnomad.vcf.gz
bgzip -f mid.bed; tabix -p bed mid.bed.gz; bgzip -f crit.bed; tabix -p bed crit.bed.gz
bgzip -c in.vcf > in.vcf.gz; bcftools index -t in.vcf.gz
W=$PWD
specs=(MIDDELKAMP_RECURRENT_INDEL:indel_positions:$W/mid.bed.gz CRITICAL_MASS_RECURRENT_INDEL:indel_positions:$W/crit.bed.gz)

# --- reference: the two steps one after the other (gnomAD key table + annotate, then the exclude-list script as before)
mkdir ref; cd ref
"$bin/gnomad_keys.sh" $W/in.vcf.gz $W/gnomad.vcf.gz > /dev/null
if [ -s gnomad_keys.tsv ]; then
    bgzip -c gnomad_keys.tsv > k.gz; tabix -s1 -b2 -e2 k.gz
    bcftools annotate -a k.gz -h header_gnomad.txt -c CHROM,POS,REF,ALT,INFO/GNOMAD_COMMON -Oz -o step1.vcf.gz $W/in.vcf.gz
else
    bcftools annotate -h header_gnomad.txt -Oz -o step1.vcf.gz $W/in.vcf.gz
fi
bcftools index -t step1.vcf.gz
mkdir x; cd x
"$bin/annotate_exclude_lists.sh" $W/ref/step1.vcf.gz $W/ref.fa $W/two_step.vcf.gz "${specs[@]}" > /dev/null
cd $W

# --- one pass
mkdir one; cd one
"$bin/annotate_batch_vcf.sh" $W/in.vcf.gz $W/one_pass.vcf.gz $W/ref.fa $W/gnomad.vcf.gz 2 "${specs[@]}" > /dev/null 2> one.err
cd $W

# --- compare: records (with INFO and genotypes) and header lines, without the bcftools command / date lines
for f in two_step one_pass; do
    bcftools view -H $f.vcf.gz > $f.records
    bcftools view -h $f.vcf.gz | grep -v '^##bcftools_' > $f.header
done
cmp two_step.records one_pass.records && cmp two_step.header one_pass.header
echo "records: $(wc -l < one_pass.records); GNOMAD_COMMON: $(grep -c GNOMAD_COMMON one_pass.records); MIDDELKAMP: $(grep -c MIDDELKAMP_RECURRENT_INDEL one_pass.records); CRITICAL_MASS: $(grep -c CRITICAL_MASS_RECURRENT_INDEL one_pass.records)"
echo "IDENTICAL: records, INFO values and header lines (except the ##bcftools_ command lines) of the two steps and the one pass"

# --- only gnomAD, only lists
mkdir g; cd g; "$bin/annotate_batch_vcf.sh" $W/in.vcf.gz $W/g.vcf.gz $W/ref.fa $W/gnomad.vcf.gz 2 > /dev/null 2>&1; cd $W
bcftools view -H g.vcf.gz | cut -f8 | grep -q GNOMAD_COMMON
mkdir l; cd l; "$bin/annotate_batch_vcf.sh" $W/in.vcf.gz $W/l.vcf.gz $W/ref.fa - 2 "${specs[@]}" > /dev/null 2>&1; cd $W
bcftools view -H l.vcf.gz | cut -f8 | grep -q MIDDELKAMP_RECURRENT_INDEL
echo "OK: gnomAD only, lists only"
