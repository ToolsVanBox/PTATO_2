#!/usr/bin/env python3
"""Random multi-sample VCF with the edge cases of the germline het filter. Synthetic, no real data.
make_vcf.py out.vcf n_records n_samples seed [gnomad=1|0]"""
import random, sys

out, n, ns, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
gnomad = len(sys.argv) < 6 or sys.argv[5] == '1'
rng = random.Random(seed)
samples = ['NORMAL'] + ['C%d' % i for i in range(1, ns)]
gts = ['0/1'] * 6 + ['0|1', '1|0', '1/0'] * 2 + ['1/1'] * 3 + ['0/0'] * 3 + ['./.', './1', '1/.', '0/.', './0', '1', '0', '.', '.|1', '1|.', '0|.', '.|0']
bases = 'ACGT'
with open(out, 'w') as f:
    f.write('##fileformat=VCFv4.2\n')
    if gnomad:
        f.write('##INFO=<ID=GNOMAD_COMMON,Number=A,Type=Integer,Description="test">\n')
    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    f.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n')
    f.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n')
    f.write('##contig=<ID=1,length=10000000>\n##contig=<ID=2,length=10000000>\n')
    f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + '\t'.join(samples) + '\n')
    pos = 0
    for i in range(n):
        pos += rng.randint(1, 500)
        chrom = '1' if i < n // 2 else '2'
        if i == n // 2:
            pos = rng.randint(1, 500)
        ref = rng.choice(bases)
        kind = rng.random()
        if kind < 0.75:
            alt = rng.choice([b for b in bases if b != ref])           # biallelic SNV
        elif kind < 0.85:
            alt = ','.join(rng.sample([b for b in bases if b != ref], 2))   # multi-allelic (removed by -m2 -M2)
        else:
            alt = ref + rng.choice(bases)                              # indel (removed by -v snps)
        nalt = alt.count(',') + 1
        info = '.'
        if gnomad:
            r = rng.random()
            info = 'GNOMAD_COMMON=1' if r < 0.3 else ('GNOMAD_COMMON=0' if r < 0.4 else '.')
        cols = []
        # most samples variant, so that countVariant() >= N happens often; some records exactly at the edge
        vprob = rng.choice([0.97, 0.9, 0.6])
        for s in range(ns):
            if s == 0:
                gt = rng.choice(gts)
            else:
                gt = rng.choice(['0/1', '1/1', '0|1']) if rng.random() < vprob else rng.choice(['0/0', './.', '0/0', '.'])
                if rng.random() < 0.05:
                    gt = rng.choice(['./1', '1/.', '.|1', '1|.', '0/.', './0', '0|.', '.|0', '1', '0'])
            r = rng.random()
            if r < 0.06:
                ad = '.'
            elif r < 0.09:
                ad = ','.join(['.'] * (nalt + 1))
            elif r < 0.11:
                ad = str(rng.randint(0, 30))                           # wrong number of values
            elif r < 0.14:
                ad = ','.join(['0'] * (nalt + 1))
            elif r < 0.22:
                t = rng.choice([10, 20, 30, 40, 100])                  # VAF exactly 0.3 (and next to it)
                a = int(round(t * 0.3)) + rng.choice([-1, 0, 0, 1])
                ad = ','.join([str(t - a), str(a)] + ['0'] * (nalt - 1))
            else:
                ad = ','.join(str(rng.randint(0, 40)) for _ in range(nalt + 1))
            cols.append('%s:%s:%d' % (gt, ad, rng.randint(0, 80)))
        f.write('\t'.join([chrom, str(pos), '.', ref, alt, '50', 'PASS', info, 'GT:AD:DP'] + cols) + '\n')
