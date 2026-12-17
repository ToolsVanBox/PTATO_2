#!/usr/bin/env python3
"""
gained_lost.py - per cell, the PTATO PASS SNVs that run B gained or lost compared with run A, and how often Walker
contradicts them in B (INFO/WalkerContradicted, written since phase B1). Standard library; counts only.

    python3 tools/gained_lost.py <out_dir A> <out_dir B> > gained_lost.txt

Only the PTATO filtered SNV VCFs are needed (*.snvs.ptato.filtered.vcf.gz), matched to a cell by the sample in the
VCF header; cells labelled Cell_01... in sorted name order (the same labels as compare_runs.py).
"""
import gzip
import math
import os
import sys


def opener(path):
    with open(path, 'rb') as fh:
        gz = fh.read(2) == b'\x1f\x8b'
    return gzip.open(path, 'rt') if gz else open(path)


def pass_vcfs(root):
    out = {}
    for d, _, files in os.walk(root, followlinks=True):
        for f in files:
            if f.endswith('.snvs.ptato.filtered.vcf.gz'):
                path = os.path.join(d, f)
                calls, sample = {}, None
                with opener(path) as fh:
                    for line in fh:
                        if line.startswith('#CHROM'):
                            sample = line.rstrip('\n').split('\t')[-1]
                        elif not line.startswith('#') and line.strip():
                            c = line.split('\t', 8)
                            calls[(c[0], c[1], c[3], c[4])] = 'WalkerContradicted' in c[7].split(';')
                if sample:
                    out[sample] = calls
    return out


def share(k, n):
    if n == 0:
        return 'NA'
    z, p = 1.96, k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return '%.3f [%.3f-%.3f]' % (p, c - h, c + h)


def main(a_root, b_root):
    a, b = pass_vcfs(a_root), pass_vcfs(b_root)
    cells = sorted(set(a) | set(b))
    print('cell\tin_both\tonly_B (gained)\tonly_A (lost)\tflagged_in_both\tflagged_gained\t'
          'flagged_share_both [95% CI]\tflagged_share_gained [95% CI]')
    tot = [0] * 5
    for i, cell in enumerate(cells, 1):
        ca, cb = a.get(cell, {}), b.get(cell, {})
        both = set(ca) & set(cb)
        gained = set(cb) - set(ca)
        lost = set(ca) - set(cb)
        fb = sum(cb[k] for k in both)
        fg = sum(cb[k] for k in gained)
        row = [len(both), len(gained), len(lost), fb, fg]
        tot = [x + y for x, y in zip(tot, row)]
        print('Cell_%02d\t%d\t%d\t%d\t%d\t%d\t%s\t%s' % ((i,) + tuple(row) + (share(fb, len(both)), share(fg, len(gained)))))
    print('TOTAL\t%d\t%d\t%d\t%d\t%d\t%s\t%s' % (tuple(tot) + (share(tot[3], tot[0]), share(tot[4], tot[1]))))


if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
