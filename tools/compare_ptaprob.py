#!/usr/bin/env python3
"""
compare_ptaprob.py - per cell, how much the PTAprob of the SAME variants differs between two PTATO runs, and how
many variants lie between the two runs' cutoffs. Standard library; prints counts and statistics only.

    python3 tools/compare_ptaprob.py <out_dir A> <out_dir B> > compare_ptaprob.txt

Uses the scored SNV VCFs (*.snvs.ptato.vcf.gz: every SNV with its three PTAprob values) and *.ptaprobcutoff.txt of
both runs, matched to a cell by the VCF header sample (labels Cell_01... in sorted name order, as compare_runs.py).
PTAprob used = model 1, or model 2 / 3 when missing (since B1; v1 also replaced 0 - rare, see the B1 check).
"""
import gzip
import os
import statistics
import sys


def opener(path):
    with open(path, 'rb') as fh:
        gz = fh.read(2) == b'\x1f\x8b'
    return gzip.open(path, 'rt') if gz else open(path)


def used(values):
    for v in values.split(','):
        if v not in ('.', 'NA', ''):
            try:
                return float(v)
            except ValueError:
                return None
    return None


def scan(root):
    """{cell: {'prob': {key: PTAprob}, 'cutoff': [cutoff, walker, cossim]}}"""
    out = {}
    cut_by_dir = {}
    for d, _, files in os.walk(root, followlinks=True):
        for f in files:
            if f.endswith('.ptaprobcutoff.txt'):
                with open(os.path.join(d, f)) as fh:
                    cut_by_dir[d] = (fh.read().split() + ['NA'] * 3)[:3]
    for d, _, files in os.walk(root, followlinks=True):
        for f in files:
            if not f.endswith('.snvs.ptato.vcf.gz'):
                continue
            probs, sample = {}, None
            with opener(os.path.join(d, f)) as fh:
                for line in fh:
                    if line.startswith('#CHROM'):
                        sample = line.rstrip('\n').split('\t')[-1]
                    elif not line.startswith('#') and line.strip():
                        c = line.rstrip('\n').split('\t')
                        fmt = dict(zip(c[8].split(':'), c[9].split(':')))
                        probs[(c[0], c[1], c[3], c[4])] = used(fmt.get('PTAprob', '.'))
            if sample:
                out[sample] = {'prob': probs, 'cutoff': cut_by_dir.get(d, ['NA'] * 3)}
    return out


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def main(a_root, b_root):
    a, b = scan(a_root), scan(b_root)
    cells = sorted(set(a) & set(b))
    print('cell\tcutoff_A (walker, cossim)\tcutoff_B (walker, cossim)\tscored_A\tscored_B\tshared\tchanged\t'
          'median_abs_diff\tmean_diff(B-A)\tshare_abs_diff>0.05\tbetween_cutoffs_A\tbetween_cutoffs_B')
    for i, cell in enumerate(cells, 1):
        pa, pb = a[cell]['prob'], b[cell]['prob']
        shared = [k for k in pa if k in pb and pa[k] is not None and pb[k] is not None]
        diffs = [pb[k] - pa[k] for k in shared]
        changed = sum(1 for d in diffs if abs(d) > 1e-9)
        ca, cb = num(a[cell]['cutoff'][0]), num(b[cell]['cutoff'][0])
        lo, hi = (min(ca, cb), max(ca, cb)) if ca is not None and cb is not None else (None, None)
        between = lambda probs: (sum(1 for v in probs.values() if v is not None and lo < v <= hi)
                                 if lo is not None else 'NA')
        print('Cell_%02d\t%s (%s, %s)\t%s (%s, %s)\t%d\t%d\t%d\t%d\t%s\t%s\t%s\t%s\t%s' % (
            i, *a[cell]['cutoff'], *b[cell]['cutoff'], len(pa), len(pb), len(shared), changed,
            '%.4f' % statistics.median([abs(d) for d in diffs]) if diffs else 'NA',
            '%+.4f' % statistics.mean(diffs) if diffs else 'NA',
            '%.3f' % (sum(1 for d in diffs if abs(d) > 0.05) / len(diffs)) if diffs else 'NA',
            between(pa), between(pb)))


if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
