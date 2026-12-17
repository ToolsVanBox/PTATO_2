#!/usr/bin/env python3
"""
compare_runs.py - compare two PTATO runs of the same batch per cell (e.g. PTATO v1 baseline vs PTATO 2.0.0 with
SMuRF v4 and the new thresholds). Standard library only; prints aggregate numbers only (cells as Cell_01...).

    python3 tools/compare_runs.py <out_dir run A> <out_dir run B> > compare_runs.txt

Files are found by name anywhere under each out_dir (PTATO v1 and 2.0.0 lay them out differently) and matched to a
cell by the sample name in their VCF header:
  *.SMuRF.filtered.vcf[.gz] with one sample   SMuRF calls of the cell (SNVs / indels)
  *.snvs.ptato.filtered.vcf.gz                PTATO PASS SNVs; ##PTAprobCutoff = the cell's cutoff
  *.indels.ptato.filtered.vcf.gz              PTATO PASS indels
  *.walker.vcf.gz                             Walker score (FORMAT/WS) of the cell's variants
Run 2.0.0 with publish_intermediate = true, so its per-cell SMuRF and Walker VCFs are published.
Walker: WS >= 1000 supports, WS < 1 contradicts (no informative reads: no WS). Lower contradicted share = cleaner.
"""
import collections
import gzip
import math
import os
import re
import sys


def opener(path):
    with open(path, 'rb') as fh:              # gzip/bgzip by content, not by name
        gz = fh.read(2) == b'\x1f\x8b'
    return gzip.open(path, 'rt') if gz else open(path)


def find(root, pattern):
    rx = re.compile(pattern)
    for d, _, files in os.walk(root, followlinks=True):   # published folders may be symlinks
        for f in files:
            if rx.search(f):
                yield os.path.join(d, f)


def header(path):
    meta, samples = [], []
    with opener(path) as fh:
        for line in fh:
            if line.startswith('##'):
                meta.append(line)
            elif line.startswith('#CHROM'):
                samples = line.rstrip('\n').split('\t')[9:]
                break
    return meta, samples


def records(path):
    with opener(path) as fh:
        for line in fh:
            if not line.startswith('#'):
                yield line.rstrip('\n').split('\t')


def is_snv(cols):
    return len(cols[3]) == 1 and all(len(a) == 1 for a in cols[4].split(','))


def by_cell(root, pattern, label, single_sample=True):
    out, found, skipped = {}, 0, collections.Counter()
    for path in find(root, pattern):
        found += 1
        _, samples = header(path)
        if single_sample and len(samples) != 1:
            skipped['%d samples in header' % len(samples)] += 1
            continue
        if samples:
            out[samples[-1]] = path
    # diagnostics on stderr (counts only): which files were found and why some were not used
    sys.stderr.write('%s\t%s: %d files found, %d used%s\n' % (os.path.basename(root.rstrip('/')), label, found, len(out),
                     ''.join(', %d skipped (%s)' % (n, why) for why, n in skipped.items())))
    return out


def wilson(k, n):
    if n == 0:
        return "NA (n=0)"
    z, p = 1.96, k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return "%.3f [%.3f-%.3f] (n=%d)" % (p, c - h, c + h, n)


def run_stats(root):
    smurf = by_cell(root, r'\.SMuRF\.filtered\.vcf(\.gz)?$', 'SMuRF per cell')
    snv_pass = by_cell(root, r'\.snvs\.ptato\.filtered\.vcf\.gz$', 'PTATO PASS SNVs')
    indel_pass = by_cell(root, r'\.indels\.ptato\.filtered\.vcf\.gz$', 'PTATO PASS indels')
    walker = by_cell(root, r'\.walker\.vcf\.gz$', 'Walker')
    stats = {}
    for cell in set(smurf) | set(snv_pass):
        s = {}
        if cell in smurf:
            recs = list(records(smurf[cell]))
            s['smurf_snv'] = sum(1 for r in recs if is_snv(r))
            s['smurf_indel'] = len(recs) - s['smurf_snv']
        pass_keys = set()
        if cell in snv_pass:
            meta, _ = header(snv_pass[cell])
            cut = [m for m in meta if m.startswith('##PTAprobCutoff')]
            s['cutoff'] = cut[0].split('=', 1)[1].strip().strip('"').split()[0] if cut else 'NA'
            pass_keys = {(r[0], r[1], r[3], r[4]) for r in records(snv_pass[cell])}
            s['pass_snv'] = len(pass_keys)
        if cell in indel_pass:
            s['pass_indel'] = sum(1 for _ in records(indel_pass[cell]))
        if cell in walker and pass_keys:
            sup = con = 0
            for r in records(walker[cell]):
                if (r[0], r[1], r[3], r[4]) not in pass_keys or len(r) < 10:
                    continue
                fmt = dict(zip(r[8].split(':'), r[9].split(':')))
                try:
                    ws = float(fmt.get('WS', '.'))
                except ValueError:
                    continue
                sup += ws >= 1000
                con += ws < 1
            s['ws_support'], s['ws_contra'] = sup, con
        stats[cell] = s
    return stats


def main(a_root, b_root):
    a, b = run_stats(a_root), run_stats(b_root)
    cells = sorted(set(a) | set(b))
    label = {c: "Cell_%02d" % i for i, c in enumerate(cells, 1)}
    keys = ['smurf_snv', 'smurf_indel', 'cutoff', 'pass_snv', 'pass_indel', 'ws_support', 'ws_contra']
    print("cells: A %d, B %d, in both %d" % (len(a), len(b), len(set(a) & set(b))))
    print("cell\t" + "\t".join("A_%s\tB_%s" % (k, k) for k in keys))
    tot = {(run, k): 0 for run in ('A', 'B') for k in keys}
    for c in cells:
        row = [label[c]]
        for k in keys:
            for run, st in (('A', a), ('B', b)):
                v = st.get(c, {}).get(k, 'NA')
                row.append(str(v))
                if k != 'cutoff' and isinstance(v, int):
                    tot[(run, k)] += v
        print("\t".join(row))
    print()
    for k in ('smurf_snv', 'smurf_indel', 'pass_snv', 'pass_indel'):
        ta, tb = tot[('A', k)], tot[('B', k)]
        print("total_%s\tA %d\tB %d\t%+.1f%%" % (k, ta, tb, 100.0 * (tb / ta - 1) if ta else 0))
    for run in ('A', 'B'):
        s, c = tot[(run, 'ws_support')], tot[(run, 'ws_contra')]
        print("walker_contradicted_share_PASS_%s\t%s" % (run, wilson(c, s + c)))


if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
