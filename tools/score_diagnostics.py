#!/usr/bin/env python3
"""
score_diagnostics.py - why do two PTATO runs of the same batch give different PASS counts? Separates a change of
the scores from a change of the cutoff, and shows where scores went missing. Standard library; counts only
(cells as Cell_01... in sorted sample-name order, as compare_runs.py).

    python3 tools/score_diagnostics.py <out_dir A> <out_dir B> > score_diagnostics.txt

Per cell and run, from the published files (both runs with publish_intermediate = true for the context lines):
  snv_scored        records in *.snvs.ptato.vcf.gz (every SNV that went into the random forest)
  snv_no_score      of those, no PTAprob at all (all three models missing: no feature row; never PASS)
  snv_m1_missing    model 1 missing (model 2 / 3 used)
  cutoff            the cutoff used (##PTAprobCutoff of *.snvs.ptato.filtered.vcf.gz)
  pass_own          scored SNVs with PTAprob <= own cutoff (= the PASS count)
  pass_at_A_cutoff  scored SNVs with PTAprob <= run A's cutoff: B's scores at A's cutoff. pass_own(A) vs
                    pass_at_A_cutoff(B) differ only through the scores; pass_at_A_cutoff(B) vs pass_own(B) only
                    through the cutoff
  indel_scored / indel_excluded   records in *.indels.ptato.vcf.gz / with PTAprob 1 (exclude list or C/T
                    homopolymer insertion 5+)
  context_lines / context_snv / context_hp5   lines of intermediate/context/<cell>/*.sorted.bed, SNV contexts,
                    C/T insertion-5+ contexts (NA if not published)
Shared SNVs (same CHROM:POS:REF:ALT scored in both): changed score (> 1e-9), scored in A but no score in B, and the
reverse.
"""
import gzip
import os
import sys


def opener(path):
    with open(path, 'rb') as fh:
        gz = fh.read(2) == b'\x1f\x8b'
    return gzip.open(path, 'rt') if gz else open(path)


def walk(root, suffix):
    for d, _, files in os.walk(root, followlinks=True):
        for f in files:
            if f.endswith(suffix):
                yield d, os.path.join(d, f)


def used_prob(field):
    for v in field.split(','):
        if v not in ('.', 'NA', ''):
            try:
                return float(v)
            except ValueError:
                return None
    return None


def read_vcf(path):
    """(sample, meta lines, {key: (PTAprob used, model 1 missing)})"""
    sample, meta, recs = None, [], {}
    with opener(path) as fh:
        for line in fh:
            if line.startswith('##'):
                meta.append(line.rstrip('\n'))
            elif line.startswith('#CHROM'):
                sample = line.rstrip('\n').split('\t')[-1]
            elif line.strip():
                c = line.rstrip('\n').split('\t')
                fmt = dict(zip(c[8].split(':'), c[9].split(':'))) if len(c) > 9 else {}
                p = fmt.get('PTAprob', '.')
                recs[(c[0], c[1], c[3], c[4])] = (used_prob(p), p.split(',')[0] in ('.', 'NA', ''))
    return sample, meta, recs


def cutoff_of(meta):
    for m in meta:
        if m.startswith('##PTAprobCutoff='):
            try:
                return float(m.split('=', 1)[1].strip('"').split()[0])
            except ValueError:
                return None
    return None


def scan(root):
    out = {}
    for d, path in walk(root, '.snvs.ptato.vcf.gz'):
        sample, _, recs = read_vcf(path)
        cut = None
        for f in os.listdir(d):
            if f.endswith('.snvs.ptato.filtered.vcf.gz'):
                cut = cutoff_of(read_vcf(os.path.join(d, f))[1])
        out.setdefault(sample, {}).update(snv=recs, cutoff=cut)
    for _, path in walk(root, '.indels.ptato.vcf.gz'):
        sample, _, recs = read_vcf(path)
        out.setdefault(sample, {}).update(indel=recs)
    for d, path in walk(root, '.sorted.bed'):
        if os.sep + 'context' + os.sep not in path:
            continue
        cell = os.path.basename(d)
        n = snv = hp5 = 0
        with open(path) as fh:
            for line in fh:
                n += 1
                name = line.split('\t')[3] if line.count('\t') >= 3 else ''
                snv += '>' in name
                hp5 += ('C_insertion-5+' in name) or ('T_insertion-5+' in name)
        out.setdefault(('context', cell), {}).update(context=(n, snv, hp5))
    return out


def stats(cell, cut_a):
    snv = cell.get('snv', {})
    cut = cell.get('cutoff')
    probs = [p for p, _ in snv.values()]
    pass_at = lambda c: sum(1 for p in probs if p is not None and c is not None and p <= c) if c is not None else 'NA'
    indel = cell.get('indel', {})
    return [len(snv), sum(1 for p in probs if p is None), sum(1 for _, m in snv.values() if m),
            cut if cut is not None else 'NA', pass_at(cut), pass_at(cut_a), len(indel),
            sum(1 for p, _ in indel.values() if p is not None and p >= 1)]


def main(a_root, b_root):
    a, b = scan(a_root), scan(b_root)
    cells = sorted(k for k in set(a) & set(b) if not isinstance(k, tuple))
    cols = ['snv_scored', 'snv_no_score', 'snv_m1_missing', 'cutoff', 'pass_own', 'pass_at_A_cutoff', 'indel_scored',
            'indel_excluded', 'context_lines', 'context_snv', 'context_hp5']
    print('cell\trun\t' + '\t'.join(cols))
    tot = {'A': [0] * 11, 'B': [0] * 11}
    shared_rows = []
    for i, sample in enumerate(cells, 1):
        label = 'Cell_%02d' % i
        cut_a = a[sample].get('cutoff')
        for run, data in (('A', a), ('B', b)):
            row = stats(data[sample], cut_a)
            ctx = data.get(('context', sample), {}).get('context', ('NA', 'NA', 'NA'))
            row += list(ctx)
            print('%s\t%s\t%s' % (label, run, '\t'.join(str(x) for x in row)))
            for j, x in enumerate(row):
                if isinstance(x, int):
                    tot[run][j] += x
        sa, sb = a[sample].get('snv', {}), b[sample].get('snv', {})
        both = [k for k in sa if k in sb]
        changed = sum(1 for k in both if sa[k][0] is not None and sb[k][0] is not None and abs(sa[k][0] - sb[k][0]) > 1e-9)
        lost = sum(1 for k in both if sa[k][0] is not None and sb[k][0] is None)
        gained = sum(1 for k in both if sa[k][0] is None and sb[k][0] is not None)
        shared_rows.append((label, len(both), changed, lost, gained, len(set(sa) - set(sb)), len(set(sb) - set(sa))))
    for run in ('A', 'B'):
        print('TOTAL\t%s\t%s' % (run, '\t'.join(str(x) if c not in ('cutoff',) else '' for x, c in zip(tot[run], cols))))
    print('\ncell\tshared_snvs\tscore_changed\tscored_A_no_score_B\tno_score_A_scored_B\tonly_in_A\tonly_in_B')
    for r in shared_rows:
        print('\t'.join(str(x) for x in r))


if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
