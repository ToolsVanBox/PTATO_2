#!/usr/bin/env python3
"""
ptato_summary.py - one table per batch: per cell the SMuRF calls, the PTATO cutoff and the PASS calls (phase B3).

    ptato_summary.py --run <run_id> --samples s1,s2 --smurf a,b --snv a,b --cutoff a,b --indel a,b --out <file>

Comma-separated, in the same cell order: sample ids, SMuRF per-cell VCFs, PTATO filtered SNV VCFs,
ptaprobcutoff.txt files, PTATO filtered indel VCFs. Standard library only.
"""
import argparse
import gzip


def opener(path):
    with open(path, 'rb') as fh:
        gz = fh.read(2) == b'\x1f\x8b'
    return gzip.open(path, 'rt') if gz else open(path)


def scan(path):
    """(meta lines, records as column lists)"""
    meta, recs = [], []
    with opener(path) as fh:
        for line in fh:
            if line.startswith('##'):
                meta.append(line.rstrip('\n'))
            elif not line.startswith('#') and line.strip():
                recs.append(line.rstrip('\n').split('\t'))
    return meta, recs


def known_excluded(meta, key='PTATO_KnownVariantExcluded'):
    for m in meta:
        if m.startswith('##%s=' % key):
            try:
                return int(m.split('=', 1)[1].strip('"').split()[0])
            except ValueError:
                return 0
    return 0


def is_snv(cols):
    return len(cols[3]) == 1 and all(len(a) == 1 for a in cols[4].split(','))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--run', required=True)
    for opt in ('--samples', '--smurf', '--snv', '--cutoff', '--indel'):
        p.add_argument(opt, required=True)
    p.add_argument('--out', required=True)
    a = p.parse_args()
    # pass_*_known_excluded: known population variants (e.g. gnomAD common alleles) that would have passed but are not
    # PASS - an estimate of germline leakage (##PTATO_KnownVariantExcluded in the filtered VCFs; 0 if absent);
    # pass_*_flag_excluded: calls with a fail flag (e.g. GATK_1000G_PON) that would have passed (##PTATO_FailFlagExcluded)
    cols = ['cell', 'smurf_snv', 'smurf_indel', 'cutoff', 'cutoff_walker', 'cutoff_cossim', 'cutoff_used',
            'pass_snv', 'pass_snv_walker_contradicted', 'pass_snv_known_excluded', 'pass_snv_flag_excluded', 'pass_indel',
            'pass_indel_known_excluded', 'pass_indel_flag_excluded']
    rows, totals = [], dict.fromkeys(['smurf_snv', 'smurf_indel', 'pass_snv', 'pass_snv_walker_contradicted',
                                      'pass_snv_known_excluded', 'pass_snv_flag_excluded', 'pass_indel',
                                      'pass_indel_known_excluded', 'pass_indel_flag_excluded'], 0)
    lists = [x.split(',') for x in (a.samples, a.smurf, a.snv, a.cutoff, a.indel)]
    if len({len(x) for x in lists}) != 1:
        raise SystemExit('ptato_summary.py: the five lists differ in length')
    entries = sorted(zip(*lists))
    for sample_id, smurf_vcf, snv_vcf, cutoff_txt, indel_vcf in entries:
        cell = sample_id[len(a.run) + 1:] if sample_id.startswith(a.run + '_') else sample_id
        _, smurf = scan(smurf_vcf)
        snv_meta, snv = scan(snv_vcf)
        indel_meta, indel = scan(indel_vcf)
        with open(cutoff_txt) as fh:
            parts = (fh.read().split() + ['NA', 'NA', 'NA'])[:3]
        used = next((m.split('=', 1)[1].strip('"').split()[0] for m in snv_meta if m.startswith('##PTAprobCutoff=')), 'NA')
        r = {'cell': cell,
             'smurf_snv': sum(1 for c in smurf if is_snv(c)), 'smurf_indel': sum(1 for c in smurf if not is_snv(c)),
             'cutoff': parts[0], 'cutoff_walker': parts[1], 'cutoff_cossim': parts[2], 'cutoff_used': used,
             'pass_snv': len(snv),
             'pass_snv_walker_contradicted': sum(1 for c in snv if 'WalkerContradicted' in c[7].split(';')),
             'pass_snv_known_excluded': known_excluded(snv_meta),
             'pass_snv_flag_excluded': known_excluded(snv_meta, 'PTATO_FailFlagExcluded'),
             'pass_indel': len(indel), 'pass_indel_known_excluded': known_excluded(indel_meta),
             'pass_indel_flag_excluded': known_excluded(indel_meta, 'PTATO_FailFlagExcluded')}
        for k in totals:
            totals[k] += r[k]
        rows.append(r)
    with open(a.out, 'w') as out:
        out.write('\t'.join(cols) + '\n')
        for r in rows:
            out.write('\t'.join(str(r[c]) for c in cols) + '\n')
        total = dict(totals, cell='TOTAL', cutoff='', cutoff_walker='', cutoff_cossim='', cutoff_used='')
        out.write('\t'.join(str(total[c]) for c in cols) + '\n')


if __name__ == '__main__':
    main()
