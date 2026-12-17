#!/usr/bin/env python3
"""
ptato_summary.py - one table per batch: per cell the SMuRF calls, the PTATO cutoff, the PASS calls and what Dioscuri
(linked reads) decided (phase B3; Dioscuri columns 2026-12-02).

    ptato_summary.py --run <run_id> --samples s1,s2 --smurf a,b --snv a,b --cutoff a,b --indel a,b --out <file>

Comma-separated, in the same cell order: sample ids, SMuRF per-cell VCFs, PTATO filtered SNV VCFs,
ptaprobcutoff.txt files, PTATO filtered indel VCFs. Standard library only.

Columns (per cell; the Dioscuri counts come from the ##PTATO_Dioscuri* header lines of the filtered VCFs):
  cutoff, cutoff_dioscuri, cutoff_cossim   ptaprobcutoff.txt: final PTAprob cutoff, its linked-read and cosine halves
  cutoff_used                              cutoff applied (0.5 when no cutoff could be computed)
  pass_snv / pass_indel                    PASS calls
  pass_*_dioscuri                          ... decided by Dioscuri (class supported; INFO/PASS_BASIS = Dioscuri)
  pass_*_ptaprob                           ... decided by PTAprob (no linked-read evidence, intermediate, CN region)
  pass_*_rescued                           ... of those by Dioscuri: PTAprob alone would have failed them
  dioscuri_removed_*                       Dioscuri contradicted: not PASS, although PTAprob alone would have passed them
  dioscuri_cnv_*                           scored calls in copy-number / LOH regions (PTAprob decides there)
  pass_*_known_excluded / _flag_excluded   known population variants / fail flags that would otherwise pass
  dioscuri_purity, purity_warning          the cell's admixture estimate (Dioscuri) and the warning (>= dioscuri_purity_warn)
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


def count_meta(meta, key):
    """first number of a ##<key>= line, None if absent"""
    for m in meta:
        if m.startswith('##%s=' % key):
            try:
                return int(m.split('=', 1)[1].strip('"').split()[0])
            except ValueError:
                return None
    return None


def purity(meta):
    """(purity, 'yes' / 'no' / 'NA') from ##PTATO_DioscuriPurity"""
    for m in meta:
        if m.startswith('##PTATO_DioscuriPurity='):
            v = m.split('=', 1)[1].strip('"')
            return v.split()[0], 'yes' if 'WARNING' in v else 'no'
    return 'NA', 'NA'


def basis(cols):
    for x in cols[7].split(';'):
        if x.startswith('PASS_BASIS='):
            return x.split('=', 1)[1]
    return None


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
    counted = ['smurf_snv', 'smurf_indel',
               'pass_snv', 'pass_snv_dioscuri', 'pass_snv_ptaprob', 'pass_snv_rescued', 'dioscuri_removed_snv',
               'dioscuri_cnv_snv', 'pass_snv_known_excluded', 'pass_snv_flag_excluded',
               'pass_indel', 'pass_indel_dioscuri', 'pass_indel_ptaprob', 'pass_indel_rescued', 'dioscuri_removed_indel',
               'dioscuri_cnv_indel', 'pass_indel_known_excluded', 'pass_indel_flag_excluded']
    cols = ['cell', 'smurf_snv', 'smurf_indel', 'cutoff', 'cutoff_dioscuri', 'cutoff_cossim', 'cutoff_used'] + \
        counted[2:] + ['dioscuri_purity', 'purity_warning']
    rows, totals = [], dict.fromkeys(counted, 0)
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
        pur, warn = purity(snv_meta)
        r = {'cell': cell,
             'smurf_snv': sum(1 for c in smurf if is_snv(c)), 'smurf_indel': sum(1 for c in smurf if not is_snv(c)),
             'cutoff': parts[0], 'cutoff_dioscuri': parts[1], 'cutoff_cossim': parts[2], 'cutoff_used': used,
             'dioscuri_purity': pur, 'purity_warning': warn}
        for kind, meta, recs in (('snv', snv_meta, snv), ('indel', indel_meta, indel)):
            r['pass_%s' % kind] = len(recs)
            r['pass_%s_dioscuri' % kind] = sum(1 for c in recs if basis(c) == 'Dioscuri')
            r['pass_%s_ptaprob' % kind] = sum(1 for c in recs if basis(c) == 'PTAprob')
            r['pass_%s_rescued' % kind] = count_meta(meta, 'PTATO_DioscuriRescued')
            r['dioscuri_removed_%s' % kind] = count_meta(meta, 'PTATO_DioscuriRemoved')
            r['dioscuri_cnv_%s' % kind] = count_meta(meta, 'PTATO_DioscuriCNV')
            r['pass_%s_known_excluded' % kind] = known_excluded(meta)
            r['pass_%s_flag_excluded' % kind] = known_excluded(meta, 'PTATO_FailFlagExcluded')
            for k in ('pass_%s_rescued', 'dioscuri_removed_%s', 'dioscuri_cnv_%s'):
                if r[k % kind] is None and not recs:      # header-only VCF of a cell without calls
                    r[k % kind] = 0
        if warn == 'yes':
            print('ptato_summary.py: WARNING %s: admixture (Dioscuri purity) %s - see the Dioscuri QC report' % (cell, pur))
        for k in totals:
            if r[k] is None:             # filtered VCF from before Dioscuri: no count
                r[k] = 'NA'
            else:
                totals[k] += r[k]
        rows.append(r)
    with open(a.out, 'w') as out:
        out.write('\t'.join(cols) + '\n')
        for r in rows:
            out.write('\t'.join(str(r[c]) for c in cols) + '\n')
        total = dict(totals, cell='TOTAL', cutoff='', cutoff_dioscuri='', cutoff_cossim='', cutoff_used='',
                     dioscuri_purity='', purity_warning=sum(1 for r in rows if r['purity_warning'] == 'yes'))
        out.write('\t'.join(str(total[c]) for c in cols) + '\n')


if __name__ == '__main__':
    main()
