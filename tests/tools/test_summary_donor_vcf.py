#!/usr/bin/env python3
"""Synthetic test of bin/ptato_summary.py and bin/ptato_donor_vcf.py (Dioscuri fields, 2026-12-02):
    python3 tests/tools/test_summary_donor_vcf.py
Two cells; per cell a SMuRF VCF, scored and filtered SNV / indel VCFs, a Dioscuri VCF and a cutoff file, as the R
filters write them (##PTATO_Dioscuri* header lines, INFO/PASS_BASIS). Standard library only."""
import os
import subprocess
import sys
import tempfile

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'bin')
HEAD = ['##fileformat=VCFv4.2', '##contig=<ID=chr1>']


def vcf(path, records, meta=(), samples=('CELL',), fmt='GT'):
    with open(path, 'w') as out:
        out.write('\n'.join(HEAD + list(meta)) + '\n')
        out.write('\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT'] + list(samples)) + '\n')
        for pos, ref, alt, info, values in records:
            out.write('\t'.join(['chr1', str(pos), '.', ref, alt, '.', 'PASS', info, fmt] + list(values)) + '\n')
    return path


def filtered_meta(rescued, removed, cnv, purity):
    return ['##PTATO_DioscuriOverride=on', '##PTATO_DioscuriRescued="%d (x)"' % rescued,
            '##PTATO_DioscuriRemoved="%d (x)"' % removed, '##PTATO_DioscuriCNV="%d (x)"' % cnv,
            '##PTATO_DioscuriPurity="%s"' % purity, '##PTATO_KnownVariantExcluded="0 (x)"',
            '##PTATO_FailFlagExcluded="0 (x)"', '##PTAprobCutoff="0.4 (0.38 - 0.42)"']


def main():
    d = tempfile.mkdtemp(prefix='ptato_pytest')
    os.chdir(d)
    cells = {}
    for cell, purity, warn in (('A', '0.01', ''), ('B', '0.05', ' WARNING admixture >= 0.03: x')):
        smurf = vcf('%s.smurf.vcf' % cell, [(100, 'C', 'T', '.', ['0/1']), (200, 'C', 'T', '.', ['0/1']),
                                           (300, 'AT', 'A', '.', ['0/1'])])
        snv_scored = vcf('%s.snvs.ptato.vcf' % cell, [(100, 'C', 'T', '.', ['0/1:0.9,0.9,0.9']),
                                                     (200, 'C', 'T', '.', ['0/1:0.1,0.1,0.1'])], fmt='GT:PTAprob')
        snv_pass = vcf('%s.snvs.filtered.vcf' % cell,
                       [(100, 'C', 'T', 'DIOSCURI_CLASS=supported;PASS_BASIS=Dioscuri', ['0/1:0.9,0.9,0.9'])],
                       meta=filtered_meta(1, 1, 0, purity + warn), fmt='GT:PTAprob')
        indel_scored = vcf('%s.indels.ptato.vcf' % cell, [(300, 'AT', 'A', '.', ['0/1:0,0,0'])], fmt='GT:PTAprob')
        indel_pass = vcf('%s.indels.filtered.vcf' % cell, [(300, 'AT', 'A', 'PASS_BASIS=PTAprob', ['0/1:0,0,0'])],
                         meta=filtered_meta(0, 0, 0, purity + warn), fmt='GT:PTAprob')
        # the Dioscuri VCF keeps its input's samples: the normal first, the cell second (DS in the cell only)
        dio = vcf('%s.dioscuri.vcf' % cell,
                  [(100, 'C', 'T', '.', ['0/0', '0/1:25:0.01:supported:.']),
                   (200, 'C', 'T', '.', ['0/0', '0/1:0.2:0.95:contradicted:CN3'])],
                  meta=['##dioscuriArtefactModel=<Sample=NORMAL,Type=SNV,Status="x",Candidates=0>',
                        '##dioscuriArtefactModel=<Sample=%s,Type=SNV,Status="fitted",Candidates=9,Purity=%s,'
                        'MaxFDR=0.1>' % (cell, purity)],
                  samples=('NORMAL', cell), fmt='GT:DS:DSP:DSC:DSR')
        cut = '%s.cutoff.txt' % cell
        with open(cut, 'w') as fh:
            fh.write('0.4 0.38 0.42')
        cells['RUN_' + cell] = (smurf, snv_scored, snv_pass, indel_scored, indel_pass, dio, cut)
    ids = sorted(cells)
    col = lambda i: ','.join(cells[c][i] for c in ids)

    subprocess.run([sys.executable, os.path.join(BIN, 'ptato_summary.py'), '--run', 'RUN', '--samples', ','.join(ids),
                    '--smurf', col(0), '--snv', col(2), '--cutoff', col(6), '--indel', col(4), '--out', 'summary.tsv'],
                   check=True)
    rows = [line.rstrip('\n').split('\t') for line in open('summary.tsv')]
    hdr = rows[0]
    get = lambda r, k: r[hdr.index(k)]
    a, b, tot = rows[1], rows[2], rows[3]
    assert 'cutoff_dioscuri' in hdr and not any('walker' in h for h in hdr), hdr
    assert get(a, 'pass_snv') == '1' and get(a, 'pass_snv_dioscuri') == '1' and get(a, 'pass_snv_ptaprob') == '0'
    assert get(a, 'pass_snv_rescued') == '1' and get(a, 'dioscuri_removed_snv') == '1'
    assert get(a, 'pass_indel_ptaprob') == '1'
    assert get(a, 'dioscuri_purity') == '0.01' and get(a, 'purity_warning') == 'no'
    assert get(b, 'dioscuri_purity') == '0.05' and get(b, 'purity_warning') == 'yes'
    assert get(tot, 'cell') == 'TOTAL' and get(tot, 'pass_snv_rescued') == '2' and get(tot, 'purity_warning') == '1'

    subprocess.run([sys.executable, os.path.join(BIN, 'ptato_donor_vcf.py'), '--run', 'RUN', '--samples', ','.join(ids),
                    '--snv-scored', col(1), '--snv-pass', col(2), '--indel-scored', col(3), '--indel-pass', col(4),
                    '--dioscuri', col(5), '--cutoff', col(6), '--out', 'donor.vcf'], check=True)
    lines = open('donor.vcf').read().splitlines()
    assert any(x.startswith('##FORMAT=<ID=DSC,') for x in lines) and not any('ID=WS,' in x for x in lines)
    assert '##PTATO_dioscuri=<ID=A,Purity=0.01,PurityWarning=no>' in lines
    assert '##PTATO_dioscuri=<ID=B,Purity=0.05,PurityWarning=yes>' in lines
    assert '##PTATO_cutoff=<ID=A,Cutoff=0.4,Dioscuri=0.38,Cossim=0.42>' in lines
    recs = {int(x.split('\t')[1]): x.split('\t') for x in lines if not x.startswith('#')}
    assert recs[100][8] == 'GT:PTA:PTP:DS:DSP:DSC:DSR'
    assert recs[100][9] == '0/1:0.9:1:25:0.01:supported:.', recs[100][9]
    assert recs[200][9] == '0/1:0.1:0:0.2:0.95:contradicted:CN3', recs[200][9]
    assert recs[300][9] == '0/1:0:1:.:.:.:.', recs[300][9]
    print('ptato_summary.py + ptato_donor_vcf.py: all checks passed')


if __name__ == '__main__':
    main()
