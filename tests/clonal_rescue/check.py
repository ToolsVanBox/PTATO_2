#!/usr/bin/env python3
"""Synthetic test of bin/ptato_clonal_rescue.py: python3 tests/clonal_rescue/check.py (standard library only)."""
import gzip
import os
import subprocess
import sys
import tempfile

root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
HEAD = '##fileformat=VCFv4.2\n##contig=<ID=1>\n##contig=<ID=2>\n'
COLS = '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'
CELLS = ['c1', 'c2', 'c3', 'c4', 'c5', 'c6', 'c7']
# site -> per cell (status or None = no candidate, variant reads, FT)
SITES = {
    ('1', 100): {'c1': ('PASS', 5, 'PASS'), 'c2': ('PASS', 5, 'PASS'), 'c3': ('PTAprob_above_cutoff', 2, 'PASS'),
                 'c4': (None, 3, 'LowGQ'), 'c5': ('Dioscuri_contradicted', 4, 'PASS'), 'c6': (None, 1, 'LowCov'),
                 'c7': (None, 4, 'PASS')},
    ('1', 200): {'c1': ('PASS', 5, 'PASS'), 'c3': (None, 4, 'LowGQ')},                       # one anchor only
    ('2', 50): {'c1': ('PASS', 5, 'PASS'), 'c2': ('PASS', 5, 'PASS'), 'c3': (None, 4, 'LowCov'),
                'c4': (None, 4, 'LowAltReads'), 'c6': ('PASS', 3, 'PASS')},
}


def main():
    with tempfile.TemporaryDirectory() as d:
        for cell in CELLS:
            with open(os.path.join(d, 'x_%s.snvs.ptato.annotated.vcf' % cell), 'w') as out:
                out.write(HEAD + COLS + cell + '\n')
                for (chrom, pos), calls in SITES.items():
                    status, reads, ft = calls.get(cell, (None, 0, 'PASS'))
                    if status:
                        out.write('%s\t%d\t.\tC\tT\t100\tPASS\tPTATO_STATUS=%s;PTATO_CONTEXT=A[C>T]G\tAD:FT\t9,%d:%s\n'
                                  % (chrom, pos, status, reads, ft))
        with gzip.open(os.path.join(d, 's.vcf.gz'), 'wt') as out:
            out.write(HEAD + COLS + '\t'.join(['normal'] + CELLS) + '\n')
            for (chrom, pos), calls in SITES.items():
                vals = ['9,0:PASS'] + ['9,%d:%s' % (calls.get(c, (None, 0, 'PASS'))[1], calls.get(c, (None, 0, 'PASS'))[2])
                                       for c in CELLS]
                out.write('%s\t%d\t.\tC\tT\t100\tPASS\tDP=9\tAD:FT\t%s\n' % (chrom, pos, '\t'.join(vals)))
        vcfs = ','.join(os.path.join(d, 'x_%s.snvs.ptato.annotated.vcf' % c) for c in CELLS)
        subprocess.run([sys.executable, os.path.join(root, 'bin', 'ptato_clonal_rescue.py'), '--smurf', d + '/s.vcf.gz',
                        '--vcfs', vcfs, '--out-dir', d + '/rescued', '--summary', d + '/sum.tsv'], check=True)
        got = {}
        for cell in CELLS:
            lines = open(os.path.join(d, 'rescued', 'x_%s.snvs.ptato.annotated.vcf' % cell)).read().splitlines()
            body = [l.split('\t') for l in lines if not l.startswith('#')]
            assert body == sorted(body, key=lambda r: (r[0], int(r[1]))), 'records not sorted: ' + cell
            assert all(len(r) == 10 for r in body)
            for r in body:
                if 'PTATO_CLONAL_RESCUE' in r[7]:
                    info = dict(i.partition('=')[::2] for i in r[7].split(';'))
                    got[cell, r[0], int(r[1])] = (info['PTATO_STATUS'], info['PTATO_RESCUE_ANCHORS'])
        want = {('c3', '1', 100): ('PTAprob_above_cutoff', '2'), ('c4', '1', 100): ('Not_a_candidate_LowGQ', '2'),
                ('c3', '2', 50): ('Not_a_candidate_LowCov', '3')}
        assert got == want, got
        summary = [l.split('\t') for l in open(d + '/sum.tsv').read().splitlines()[1:]]
        assert [r[0] for r in summary] == CELLS and sum(int(r[4]) for r in summary) == 3
    print('OK: clonal rescue (anchors, cell filters, vetoes, added records, order, summary)')


if __name__ == '__main__':
    main()
