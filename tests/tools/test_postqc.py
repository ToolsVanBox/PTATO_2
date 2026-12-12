#!/usr/bin/env python3
"""bin/ptato_postqc.py on synthetic data: germline recovery, counts in the text table, and a report that renders.
Run: python3 tests/tools/test_postqc.py"""
import csv
import gzip
import os
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def vcf(path, samples, records):
    op = gzip.open if path.endswith('.gz') else open
    with op(path, 'wt') as f:
        f.write('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n' % '\t'.join(samples))
        for r in records:
            f.write('\t'.join(map(str, r)) + '\n')


def candidate(pos, status, p, cls='.', extra=''):
    info = 'PTATO_STATUS=%s;PTATO_PTAPROB=%s;PTATO_PASS_PTAPROB=%d;DIOSCURI_CLASS=%s;PTATO_CONTEXT=A[C>T]G%s' % (
        status, p, p <= 0.5, cls, extra)
    return ['chr1', pos, '.', 'C', 'T', 50, 'PASS', info, 'GT:AD:DP', '0/1:6,6:12']


def related_check():
    """Two related cells and one unrelated: grouping, shared / private counting, artefact share."""
    import importlib.util
    spec = importlib.util.spec_from_file_location('pq', os.path.join(ROOT, 'bin', 'ptato_postqc.py'))
    pq = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pq)
    os.mkdir('rel')
    ct, tg = 'A[C>T]A', 'A[T>G]A'

    def call(pos, context, status='PASS'):
        r = candidate(pos, status, 0.2)
        r[7] = r[7].replace('A[C>T]G', context)
        return r
    clone = [call(1000 + i, tg) for i in range(150)]
    cells = {'R1': clone + [call(5000 + i, ct) for i in range(120)] + [call(9000, ct)],
             'R2': clone + [call(6000 + i, ct) for i in range(130)] + [call(9000, ct, 'PTAprob_above_cutoff')],
             'U': [call(7000 + i, ct) for i in range(200)] + clone[:3]}
    for name, calls in cells.items():
        vcf('rel/%s.snvs.ptato.annotated.vcf' % name, [name], calls)
    with open('sig.tsv', 'w') as f:
        f.write('channel\tPTA_x\tSBSa\tPTA_y\tART2\n')
        for t in pq.SBS96:
            f.write('%s\t%d\t%d\t%d\t%d\n' % (t, t == ct, t == tg, t == ct, t == tg))
    loaded = pq.load_cells('rel')
    th = pq.read_thresholds(os.path.join(ROOT, 'assets', 'thresholds.ini'))
    groups, share, count = pq.relatedness(loaded, th)
    assert groups == [['R1', 'R2']], groups
    shared, private = pq.shared_private(loaded, groups[0])
    # 9000 PASSes in R1 only but is a candidate in R2: neither shared nor private. The 3 calls also in U stay shared.
    assert (len(shared), len(private)) == (150, 250), (len(shared), len(private))
    subprocess.run([sys.executable, '-B', os.path.join(ROOT, 'bin', 'ptato_postqc.py'), '--dir', 'rel', '--run', 'R', '--out',
                    'R.post', '--signatures', 'sig.tsv', '--signature-names', 'PTA_x,SBSa'], check=True)
    with open('R.post.txt') as f:
        rows = {r['cell']: r for r in csv.DictReader(f, delimiter='\t')}
    r1, u = rows['R1'], rows['U']
    assert r1['related_group'] == '1' and float(r1['artefact_share_shared']) < 0.01 and float(r1['artefact_share_private']) > 0.99, r1
    assert u['related_group'] == '' and u['artefact_share_private'] == 'nan' and float(u['artefact_share_all']) > 0.9, u
    assert not [k for k in r1 if k.startswith('artefact_share_all_with_')], r1
    # an extra candidate artefact signature (ART2 = the T>G of the clone): reported with it added, main shares unchanged
    subprocess.run([sys.executable, '-B', os.path.join(ROOT, 'bin', 'ptato_postqc.py'), '--dir', 'rel', '--run', 'R', '--out',
                    'R.extra', '--signatures', 'sig.tsv', '--signature-names', 'PTA_x', '--extra-artefacts', 'ART2,NOPE'],
                   check=True)
    with open('R.extra.txt') as f:
        extra = {r['cell']: r for r in csv.DictReader(f, delimiter='\t')}
    assert float(extra['R1']['artefact_share_all_with_ART2']) > 0.99, extra['R1']
    assert 'artefact_share_all_with_NOPE' not in extra['R1'], extra['R1']


def rescue_check():
    """Clonal rescue: flagged records are counted, records added for non-candidates stay out of the candidate counts."""
    os.mkdir('cr')
    with open('cr/C.snvs.ptato.annotated.vcf', 'w') as f:
        f.write('##fileformat=VCFv4.2\n##PTATO_ClonalRescue="x"\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tC\n')
        for r in (candidate(1, 'PASS', 0.2), candidate(2, 'PTAprob_above_cutoff', 0.9, extra=';PTATO_CLONAL_RESCUE'),
                  candidate(3, 'Not_a_candidate_LowGQ', '.', extra=';PTATO_CLONAL_RESCUE') if False else
                  ['chr1', 3, '.', 'C', 'T', 50, 'PASS', 'PTATO_STATUS=Not_a_candidate_LowGQ;PTATO_CLONAL_RESCUE', 'GT:AD:DP', '0/1:6,2:8']):
            f.write('\t'.join(map(str, r)) + '\n')
    subprocess.run([sys.executable, '-B', os.path.join(ROOT, 'bin', 'ptato_postqc.py'), '--dir', 'cr', '--run', 'C', '--out', 'C.post'],
                   check=True)
    with open('C.post.txt') as f:
        row = next(csv.DictReader(f, delimiter='\t'))
    assert (row['clonal_rescue'], row['snv_candidates'], row['snv_pass']) == ('2', '2', '1'), row


def suffix_check():
    """A cell's files are matched on the exact stem: cell B does not get the files of cell A_B (one name ends in
    "_<other name>"), in the work folder (<sample>.x, CNV bins <cell>.x) and in published folders (<run>.<cell>.x)."""
    import importlib.util
    spec = importlib.util.spec_from_file_location('pq', os.path.join(ROOT, 'bin', 'ptato_postqc.py'))
    pq = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pq)
    files = ['w/RUN_A_B.ptaprobcutoff.txt', 'w/RUN_B.ptaprobcutoff.txt', 'w/A_B.cnv.bins.tsv', 'w/B.cnv.bins.tsv',
             'p/A_B/RUN.A_B.indels.ptato.vcf.gz', 'p/B/RUN.B.indels.ptato.vcf.gz', 'w/RUN_B.ptatocosine.tsv.bak']
    assert pq.find(files, 'RUN_B', 'ptaprobcutoff.txt', 'RUN') == 'w/RUN_B.ptaprobcutoff.txt'
    assert pq.find(files, 'RUN_A_B', 'ptaprobcutoff.txt', 'RUN') == 'w/RUN_A_B.ptaprobcutoff.txt'
    assert pq.find(files, 'RUN_B', 'cnv.bins.tsv', 'RUN') == 'w/B.cnv.bins.tsv'
    assert pq.find_re(files, 'RUN_B', r'indels\.ptato(\.annotated)?\.vcf(\.gz)?', 'RUN') == 'p/B/RUN.B.indels.ptato.vcf.gz'
    assert pq.find(files, 'RUN_B', 'ptatocosine.tsv', 'RUN') is None
    assert pq.find(files, 'B', 'cnv.bins.tsv') == 'w/B.cnv.bins.tsv'


def main():
    with tempfile.TemporaryDirectory() as tmp:
        os.chdir(tmp)
        os.mkdir('in')
        for cell in ('CELL_1', 'CELL_10'):                       # one name is the start of the other
            vcf('in/%s.snvs.ptato.annotated.vcf.gz' % cell, [cell],
                [candidate(100, 'PASS', 0.2, 'supported'), candidate(200, 'PASS', 0.7, 'supported'),
                 candidate(300, 'Dioscuri_contradicted', 0.2, 'contradicted'),
                 candidate(400, 'PTAprob_above_cutoff', 0.9, extra=';STRATIFICATION=GIAB_segdups'),
                 candidate(500, 'Known_variant', 0.1, extra=';GNOMAD_COMMON=1')])
            with open('in/%s.ptaprobcutoff.txt' % cell, 'w') as f:
                f.write('0.5 0.5 NA\n' if cell == 'CELL_1' else '0.4 NA 0.4\n')
        het = '0/1:10,10:20:99'
        records = [
            # recovered by CELL_1 only; common
            ['chr1', 1000, '.', 'C', 'T', 50, 'PASS', 'GNOMAD_COMMON=1', 'GT:AD:DP:GQ', het, '0/1:5,5:10:99', '0/0:10,0:10:99'],
            # covered by both, recovered by both
            ['chr1', 2000, '.', 'C', 'T', 50, 'PASS', '.', 'GT:AD:DP:GQ', het, het, het],
            # not covered in CELL_10
            ['chr1', 3000, '.', 'C', 'T', 50, 'PASS', '.', 'GT:AD:DP:GQ', het, het, './.:1,0:1:3'],
            # inside a copy-number region of CELL_1 (left out there only)
            ['chr1', 4000, '.', 'C', 'T', 50, 'PASS', '.', 'GT:AD:DP:GQ', het, '0/0:10,0:10:99', het],
            # not heterozygous in the normal / low VAF in the normal / indel / chrX: not used
            ['chr1', 5000, '.', 'C', 'T', 50, 'PASS', '.', 'GT:AD:DP:GQ', '0/0:20,0:20:99', het, het],
            ['chr1', 6000, '.', 'C', 'T', 50, 'PASS', '.', 'GT:AD:DP:GQ', '0/1:18,2:20:99', het, het],
            ['chr1', 7000, '.', 'CA', 'C', 50, 'PASS', '.', 'GT:AD:DP:GQ', het, het, het],
            ['chrX', 8000, '.', 'C', 'T', 50, 'PASS', '.', 'GT:AD:DP:GQ', het, het, het]]
        vcf('germ.vcf.gz', ['BULK', 'CELL_1', 'CELL_10'], records)
        with open('regions.tsv', 'w') as f:
            f.write('sample\tchrom\tstart\tend\nCELL_1\t1\t3500\t4500\n')
        subprocess.run([sys.executable, '-B', os.path.join(ROOT, 'bin', 'ptato_postqc.py'), '--dir', 'in', '--run', 'T',
                        '--out', 'T.post', '--germline-vcf', 'germ.vcf.gz', '--normal-sample', 'BULK',
                        '--cnv-regions', 'regions.tsv', '--thresholds', os.path.join(ROOT, 'assets', 'thresholds.ini')], check=True)
        with open('T.post.txt') as f:
            rows = {r['cell']: r for r in csv.DictReader(f, delimiter='\t')}
        a, b = rows['CELL_1'], rows['CELL_10']
        assert (a['snv_pass'], a['dioscuri_rescued'], a['dioscuri_removed'], a['known_variant_would_pass']) == ('2', '1', '1', '1'), a
        assert (a['cutoff'], b['cutoff']) == ('0.5', '0.4'), 'files of the two cells mixed up'
        assert a['germline_het_sites'] == '3' and float(a['germline_het_recovered_percent']) == 100, a
        assert b['germline_het_sites'] == '4' and float(b['germline_het_recovered_percent']) == 50, b
        assert float(b['germline_het_covered_percent']) == 75 and a['gnomad_het_sites'] == '1', (a, b)
        assert a['clonal_rescue'] == 'nan' and a['germline_indel_het_sites'] == '1', a
        assert os.path.getsize('T.post.pdf') > 10000
        assert a['related_group'] == '' and b['related_group'] == '', 'two shared calls are below the minimum'
        related_check()
        rescue_check()
        suffix_check()
        print('ptato_postqc.py: all checks passed')


if __name__ == '__main__':
    main()
