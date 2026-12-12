#!/usr/bin/env python3
"""Synthetic tests of bin/ptato_cnv.py (no real data). Needs numpy.

    python3 tests/tools/test_cnv_caller.py
"""
import csv
import gzip
import os
import subprocess
import sys
import tempfile
import unittest

import numpy as np

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'bin', 'ptato_cnv.py')
LENGTH = 60_000_000          # two chromosomes of 60 Mb, centromere at 28-32 Mb
CHROMS = ['1', '2']


def simulate(folder, events, noise=0.2, balanced_dev=0.13, prefix='', scale=1.0, seed=1, phased=False,
             switch_every=0, gain_depth=3.0):
    """events: [(chrom, start, end, copy number, loh)]. Writes depth (v1 format), BAF sites (counts) and centromeres."""
    rng = np.random.default_rng(seed)
    depth, sites, cen = (os.path.join(folder, n) for n in ('depth.txt', 'sites.tsv', 'cen.txt'))

    def state(chrom, pos):
        cn, loh = np.full(len(pos), 2.0), np.zeros(len(pos), bool)
        for c, s, e, k, h in events:
            if c == chrom:
                inside = (pos >= s) & (pos <= e)
                cn[inside], loh[inside] = k, h
        return cn, loh

    with open(depth, 'w') as fd, open(sites, 'w') as fs:
        fd.write('chromosome\tposition\tfilteredReadCount\tFILTER\n')
        fs.write('chromosome\tposition\tnormal_ref\tnormal_alt\tcell_ref\tcell_alt%s\n' % ('\talt_hap' if phased else ''))
        for c in CHROMS:
            pos = np.arange(1, LENGTH, 1000)
            cn, _ = state(c, pos)
            cn = np.where(cn == 3, gain_depth, cn)
            wave = np.repeat(rng.normal(0, noise, LENGTH // 100000 + 1), 100)[:len(pos)]   # noise shared within 100 kb
            value = np.clip(cn * scale + wave + rng.normal(0, 0.4, len(pos)), 0, None) / 2
            for p, v in zip(pos, value):
                fd.write('%s%s\t%d\t%.4f\tPASS\n' % (prefix, c, p, v))
            spos = np.sort(rng.choice(LENGTH, LENGTH // 2000, replace=False)) + 1
            cn, loh = state(c, spos)
            switched = False
            for p, k, h in zip(spos, cn, loh):
                n = int(rng.integers(15, 40))
                on_first = rng.random() < 0.5             # the alternative allele is on haplotype A (gained / retained)
                if h:
                    alt = n if on_first else 0
                else:
                    mean = (2 / 3 if on_first else 1 / 3) if k == 3 else 0.5
                    dev = rng.normal(0, balanced_dev * 1.45)               # median |dev| close to balanced_dev
                    alt = int(round(n * np.clip(mean + dev, 0, 1)))
                column = ''
                if phased:                                # what a phaser reports; its orientation flips at switch errors
                    if switch_every and rng.random() < 2000 / switch_every:
                        switched = not switched
                    column = '\t%d' % (1 if on_first != switched else 2)
                fs.write('%s%s\t%d\t15\t15\t%d\t%d%s\n' % (prefix, c, p, n - alt, alt, column))
    with open(cen, 'w') as f:
        for c in CHROMS:
            f.write('0\tchr%s\t28000000\t32000000\tx\n' % c)
    return depth, sites, cen


def run(folder, depth, sites, cen, extra=()):
    out = os.path.join(folder, 'cell')
    cmd = [sys.executable, SCRIPT, '--sample', 'CELL', '--out', out, '--depth', depth, '--baf-sites', sites,
           '--centromeres', cen, '--no-plot', *extra]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode:
        raise AssertionError(p.stderr)
    return read(out + '.cnv.tsv'), read(out + '.cnv.qc.tsv')[0]


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter='\t'))


def covered(table, chrom, start, end, event=None):
    """Share of start-end covered by calls (of one event, or any)."""
    return sum(max(0, min(int(r['end']), end) - max(int(r['start']), start)) for r in table
               if r['chrom'] == chrom and (event is None or r['event'] == event)) / (end - start)


def mb(table):
    return sum(int(r['end']) - int(r['start']) + 1 for r in table) / 1e6


class CnvCallerTest(unittest.TestCase):
    def call(self, events, extra=(), **kw):
        with tempfile.TemporaryDirectory() as d:
            return run(d, *simulate(d, events, **kw), extra=extra)

    def test_diploid_gives_nothing(self):
        table, qc = self.call([])
        self.assertEqual(qc['status'], 'PASS')
        self.assertEqual(mb(table), 0)

    def test_cnloh_without_any_deletion_is_found(self):
        table, _ = self.call([('1', 33_000_001, 55_000_000, 2, True)])
        self.assertGreater(covered(table, '1', 33_000_001, 55_000_000, 'cnLOH'), 0.97)
        self.assertLess(mb(table), 23)

    def test_small_deletion_inside_cnloh_does_not_remove_it(self):
        table, _ = self.call([('1', 33_000_001, 55_000_000, 2, True), ('1', 42_000_001, 45_000_000, 1, True)])
        self.assertGreater(covered(table, '1', 33_000_001, 55_000_000), 0.97)
        self.assertGreater(covered(table, '1', 42_000_001, 45_000_000, 'loss'), 0.9)
        self.assertGreater(covered(table, '1', 33_000_001, 42_000_000, 'cnLOH'), 0.95)

    def test_loss_and_gain(self):
        table, _ = self.call([('1', 5_000_001, 20_000_000, 1, True), ('2', 35_000_001, 55_000_000, 3, False)])
        self.assertGreater(covered(table, '1', 5_000_001, 20_000_000, 'loss'), 0.97)
        self.assertGreater(covered(table, '2', 35_000_001, 55_000_000, 'gain'), 0.9)
        loss = [r for r in table if r['event'] == 'loss'][0]
        self.assertEqual((loss['copy_number'], loss['loh']), ('1', 'yes'))

    def test_low_depth_without_allele_loss_is_not_called(self):
        table, qc = self.call([('1', 5_000_001, 20_000_000, 1, False)])
        self.assertEqual(mb(table), 0)
        self.assertGreater(float(qc['frac_low_depth_unconfirmed']), 0.05)

    def test_depth_is_recentred_on_balanced_bins(self):
        table, qc = self.call([('1', 33_000_001, 55_000_000, 2, True)], scale=1.25)
        self.assertAlmostEqual(float(qc['depth_rescale']), 1.25, delta=0.03)
        self.assertGreater(covered(table, '1', 33_000_001, 55_000_000, 'cnLOH'), 0.97)

    def test_bins_keep_raw_baf_values_for_the_plots(self):
        with tempfile.TemporaryDirectory() as d:
            run(d, *simulate(d, [('1', 33_000_001, 55_000_000, 2, True)]))
            bins = read(os.path.join(d, 'cell.cnv.bins.tsv'))
        values = {True: [], False: []}
        for r in bins:
            if r['chrom'] == '1' and r['baf_values'] != 'NA':
                v = [float(x) for x in r['baf_values'].split(',')]
                self.assertLessEqual(len(v), 8)
                values[33_000_001 <= int(r['start']) and int(r['end']) <= 55_000_000] += v
        self.assertTrue(all(v in (0.0, 1.0) for v in values[True]))                 # LOH: both bands, not folded
        self.assertEqual(set(values[True]), {0.0, 1.0})
        self.assertAlmostEqual(float(np.median(values[False])), 0.5, delta=0.05)    # balanced: around a half

    def test_phasing_confirms_a_gain_that_depth_alone_misses(self):
        events = [('2', 35_000_001, 55_000_000, 3, False)]
        kw = dict(events=events, phased=True, switch_every=1_000_000, gain_depth=2.45, noise=0.25)
        without, _ = self.call(extra=('--phase-weight', '0', '--phase-loh-weight', '0'), **kw)
        with_phase, qc = self.call(**kw)
        self.assertLess(covered(without, '2', 35_000_001, 55_000_000, 'gain'), 0.5)
        self.assertGreater(covered(with_phase, '2', 35_000_001, 55_000_000, 'gain'), 0.9)
        self.assertLess(mb(with_phase), 23)
        self.assertAlmostEqual(float(qc['phased_gain']), 0.16, delta=0.001)
        self.assertLess(float(qc['phased_balanced']), 0.08)

    def test_phasing_rejects_a_depth_wave_without_allele_imbalance(self):
        kw = dict(events=[('2', 35_000_001, 55_000_000, 3, False)], gain_depth=3.0)
        # the same depth step, but both alleles equally present
        with tempfile.TemporaryDirectory() as d:
            depth, _, cen = simulate(d, **kw)
            os.mkdir(os.path.join(d, 'flat'))
            _, sites, _ = simulate(os.path.join(d, 'flat'), [], phased=True)
            table, _ = run(d, depth, sites, cen)
            plain, _ = run(d, depth, sites, cen, extra=('--phase-weight', '0'))
        self.assertGreater(covered(plain, '2', 35_000_001, 55_000_000, 'gain'), 0.9)
        self.assertLess(covered(table, '2', 35_000_001, 55_000_000, 'gain'), 0.1)

    def test_phased_loh_with_switch_errors(self):
        events = [('1', 33_000_001, 55_000_000, 2, True)]
        kw = dict(events=events, balanced_dev=0.2, phased=True, switch_every=1_000_000)
        table, qc = self.call(**kw)
        self.assertGreater(covered(table, '1', 33_000_001, 55_000_000, 'cnLOH'), 0.97)
        self.assertLess(mb(table), 23)
        self.assertGreater(int(qc['phased_bins']), 800)
        self.assertLess(float(qc['phased_balanced']), float(qc['baf_balanced']) / 3)

    def test_vcf_input_takes_phase_from_the_normal(self):
        events = [('1', 33_000_001, 55_000_000, 2, True)]
        with tempfile.TemporaryDirectory() as d:
            depth, sites, cen = simulate(d, events, phased=True)
            germline, phased = os.path.join(d, 'germline.vcf.gz'), os.path.join(d, 'phased.vcf.gz')
            head = '##fileformat=VCFv4.2\n##INFO=<ID=GNOMAD_COMMON,Number=1,Type=Integer,Description="x">\n'
            columns = '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'
            with open(sites) as f, gzip.open(germline, 'wt') as g, gzip.open(phased, 'wt') as p:
                g.write(head + columns + 'CELL\tNORMAL\n')
                p.write('##fileformat=VCFv4.2\n' + columns + 'OTHER\tNORMAL\n')
                for r in csv.DictReader(f, delimiter='\t'):
                    start = 'chr%s\t%s\t.\tA\tG\t50\tPASS\t' % (r['chromosome'], r['position'])
                    g.write(start + 'GNOMAD_COMMON=1\tGT:AD\t0/1:%s,%s\t0/1:%s,%s\n'
                            % (r['cell_ref'], r['cell_alt'], r['normal_ref'], r['normal_alt']))
                    p.write(start + '.\tGT\t0/0\t%s\n' % ('1|0' if r['alt_hap'] == '1' else '0|1'))
            out = os.path.join(d, 'cell')
            cmd = [sys.executable, SCRIPT, '--sample', 'CELL', '--out', out, '--depth', depth, '--germline-vcf', germline,
                   '--normal-sample', 'NORMAL', '--phased-vcf', phased, '--centromeres', cen]
            p = subprocess.run(cmd, capture_output=True, text=True)
            self.assertEqual(p.returncode, 0, p.stderr)
            table, qc = read(out + '.cnv.tsv'), read(out + '.cnv.qc.tsv')[0]
            self.assertTrue(os.path.getsize(out + '.cnv.pdf') > 0)
        self.assertGreater(covered(table, '1', 33_000_001, 55_000_000, 'cnLOH'), 0.97)   # named as in the depth file
        self.assertGreater(int(qc['phased_bins']), 800)

    def test_amplified_gene_tables(self):
        sys.path.insert(0, os.path.dirname(SCRIPT))
        from ptato_cnv_batch import read_amp_genes
        with tempfile.TemporaryDirectory() as d:
            def write(text):
                path = os.path.join(d, 'genes.txt')
                with open(path, 'w') as f:
                    f.write(text)
                return path
            self.assertEqual(read_amp_genes(write('GENE_SYMBOL\tMUTATION_TYPES\nAAA\tA, T\nBBB\tD\nCCC\tA\n')),
                             {'AAA', 'CCC'})
            self.assertEqual(read_amp_genes(write('Gene Symbol,Mutation Types\nAAA,"Mis, A"\nBBB,Mis\n')), {'AAA'})
            self.assertEqual(read_amp_genes(write('AAA\nBBB\n')), {'AAA', 'BBB'})

    def test_chr_names_are_kept(self):
        table, _ = self.call([('1', 5_000_001, 20_000_000, 1, True)], prefix='chr')
        self.assertEqual({r['chrom'] for r in table}, {'chr1'})

    def test_noisy_cell_fails_qc_and_gets_a_header_only_table(self):
        table, qc = self.call([('1', 5_000_001, 20_000_000, 1, True)], noise=0.6)
        self.assertEqual(qc['status'], 'FAIL')
        self.assertEqual(table, [])

    def test_sites_not_heterozygous_in_the_normal_are_dropped(self):
        with tempfile.TemporaryDirectory() as d:
            depth, sites, cen = simulate(d, [])
            with open(sites, 'a') as f:                      # homozygous in the normal: must not look like LOH
                for p in range(5_000_001, 20_000_000, 500):
                    f.write('1\t%d\t0\t30\t0\t30\n' % p)
            table, _ = run(d, depth, sites, cen)
            self.assertEqual(mb(table), 0)

    def test_cobalt_and_panel_normalisation(self):
        with tempfile.TemporaryDirectory() as d:
            depth, sites, cen = simulate(d, [('1', 5_000_001, 20_000_000, 1, True)])
            rng = np.random.default_rng(2)
            cobalt, pon = os.path.join(d, 'cell.cobalt.ratio.tsv'), os.path.join(d, 'pon.txt')
            with open(depth) as f, open(cobalt, 'w') as fc, open(pon, 'w') as fp:
                next(f)
                fc.write('chromosome\tposition\treferenceReadCount\ttumorReadCount\n')
                fp.write('chromosome\tposition\tmean\tsd\n')
                for line in f:
                    c, p, v, _ = line.split('\t')
                    level = rng.uniform(80, 160)                          # recurrent bias of this 1 kb bin
                    fc.write('%s\t%s\t0\t%d\n' % (c, p, round(float(v) * 2 * level)))
                    fp.write('%s\t%s\t%.3f\t1\n' % (c, p, level))
            out = os.path.join(d, 'cell')
            subprocess.run([sys.executable, SCRIPT, '--sample', 'CELL', '--out', out, '--cobalt', cobalt, '--pon', pon,
                            '--baf-sites', sites, '--centromeres', cen, '--no-plot'], check=True, capture_output=True)
            table = read(out + '.cnv.tsv')
            self.assertGreater(covered(table, '1', 5_000_001, 20_000_000, 'loss'), 0.97)

    def test_filtered_table_keeps_long_regions_whole(self):
        events = [('1', 33_000_001, 55_000_000, 2, True), ('1', 42_000_001, 45_000_000, 1, True),
                  ('2', 5_000_001, 11_000_000, 1, True)]
        with tempfile.TemporaryDirectory() as d:
            full, _ = run(d, *simulate(d, events))
            filtered = read(os.path.join(d, 'cell.cnv.filtered.tsv'))
        self.assertGreater(covered(full, '2', 5_000_001, 11_000_000), 0.9)        # the short loss stays in the table
        self.assertEqual({r['chrom'] for r in filtered}, {'1'})                   # but not in the filtered one
        self.assertGreater(covered(filtered, '1', 42_000_001, 45_000_000, 'loss'), 0.9)   # small loss inside LOH stays


X_LENGTH, Y_LENGTH = 156_040_895, 57_227_415          # GRCh38; X and Y are simulated full length (PARs, density)


def simulate_sex(folder, sex, events=(), x_site_share=1.0, seed=3):
    """Autosomes 1 and 2 as in simulate(), plus X (and Y for a male) in the v1 depth format, which has X / Y already
    corrected for the male panel (value = copies / 2). events: [(chrom, start, end, copy number, loh)] on X / Y.
    Het sites on X: as dense as on the autosomes times x_site_share in a female (2 copies), none in a male outside
    PAR1; PAR1 (two copies in both sexes) has het sites in both, as in real data."""
    depth, sites, cen = simulate(folder, [], seed=seed)
    rng = np.random.default_rng(seed)
    expected = {'X': 2 if sex == 'female' else 1, 'Y': 0 if sex == 'female' else 1}
    with open(depth, 'a') as fd, open(sites, 'a') as fs:
        for c, length in (('X', X_LENGTH), ('Y', Y_LENGTH)):
            if not expected[c]:
                continue
            pos = np.arange(1, length, 1000)
            cn, loh = np.full(len(pos), float(expected[c])), np.zeros(len(pos), bool)
            for e in events:
                if e[0] == c:
                    inside = (pos >= e[1]) & (pos <= e[2])
                    cn[inside], loh[inside] = e[3], e[4]
            wave = np.repeat(rng.normal(0, 0.2, length // 100000 + 1), 100)[:len(pos)]
            value = np.clip(cn + wave + rng.normal(0, 0.4, len(pos)), 0, None) / 2
            fd.write(''.join('%s\t%d\t%.4f\tPASS\n' % (c, p, v) for p, v in zip(pos, value)))
            if c == 'X':                                   # PAR1: left out of the calls, but it is X data in the input
                for p in np.sort(rng.choice(2_700_000, 1350, replace=False)) + 10_001:
                    n = int(rng.integers(15, 40))
                    alt = int(rng.binomial(n, 0.5))
                    fs.write('%s\t%d\t15\t15\t%d\t%d\n' % (c, p, n - alt, alt))
            if expected[c] == 2:
                spos = np.sort(rng.choice(length, int(length // 2000 * x_site_share), replace=False)) + 1
                for p in spos:
                    n = int(rng.integers(15, 40))
                    lost = any(e[0] == c and e[1] <= p <= e[2] and e[4] for e in events)
                    alt = (n if rng.random() < 0.5 else 0) if lost else int(rng.binomial(n, 0.5))
                    fs.write('%s\t%d\t15\t15\t%d\t%d\n' % (c, p, n - alt, alt))
    with open(cen, 'a') as f:
        f.write('0\tchrX\t58100000\t61000000\tx\n0\tchrY\t10300000\t10600000\tx\n')
    return depth, sites, cen


class SexChromosomeTest(unittest.TestCase):
    def call(self, sex, events=(), extra=(), **kw):
        with tempfile.TemporaryDirectory() as d:
            table, qc = run(d, *simulate_sex(d, sex, events, **kw), extra=extra)
            bins = read(os.path.join(d, 'cell.cnv.bins.tsv'))
        return table, qc, bins

    def test_female_x_is_called_like_an_autosome(self):
        table, qc, bins = self.call('female', [('X', 70_000_001, 100_000_000, 1, True)])
        self.assertEqual(qc['sex'], 'female')
        self.assertGreater(float(qc['x_het_ratio']), 0.8)
        self.assertGreater(covered(table, 'X', 70_000_001, 100_000_000, 'loss'), 0.95)
        self.assertEqual({r['chrom'] for r in table}, {'X'})
        self.assertNotIn('Y', {r['chrom'] for r in bins})
        self.assertFalse([r for r in bins if r['chrom'] == 'X' and int(r['start']) < 2_781_479 - 100_000])  # PAR1 out

    def test_male_x_and_y_have_one_copy_and_are_called_from_depth(self):
        table, qc, bins = self.call('male')
        self.assertEqual((qc['sex'], mb(table)), ('male', 0))
        self.assertAlmostEqual(float(qc['x_depth_cn']), 1.0, delta=0.15)
        self.assertEqual({r['ploidy'] for r in bins if r['chrom'] in ('X', 'Y')}, {'1'})
        self.assertEqual({r['loh_state'] for r in bins if r['chrom'] in ('X', 'Y')}, {'haploid'})
        events = [('Y', 1, Y_LENGTH, 0, False), ('X', 70_000_001, 100_000_000, 2, False)]   # loss of Y, X duplication
        table, qc, _ = self.call('male', events)
        self.assertGreater(covered(table, 'Y', 12_000_001, 26_000_000, 'loss'), 0.95)
        self.assertGreater(covered(table, 'X', 70_000_001, 100_000_000, 'gain'), 0.95)
        self.assertEqual({(r['copy_number'], r['loh']) for r in table}, {('0', 'yes'), ('2', 'yes')})
        self.assertLess(mb(table), Y_LENGTH / 1e6 + 32)

    def test_male_cell_with_a_gained_x_stays_male(self):
        # the whole X at two copies (PFLG GL56): the sex comes from the normal, so the gain is called, not hidden
        table, qc, _ = self.call('male', [('X', 1, X_LENGTH, 2, False)])
        self.assertEqual(qc['sex'], 'male')
        self.assertAlmostEqual(float(qc['x_depth_cn']), 2.0, delta=0.25)
        self.assertGreater(covered(table, 'X', 2_781_480, X_LENGTH - 400_000, 'gain'), 0.9)

    def test_unclear_or_missing_x_leaves_x_and_y_out(self):
        _, qc, bins = self.call('female', x_site_share=0.25)                   # het-site ratio between the limits
        self.assertEqual(qc['sex'], 'unknown')
        self.assertFalse([r for r in bins if r['chrom'] in ('X', 'Y')])
        with tempfile.TemporaryDirectory() as d:                               # autosomes only: no sex guessed
            _, qc = run(d, *simulate(d, []))
        self.assertEqual(qc['sex'], 'unknown')

    def test_sex_can_be_set_and_none_keeps_the_autosomes_unchanged(self):
        events = [('X', 70_000_001, 100_000_000, 1, True)]
        with tempfile.TemporaryDirectory() as d:
            files = simulate_sex(d, 'female', events)
            auto, _ = run(d, *files)
            none, qc = run(d, *files, extra=('--sex', 'none'))
            self.assertEqual(qc['sex'], 'none')
            self.assertEqual(none, [r for r in auto if r['chrom'] not in ('X', 'Y')])
            forced, qc = run(d, *simulate_sex(d, 'female', events, x_site_share=0.25), extra=('--sex', 'female'))
        self.assertEqual(qc['sex'], 'female')
        self.assertGreater(covered(forced, 'X', 70_000_001, 100_000_000, 'loss'), 0.9)

    def test_batch_draws_and_counts_x_and_y(self):
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, 'out')
            os.makedirs(out)
            for seed, (name, sex, events) in enumerate([('F', 'female', [('X', 70_000_001, 100_000_000, 1, True)]),
                                                        ('M', 'male', [('Y', 1, Y_LENGTH, 0, False)])]):
                sub = os.path.join(d, name)
                os.makedirs(sub)
                depth, sites, cen = simulate_sex(sub, sex, events, seed=seed)
                subprocess.run([sys.executable, SCRIPT, '--sample', name, '--out', os.path.join(out, name), '--depth',
                                depth, '--baf-sites', sites, '--centromeres', cen, '--no-plot'], check=True,
                               capture_output=True)
            prefix = os.path.join(d, 'batch')
            p = subprocess.run([sys.executable, SCRIPT.replace('ptato_cnv.py', 'ptato_cnv_batch.py'), '--dir', out,
                                '--out', prefix, '--centromeres', cen], capture_output=True, text=True)
            self.assertEqual(p.returncode, 0, p.stderr)
            self.assertIn('disagree on sex', p.stderr)
            rows = read(prefix + '.cnv_regions.filtered.tsv')
            self.assertEqual({(r['sample'], r['chrom'], r['event']) for r in rows},
                             {('F', 'X', 'loss'), ('M', 'Y', 'loss')})
            qc = {r['sample']: r for r in read(prefix + '.cnv_qc.tsv')}
            self.assertEqual((qc['F']['sex'], qc['M']['sex']), ('female', 'male'))
            with open(prefix + '.cnv_karyograms.pdf', 'rb') as f:
                self.assertEqual(f.read(4), b'%PDF')


class BatchTest(unittest.TestCase):
    def test_failed_cell_keeps_only_regions_supported_by_passing_cells(self):
        shared = ('1', 33_000_001, 55_000_000, 2, True)
        private = ('2', 33_000_001, 55_000_000, 2, True)
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, 'out')
            os.makedirs(out)
            cells = [('A', [shared], 0.2), ('B', [shared], 0.2), ('C', [], 0.2), ('BAD', [shared, private], 0.6)]
            for seed, (name, events, noise) in enumerate(cells):
                sub = os.path.join(d, name)
                os.makedirs(sub)
                depth, sites, cen = simulate(sub, events, noise=noise, seed=seed)
                subprocess.run([sys.executable, SCRIPT, '--sample', name, '--out', os.path.join(out, name),
                                '--depth', depth, '--baf-sites', sites, '--centromeres', cen, '--no-plot'],
                               check=True, capture_output=True)
            batch = SCRIPT.replace('ptato_cnv.py', 'ptato_cnv_batch.py')
            for support, expected in ((2, True), (0, False)):
                prefix = os.path.join(d, 'batch%d' % support)
                subprocess.run([sys.executable, batch, '--dir', out, '--out', prefix, '--min-support', str(support),
                                '--no-plot'], check=True, capture_output=True)
                rows = read(prefix + '.cnv_regions.tsv')
                bad = [r for r in rows if r['sample'] == 'BAD']
                self.assertEqual(bool(bad), expected)
                if expected:
                    self.assertEqual({(r['chrom'], r['source']) for r in bad}, {('1', 'batch_support')})
                    self.assertGreater(covered(bad, '1', 33_000_001, 55_000_000), 0.9)
                self.assertTrue([r for r in rows if r['sample'] == 'A' and r['source'] == 'cell'])
                self.assertEqual(len(read(prefix + '.cnv_qc.tsv')), 4)

    def test_short_shared_region_stays_in_the_filtered_table_and_plots_are_written(self):
        shared = ('1', 5_000_001, 11_000_000, 1, True)           # 6 Mb: below the 10 Mb filter
        private = ('2', 40_000_001, 46_000_000, 1, True)
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, 'out')
            os.makedirs(out)
            for seed, (name, events) in enumerate([('A', [shared, private]), ('B', [shared]), ('C', [shared]),
                                                   ('D', [])]):
                sub = os.path.join(d, name)
                os.makedirs(sub)
                depth, sites, cen = simulate(sub, events, seed=seed)
                subprocess.run([sys.executable, SCRIPT, '--sample', name, '--out', os.path.join(out, name),
                                '--depth', depth, '--baf-sites', sites, '--centromeres', cen, '--no-plot'],
                               check=True, capture_output=True)
            batch = SCRIPT.replace('ptato_cnv.py', 'ptato_cnv_batch.py')
            for cells, expected in ((3, {'A', 'B', 'C'}), (4, set()), (0, set())):
                prefix = os.path.join(d, 'batch%d' % cells)
                subprocess.run([sys.executable, batch, '--dir', out, '--out', prefix, '--recurrent-cells', str(cells),
                                *([] if cells == 3 else ['--no-plot'])], check=True, capture_output=True)
                rows = read(prefix + '.cnv_regions.filtered.tsv')
                self.assertEqual({r['sample'] for r in rows}, expected)
                self.assertEqual({r['chrom'] for r in rows} - {'1'}, set())            # the private one is not kept
                self.assertEqual({r['kept_by'] for r in rows} - {'recurrent'}, set())
                self.assertTrue([r for r in read(prefix + '.cnv_regions.tsv') if r['chrom'] == '2'])
            for name in ('cnv_overview.pdf', 'cnv_karyograms.pdf'):
                with open(os.path.join(d, 'batch3.' + name), 'rb') as f:
                    self.assertEqual(f.read(4), b'%PDF')

    def test_focal_amplification_labels_and_noise_metrics(self):
        focal = ('1', 45_000_001, 46_000_000, 6, False)                    # 1 Mb at 6 copies
        broad = ('2', 33_000_001, 55_000_000, 3, False)                    # a broad gain is not focal
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, 'out')
            os.makedirs(out)
            for seed, (name, events, noise) in enumerate([('A', [focal], 0.2), ('B', [focal, broad], 0.2),
                                                          ('C', [], 0.2), ('NOISY', [], 0.7)]):
                sub = os.path.join(d, name)
                os.makedirs(sub)
                depth, sites, cen = simulate(sub, events, noise=noise, seed=seed)
                subprocess.run([sys.executable, SCRIPT, '--sample', name, '--out', os.path.join(out, name),
                                '--depth', depth, '--baf-sites', sites, '--centromeres', cen, '--no-plot'],
                               check=True, capture_output=True)
            genes, drivers = os.path.join(d, 'genes.bed'), os.path.join(d, 'drivers.tsv')
            with open(genes, 'w') as f:                                    # made-up names
                f.write('1\t45200000\t45300000\tONC1\n1\t45500000\t45600000\tTSG1\n1\t45700000\t45800000\tTGT1\n')
                f.write(''.join('%d\t%d\t%d\tG%d_%d\n' % (c, p, p + 1000, c, p) for c in (1, 2)
                                for p in range(1000, LENGTH, 700_000)))
            with open(drivers, 'w') as f:
                f.write('Hugo Symbol\tGene Type\nONC1\tONCOGENE\nTSG1\tTSG\n')
            prefix = os.path.join(d, 'batch')
            batch = SCRIPT.replace('ptato_cnv.py', 'ptato_cnv_batch.py')
            subprocess.run([sys.executable, batch, '--dir', out, '--out', prefix, '--genes', genes, '--drivers',
                            drivers, '--amp-targets', 'TGT1', '--centromeres', cen], check=True, capture_output=True)
            rows = read(prefix + '.cnv_focal.tsv')
            self.assertEqual({r['locus'] for r in rows}, {'FA1'})
            self.assertEqual({r['sample'] for r in rows if r['amplified'] == 'yes'}, {'A', 'B'})
            self.assertEqual({r['call'] for r in rows if r['amplified'] == 'yes'}, {'recurrent'})     # 2 cells
            self.assertEqual({r['call'] for r in rows if r['amplified'] == 'no'}, {'no'})
            self.assertEqual((rows[0]['chrom'], rows[0]['amp_targets'], rows[0]['oncogenes']), ('1', 'TGT1', 'ONC1'))
            qc = {r['sample']: r for r in read(prefix + '.cnv_qc.tsv')}
            self.assertGreater(float(qc['NOISY']['cov_sd']), float(qc['C']['cov_sd']) + 0.05)
            self.assertEqual((qc['C']['noise_class'], qc['C']['focal_amplifications']), ('Pass', 'none'))
            self.assertNotEqual(qc['NOISY']['noise_class'], 'Pass')
            self.assertNotEqual(qc['C']['gene_density_rho'], 'NA')

    def test_focal_amplification_in_one_cell_needs_a_target(self):
        focal = ('1', 45_000_001, 46_000_000, 6, False)                    # 1 Mb at 6 copies, cell A only
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, 'out')
            os.makedirs(out)
            for seed, (name, events) in enumerate([('A', [focal]), ('B', []), ('C', [])]):
                sub = os.path.join(d, name)
                os.makedirs(sub)
                depth, sites, cen = simulate(sub, events, seed=seed)
                subprocess.run([sys.executable, SCRIPT, '--sample', name, '--out', os.path.join(out, name),
                                '--depth', depth, '--baf-sites', sites, '--centromeres', cen, '--no-plot'],
                               check=True, capture_output=True)
            genes = os.path.join(d, 'genes.bed')
            with open(genes, 'w') as f:
                f.write('1\t45700000\t45800000\tTGT1\n')
            batch = SCRIPT.replace('ptato_cnv.py', 'ptato_cnv_batch.py')
            for targets, keep, call in (('OTHER', '3', 'unconfirmed'), ('TGT1', '3', 'target'),
                                        ('TGT1', '8', 'unconfirmed')):
                prefix = os.path.join(d, 'batch_%s_%s' % (targets, keep))
                subprocess.run([sys.executable, batch, '--dir', out, '--out', prefix, '--genes', genes,
                                '--amp-targets', targets, '--focal-target-keep', keep, '--no-plot'],
                               check=True, capture_output=True)
                rows = {r['sample']: r for r in read(prefix + '.cnv_focal.tsv')}
                qc = {r['sample']: r for r in read(prefix + '.cnv_qc.tsv')}
                self.assertEqual((rows['A']['amplified'], rows['A']['call'], rows['B']['call']), ('yes', call, 'no'))
                self.assertEqual(qc['A']['focal_amplifications'], 'FA1' if call == 'target' else 'none')


if __name__ == '__main__':
    unittest.main()
