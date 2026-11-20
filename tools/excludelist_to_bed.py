#!/usr/bin/env python3
"""
Indel exclude list (Middelkamp et al. 2023) -> position BED for PTATO, plus a PDF summary.

    python3 tools/excludelist_to_bed.py PTA_Indel_ExcludeList_Middelkamp.vcf \\
        [--previous PTA_Indel_ExcludeIndellist_normNoGTrenamed.vcf.gz] [--outdir DIR]

Writes in --outdir (default: next to the VCF):
    PTA_Indel_ExcludeList_positions_Middelkamp.bed.gz (+ .tbi)  unique CHROM:POS of every record (all record types are
                                                               kept, incl. SNV / '*' records), 0-based start = POS-1
    PTA_Indel_ExcludeList_Middelkamp_summary.pdf               tables: records, positions, types, sizes, contigs,
                                                               sample/individual counts, comparison with --previous
PTATO matches the exclude list on CHROM:POS only (bin/excludeIndels.R), so the BED is equivalent to the VCF.
Needs bgzip and tabix on the PATH; the PDF needs matplotlib.
"""
import argparse
import collections
import gzip
import hashlib
import os
import re
import subprocess
import sys

BED_NAME = 'PTA_Indel_ExcludeList_positions_Middelkamp.bed.gz'
PDF_NAME = 'PTA_Indel_ExcludeList_Middelkamp_summary.pdf'
SIZE_BINS = [(1, 1), (2, 2), (3, 3), (4, 4), (5, 5), (6, 10), (11, 20), (21, 50), (51, 10 ** 9)]
COUNT_BINS = [(2, 2), (3, 3), (4, 4), (5, 5), (6, 9), (10, 19), (20, 49), (50, 10 ** 9)]
MAIN = [str(i) for i in range(1, 23)] + ['X', 'Y']


def opener(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def bin_label(lo, hi):
    return str(lo) if lo == hi else ('%d+' % lo if hi >= 10 ** 9 else '%d-%d' % (lo, hi))


def bin_of(v, bins):
    for lo, hi in bins:
        if lo <= v <= hi:
            return bin_label(lo, hi)
    return 'other'


def scan(path):
    s = {'records': 0, 'types': collections.Counter(), 'ins_size': collections.Counter(),
         'del_size': collections.Counter(), 'contig_rec': collections.Counter(), 'contig_pos': collections.Counter(),
         'ic': collections.Counter(), 'sc': collections.Counter(), 'multiallelic': 0, 'header_info': [],
         'max_ic': 0, 'max_sc': 0, 'unsorted': 0}
    positions = []          # unique, in file order
    seen_last = None
    seen = set()
    contig_order = []
    last = {}
    with opener(path) as f:
        for line in f:
            if line.startswith('##INFO'):
                s['header_info'].append(re.search(r'ID=([^,]+)', line).group(1))
                continue
            if line[0] == '#':
                continue
            c, p, _, ref, alts, _, _, info = line.split('\t', 8)[:8]
            p = int(p)
            s['records'] += 1
            if ',' in alts:
                s['multiallelic'] += 1
            alt = alts.split(',')[0]
            if alt == '*':
                t = 'spanning deletion (*)'
            elif len(ref) == 1 and len(alt) == 1:
                t = 'SNV'
            elif len(alt) > len(ref):
                t = 'insertion'
                s['ins_size'][bin_of(len(alt) - len(ref), SIZE_BINS)] += 1
            elif len(alt) < len(ref):
                t = 'deletion'
                s['del_size'][bin_of(len(ref) - len(alt), SIZE_BINS)] += 1
            else:
                t = 'MNV / complex'
            s['types'][t] += 1
            key = c if c in MAIN else 'other contigs'
            s['contig_rec'][key] += 1
            m = re.search(r'(?:^|;)IC=(\d+)', info)
            if m:
                s['ic'][bin_of(int(m.group(1)), COUNT_BINS)] += 1
                s['max_ic'] = max(s['max_ic'], int(m.group(1)))
            m = re.search(r'(?:^|;)SC=(\d+)', info)
            if m:
                s['sc'][bin_of(int(m.group(1)), COUNT_BINS)] += 1
                s['max_sc'] = max(s['max_sc'], int(m.group(1)))
            if c not in last:
                contig_order.append(c)
            elif p < last[c]:
                s['unsorted'] += 1
            last[c] = max(p, last.get(c, 0))
            k = (c, p)
            if k != seen_last and k not in seen:
                seen.add(k)
                positions.append(k)
                s['contig_pos'][key] += 1
            seen_last = k
    s['positions'] = len(positions)
    return s, positions, contig_order


def write_bed(positions, contig_order, out):
    order = {c: i for i, c in enumerate(contig_order)}
    positions = sorted(positions, key=lambda k: (order[k[0]], k[1]))
    plain = out[:-3]
    with open(plain, 'w') as f:
        for c, p in positions:
            f.write('%s\t%d\t%d\n' % (c, p - 1, p))
    subprocess.run(['bgzip', '-f', plain], check=True)
    subprocess.run(['tabix', '-f', '-p', 'bed', out], check=True)
    h = hashlib.md5()
    with open(out, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest(), len(positions)


def previous_positions(path):
    out = set()
    with opener(path) as f:
        for line in f:
            if line[0] != '#':
                c, p = line.split('\t', 2)[:2]
                out.add((c, int(p)))
    return out


def pdf(path, vcf, s, bed_md5, bed_lines, prev, prev_path):
    os.environ.setdefault('MPLCONFIGDIR', os.path.join(os.environ.get('TMPDIR', '/tmp'), 'mpl_excl'))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    def table_page(pdf_, title, blocks, note=None):
        fig = plt.figure(figsize=(8.27, 11.69))
        fig.suptitle(title, fontsize=13, y=0.97)
        y = 0.92
        for head, rows, cols in blocks:
            h = 0.022 * (len(rows) + 1)
            ax = fig.add_axes([0.08, y - h - 0.03, 0.84, h])
            ax.axis('off')
            ax.set_title(head, fontsize=10, loc='left')
            tb = ax.table(cellText=rows, colLabels=cols, loc='upper left', cellLoc='left', bbox=[0, 0, 1, 1])
            tb.auto_set_font_size(False)
            tb.set_fontsize(8)
            for (r, _), cell in tb.get_celld().items():
                if r == 0:
                    cell.set_facecolor('#e8e8e8')
            y -= h + 0.07
        if note:
            fig.text(0.08, max(y, 0.04), note, fontsize=7.5, va='top', wrap=True)
        pdf_.savefig(fig)
        plt.close(fig)

    n = s['records']
    pct = lambda k, tot: '%.1f%%' % (100.0 * k / tot) if tot else 'NA'  # noqa: E731
    with PdfPages(path) as p:
        overview = [
            ['Source file', os.path.basename(vcf)],
            ['Records (VCF lines)', '{:,}'.format(n)],
            ['Unique positions (CHROM:POS)', '{:,}'.format(s['positions'])],
            ['Multi-allelic records', '{:,}'.format(s['multiallelic'])],
            ['Records out of position order', '{:,}'.format(s['unsorted'])],
            ['Chromosome naming', '1, 2, ..., X, Y (no "chr"), as PTATO\'s VCFs'],
            ['INFO in the records', 'SC / SF (samples), IC / IF (individuals); max SC %d, max IC %d' % (
                s['max_sc'], s['max_ic'])],
            ['INFO declared in the header', ', '.join(s['header_info']) + '  (SC/SF/IC/IF are not declared)'],
            ['Output', BED_NAME],
            ['BED lines (= unique positions)', '{:,}'.format(bed_lines)],
            ['BED md5', bed_md5],
            ['PTATO matching', 'CHROM:POS only (excludeIndels.R): PTAprob 1'],
        ]
        types = [[t, '{:,}'.format(v), pct(v, n)] for t, v in s['types'].most_common()]
        table_page(p, 'PTA indel exclude list (Middelkamp et al. 2023) - summary', [
            ('Overview', overview, ['Item', 'Value']),
            ('Record types (first ALT allele)', types, ['Type', 'Records', 'Share']),
        ], note='All records are kept in the BED, including the SNV and spanning-deletion (*) records, as decided '
                '2026-11-20. Position matching makes them part of the exclusion either way. The BED is 0-based '
                '(start = POS - 1, end = POS), bgzipped and tabix-indexed.')

        size_rows = [[bin_label(lo, hi), '{:,}'.format(s['ins_size'][bin_label(lo, hi)]),
                      '{:,}'.format(s['del_size'][bin_label(lo, hi)])] for lo, hi in SIZE_BINS]
        cnt_rows = [[bin_label(lo, hi), '{:,}'.format(s['ic'][bin_label(lo, hi)]),
                     pct(s['ic'][bin_label(lo, hi)], n), '{:,}'.format(s['sc'][bin_label(lo, hi)]),
                     pct(s['sc'][bin_label(lo, hi)], n)] for lo, hi in COUNT_BINS]
        table_page(p, 'Indel sizes and recurrence', [
            ('Indel size (bp)', size_rows, ['Size', 'Insertions', 'Deletions']),
            ('Recurrence: individuals (IC) and samples (SC) with the indel', cnt_rows,
             ['Count', 'Records (IC)', 'Share', 'Records (SC)', 'Share']),
        ], note='Every record is present in at least 2 individuals (IC >= 2), consistent with an exclude list of '
                'recurrent PTA indel artefacts.')

        contigs = MAIN + ['other contigs']
        crow = [[c, '{:,}'.format(s['contig_rec'][c]), '{:,}'.format(s['contig_pos'][c])] for c in contigs
                if s['contig_rec'][c]]
        blocks = [('Per chromosome', crow, ['Chromosome', 'Records', 'Unique positions'])]
        note = '"other contigs": decoy and unplaced sequences (e.g. Un_KN707896v1_decoy); harmless for PTATO.'
        table_page(p, 'Records and positions per chromosome', blocks, note=note)

        if prev is not None:
            shared, only_prev, only_new = prev['shared'], prev['only_prev'], prev['only_new']
            rows = [['Positions in the previous list', '{:,}'.format(shared + only_prev)],
                    ['Positions in the Middelkamp list', '{:,}'.format(shared + only_new)],
                    ['Shared', '{:,}'.format(shared)],
                    ['Only in the previous list', '{:,}'.format(only_prev)],
                    ['Only in the Middelkamp list', '{:,}'.format(only_new)],
                    ['Ratio Middelkamp / previous positions', '%.1f' % ((shared + only_new) / (shared + only_prev))]]
            table_page(p, 'Comparison with the list used until 2026-11-20', [
                ('Previous: ' + os.path.basename(prev_path), rows, ['Item', 'Value'])],
                note='The previous file (227,223 records, also shipped in the PTATO v1 GitHub repository) was built '
                     '2022-02-16 from SMuRF-filtered indel calls of a set of PTA projects (bcftools concat, norm '
                     '-m-any, view -G). It is a different, much smaller build, not a truncated copy of this list. '
                     'Switching to the Middelkamp list increases the number of excluded positions accordingly; '
                     'indel results change.')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('vcf')
    ap.add_argument('--previous', default=None, help='previous exclude list (VCF) for the comparison table')
    ap.add_argument('--outdir', default=None)
    a = ap.parse_args()
    outdir = a.outdir or os.path.dirname(os.path.abspath(a.vcf))
    s, positions, contig_order = scan(a.vcf)
    bed = os.path.join(outdir, BED_NAME)
    bed_md5, bed_lines = write_bed(positions, contig_order, bed)
    prev = None
    if a.previous:
        pp = previous_positions(a.previous)
        ps = set(positions)
        prev = {'shared': len(pp & ps), 'only_prev': len(pp - ps), 'only_new': len(ps - pp)}
    pdf(os.path.join(outdir, PDF_NAME), a.vcf, s, bed_md5, bed_lines, prev, a.previous)
    print('records %d, unique positions %d, BED lines %d, md5 %s' % (s['records'], s['positions'], bed_lines, bed_md5))
    if prev:
        print('comparison with previous:', prev)
    return 0


if __name__ == '__main__':
    sys.exit(main())
