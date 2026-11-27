#!/usr/bin/env python3
"""
Indel exclude list (Middelkamp et al. 2023) -> position BED for PTATO, plus a PDF summary.

    python3 tools/excludelist_to_bed.py PTA_Indel_ExcludeList_Middelkamp.vcf \\
        [--outdir DIR]
    python3 tools/excludelist_to_bed.py PTA_Indel_ExcludeList_Middelkamp.vcf.gz --v2 --fasta GRCh38.fasta \\
        [--outdir DIR]

Writes in --outdir (default: next to the VCF):
    PTA_Indel_ExcludeList_positions_Middelkamp.bed.gz (+ .tbi)  unique CHROM:POS of every record (all record types are
                                                               kept, incl. SNV / '*' records), 0-based start = POS-1
    PTA_Indel_ExcludeList_Middelkamp_summary.pdf               tables: records, positions, types, sizes, contigs,
                                                               sample/individual counts
--v2 writes PTA_Indel_ExcludeList_positions_Middelkamp_v2.bed.gz (+ .tbi) instead (no PDF): the indel alleles only
(SNV and '*' records left out), each split and left-aligned against --fasta (bcftools norm -m -any), 0-based start =
POS-1. PTATO 2.0 uses v2 (decided 2026-11-27): the pipeline left-aligns the candidates the same way
(bin/annotate_exclude_lists.sh) and matches indel positions only, so a list position that only came from a SNV record
no longer flags an indel. The source list is already left-aligned (4 of 5,267,416 records move, all long deletions in
tandem repeats).
PTATO matches the exclude list on CHROM:POS only, so the BED is equivalent to the VCF.
Needs bgzip and tabix on the PATH (--v2: bcftools too); the PDF needs matplotlib.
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
BED_V2_NAME = 'PTA_Indel_ExcludeList_positions_Middelkamp_v2.bed.gz'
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


def pdf(path, vcf, s, bed_md5, bed_lines):
    os.environ.setdefault('MPLCONFIGDIR', os.path.join(os.environ.get('TMPDIR', '/tmp'), 'mpl_excl'))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    import textwrap
    page_w = 0.84                     # table width as a fraction of the page
    chars_full = 118                  # characters of 8-pt text across the full table width (A4)
    line_h = 0.0155                   # height of one text line (fraction of the page)

    def table_page(pdf_, title, blocks, note=None):
        fig = plt.figure(figsize=(8.27, 11.69))
        fig.suptitle(title, fontsize=13, y=0.97)
        y = 0.92
        for head, rows, cols in blocks:
            ncol = len(cols)
            widths = [0.34, 0.66] if ncol == 2 else [1.0 / ncol] * ncol
            wrap_at = [max(8, int(chars_full * w) - 3) for w in widths]
            table = [list(cols)] + [list(r) for r in rows]
            wrapped = [['\n'.join(textwrap.wrap(str(v), wrap_at[j])) or '' for j, v in enumerate(r)] for r in table]
            nlines = [max(c.count('\n') + 1 for c in r) for r in wrapped]
            h = line_h * sum(n + 0.6 for n in nlines)
            ax = fig.add_axes([0.08, y - h - 0.03, page_w, h])
            ax.axis('off')
            ax.set_title(head, fontsize=10, loc='left')
            tb = ax.table(cellText=wrapped[1:], colLabels=wrapped[0], colWidths=widths, loc='upper left',
                          cellLoc='left', bbox=[0, 0, 1, 1])
            tb.auto_set_font_size(False)
            tb.set_fontsize(8)
            total = sum(n + 0.6 for n in nlines)
            for (r, _), cell in tb.get_celld().items():
                cell.set_height((nlines[r] + 0.6) / total)
                cell.PAD = 0.02
                if r == 0:
                    cell.set_facecolor('#e8e8e8')
            y -= h + 0.07
        if note:
            fig.text(0.08, max(y, 0.04), '\n'.join(textwrap.wrap(note, 125)), fontsize=7.5, va='top')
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
            ['PTATO matching', 'CHROM:POS only (bin/excludeIndels.R); a candidate indel at a listed position gets '
                               'PTAprob 1'],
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


def build_v2(vcf, fasta, out):
    """Indel alleles only, split and left-aligned: unique (CHROM, POS) in the list's contig order."""
    norm = subprocess.Popen(['bcftools', 'norm', '-f', fasta, '-m', '-any', '-c', 'e', '-Ou', vcf],
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    view = subprocess.Popen(['bcftools', 'view', '-v', 'indels', '-Ou'], stdin=norm.stdout, stdout=subprocess.PIPE)
    query = subprocess.Popen(['bcftools', 'query', '-f', '%CHROM\t%POS\n'], stdin=view.stdout,
                             stdout=subprocess.PIPE, text=True)
    norm.stdout.close()
    view.stdout.close()
    positions, seen, contig_order = [], set(), []
    for line in query.stdout:
        c, p = line.split()
        k = (c, int(p))
        if c not in contig_order:
            contig_order.append(c)
        if k not in seen:
            seen.add(k)
            positions.append(k)
    query.wait()
    view.wait()
    err = norm.communicate()[1].decode()
    if norm.returncode or view.returncode or query.returncode:
        raise SystemExit('bcftools failed: ' + err)
    md5, n = write_bed(positions, contig_order, out)
    return md5, n, err.strip()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('vcf')
    ap.add_argument('--outdir', default=None)
    ap.add_argument('--v2', action='store_true', help='indel alleles only, left-aligned (needs --fasta)')
    ap.add_argument('--fasta', default=None, help='reference FASTA (+ .fai) of the list, for --v2')
    a = ap.parse_args()
    outdir = a.outdir or os.path.dirname(os.path.abspath(a.vcf))
    if a.v2:
        if not a.fasta:
            ap.error('--v2 needs --fasta')
        md5, n, log = build_v2(a.vcf, a.fasta, os.path.join(outdir, BED_V2_NAME))
        print(log)
        print('%s: %d positions, md5 %s' % (BED_V2_NAME, n, md5))
        return 0
    s, positions, contig_order = scan(a.vcf)
    bed = os.path.join(outdir, BED_NAME)
    bed_md5, bed_lines = write_bed(positions, contig_order, bed)
    pdf(os.path.join(outdir, PDF_NAME), a.vcf, s, bed_md5, bed_lines)
    print('records %d, unique positions %d, BED lines %d, md5 %s' % (s['records'], s['positions'], bed_lines, bed_md5))
    return 0


if __name__ == '__main__':
    sys.exit(main())
