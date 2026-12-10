#!/usr/bin/env python3
"""
ptato_clonal_rescue.py - mark variants that are confirmed in other cells of the batch (SNVs only).

    ptato_clonal_rescue.py --smurf <batch>.SMuRF.vcf.gz --vcfs a.annotated.vcf,b.annotated.vcf \
        --out-dir rescued --summary <run>.clonal_rescue.tsv [--min-anchors 2] [--min-reads 2] [--cell-filters LowGQ,LowCov]

Anchor: a cell where the site is PTATO_STATUS=PASS (a rescued call is never an anchor). A site with >= --min-anchors of
them is checked in every other cell of the batch: it is rescued there with >= --min-reads variant reads (FORMAT/AD, not
LowAltReads) when the only thing against it is
  - PTAprob above the cell's cutoff (PTATO_STATUS=PTAprob_above_cutoff), or
  - a SMuRF cell filter in --cell-filters, so it never was a candidate in this cell.
Never rescued: calls Dioscuri contradicts, known variants, fail flags, other cell filters. (Cells that never were a
candidate have no linked-read result, so Dioscuri cannot veto there.)

Output: each cell's complete annotated VCF with INFO/PTATO_CLONAL_RESCUE and PTATO_RESCUE_ANCHORS on the rescued
records; records of cells that were no candidate are added, with PTATO_STATUS=Not_a_candidate_<filter>. PTATO_STATUS of
the other records is unchanged, so PASS (and the filtered VCF) stay as they are. Standard library only.
"""
import argparse
import gzip
import os
import re
import sys


def opener(path):
    with open(path, 'rb') as fh:
        gz = fh.read(2) == b'\x1f\x8b'
    return gzip.open(path, 'rt') if gz else open(path)


def info_dict(text):
    return dict(item.partition('=')[::2] for item in text.split(';'))


def key(cols):
    return (cols[0], cols[1], cols[3], cols[4])


def read_cell(path):
    header, chrom_line, records = [], None, []
    with opener(path) as fh:
        for line in fh:
            if line.startswith('##'):
                header.append(line.rstrip('\n'))
            elif line.startswith('#'):
                chrom_line = line.rstrip('\n')
            elif line.strip():
                records.append(line.rstrip('\n').split('\t'))
    if chrom_line is None or len(chrom_line.split('\t')) != 10:
        sys.exit('ptato_clonal_rescue.py: %s is not a single-sample VCF' % path)
    return {'path': path, 'header': header, 'chrom_line': chrom_line, 'sample': chrom_line.split('\t')[9],
            'records': records, 'index': {key(r): i for i, r in enumerate(records)}}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--smurf', required=True)
    ap.add_argument('--vcfs', required=True)
    ap.add_argument('--out-dir', required=True)
    ap.add_argument('--summary', required=True)
    ap.add_argument('--min-anchors', type=int, default=2)
    ap.add_argument('--min-reads', type=int, default=2)
    ap.add_argument('--cell-filters', default='LowGQ,LowCov')
    a = ap.parse_args()
    if a.min_anchors < 1 or a.min_reads < 1:
        sys.exit('ptato_clonal_rescue.py: --min-anchors and --min-reads must be at least 1')
    allowed = {f for f in a.cell_filters.split(',') if f}

    cells = [read_cell(p) for p in a.vcfs.split(',')]
    anchors, context = {}, {}
    for cell in cells:
        for r in cell['records']:
            info = info_dict(r[7])
            if info.get('PTATO_STATUS') == 'PASS' and len(r[3]) == 1 and len(r[4]) == 1:
                anchors.setdefault(key(r), set()).add(cell['sample'])
                if info.get('PTATO_CONTEXT'):
                    context[key(r)] = info['PTATO_CONTEXT']
    sites = {k: v for k, v in anchors.items() if len(v) >= a.min_anchors}

    counts = {c['sample']: {'candidate': 0, 'added': 0} for c in cells}
    added = {c['sample']: [] for c in cells}
    found = 0
    with opener(a.smurf) as fh:
        column = None
        for line in fh:
            if line.startswith('#'):
                if line.startswith('#CHROM'):
                    names = line.rstrip('\n').split('\t')
                    missing = [c['sample'] for c in cells if c['sample'] not in names]
                    if missing:
                        sys.exit('ptato_clonal_rescue.py: not in the SMuRF VCF: ' + ', '.join(missing))
                    column = {c['sample']: names.index(c['sample']) for c in cells}
                continue
            head = line.split('\t', 5)
            site = (head[0], head[1], head[3], head[4])
            if site not in sites:
                continue
            found += 1
            cols = line.rstrip('\n').split('\t')
            if cols[6] not in ('PASS', '.'):
                continue
            fmt = cols[8].split(':')
            mark = ['PTATO_CLONAL_RESCUE', 'PTATO_RESCUE_ANCHORS=%d' % len(sites[site])]
            for cell in cells:
                name = cell['sample']
                if name in sites[site]:
                    continue
                values = dict(zip(fmt, cols[column[name]].split(':')))
                ad = values.get('AD', '').split(',')
                if len(ad) < 2 or not ad[1].isdigit() or int(ad[1]) < a.min_reads:
                    continue
                flags = set(re.split('[,;]', values.get('FT', ''))) - {'', '.', 'PASS'}
                if 'LowAltReads' in flags:
                    continue
                i = cell['index'].get(site)
                if i is not None:
                    r = cell['records'][i]
                    if info_dict(r[7]).get('PTATO_STATUS') != 'PTAprob_above_cutoff':
                        continue
                    r[7] = ';'.join([r[7]] + mark)
                    counts[name]['candidate'] += 1
                elif flags and flags <= allowed:
                    info = [] if cols[7] in ('', '.') else [cols[7]]
                    info.append('PTATO_STATUS=Not_a_candidate_' + '_'.join(sorted(flags)))
                    if site in context:
                        info.append('PTATO_CONTEXT=' + context[site])
                    added[name].append(cols[:7] + [';'.join(info + mark), cols[8], cols[column[name]]])
                    counts[name]['added'] += 1
    if found < len(sites):
        sys.exit('ptato_clonal_rescue.py: %d of %d anchored sites are not in the SMuRF VCF (other contig names?)'
                 % (len(sites) - found, len(sites)))

    new_info = [('PTATO_CLONAL_RESCUE', '0', 'Flag', 'Variant confirmed (PASS) in other cells of the batch and with variant '
                 'reads here; not PASS in this cell. Lower confidence than PASS'),
                ('PTATO_RESCUE_ANCHORS', '1', 'Integer', 'Cells of the batch where this variant is PASS (rescued records)'),
                ('PTATO_STATUS', '1', 'String', 'PASS, or why not'),
                ('PTATO_CONTEXT', '1', 'String', 'SNVs: trinucleotide context and substitution, pyrimidine strand')]
    os.makedirs(a.out_dir, exist_ok=True)
    for cell in cells:
        header = list(cell['header'])
        have = {m.group(1) for m in (re.match(r'##INFO=<ID=([^,>]+)', h) for h in header) if m}
        header += ['##INFO=<ID=%s,Number=%s,Type=%s,Description="%s">' % f for f in new_info if f[0] not in have]
        header.append('##PTATO_ClonalRescue="min_anchors=%d min_reads=%d cell_filters=%s cells=%d; rescued: %d candidates, '
                      '%d added"' % (a.min_anchors, a.min_reads, ','.join(sorted(allowed)), len(cells),
                                     counts[cell['sample']]['candidate'], counts[cell['sample']]['added']))
        order = {}
        for h in header:
            m = re.match(r'##contig=<ID=([^,>]+)', h)
            if m:
                order[m.group(1)] = len(order)
        records = cell['records'] + added[cell['sample']]
        if added[cell['sample']]:
            records.sort(key=lambda r: (order.get(r[0], len(order)), r[0], int(r[1])))
        with open(os.path.join(a.out_dir, os.path.basename(cell['path'])), 'w') as out:
            out.write('\n'.join(header + [cell['chrom_line']] + ['\t'.join(r) for r in records]) + '\n')

    with open(a.summary, 'w') as out:
        out.write('sample\tpass_snvs\trescued_ptaprob\trescued_cell_filter\trescued_total\n')
        for cell in cells:
            n = counts[cell['sample']]
            n_pass = sum(cell['sample'] in v for v in anchors.values())
            out.write('%s\t%d\t%d\t%d\t%d\n' % (cell['sample'], n_pass, n['candidate'], n['added'],
                                                n['candidate'] + n['added']))
    print('ptato_clonal_rescue.py: %d sites with >= %d PASS cells; %d calls rescued' % (
        len(sites), a.min_anchors, sum(n['candidate'] + n['added'] for n in counts.values())))


if __name__ == '__main__':
    main()
