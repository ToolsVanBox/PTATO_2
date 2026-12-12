#!/usr/bin/env python3
"""
ptato_cnv_batch.py - combine the ptato_cnv.py results of the cells of one batch (one donor).

    ptato_cnv_batch.py --dir <folder with the per-cell outputs> --out <prefix>

Writes <out>.cnv_regions.tsv           every region of every cell: the table Dioscuri reads (--cnv-table)
       <out>.cnv_regions.filtered.tsv  long regions, and short regions shared between cells, for reports
       <out>.cnv_qc.tsv                one row per cell: CNV QC status, noise metrics and class, % of genome altered
       <out>.cnv_focal.tsv             focal amplifications: one row per locus and cell
       <out>.cnv_overview.pdf          heat map of all cells, then depth and BAF per cell (failed cells in grey)
       <out>.cnv_karyograms.pdf        one page per cell: copy number and BAF per chromosome (failed cells in grey)

Filtered table: regions of at least --min-report-mb. A shorter region is also kept (column kept_by = recurrent) when
it is shared: at least --recurrent-cells passing cells (this one included) have a region of the same kind whose two
ends are both within --recurrent-ends-kb of its ends. Regions that overlap such a region reciprocally by half or more
are kept with it. --recurrent-cells 0 turns this off. The per-cell filtered tables cannot apply this rule.

Focal amplifications (not in the region tables): in each passing cell, runs of at least --focal-min-kb where every
100 kb bin is --focal-seed copies above the local level (median of +/- 5 Mb, at least 2). Runs from all passing cells
are merged into loci; every cell is then scored at every locus (amplified: median --focal-keep copies above the local
level). --drivers (e.g. the OncoKB cancer gene list) and --genes label the loci; established amplification targets
(--amp-targets) come first; plot labels use genes wholly inside the locus, the table lists all (partial marked).
A cell's amplification is confirmed (column call; since 2026-12-12) when at least --focal-min-cells passing cells are
amplified at the locus (call = recurrent), or, in fewer cells, when the locus overlaps an amplification target and
the cell is --focal-target-keep copies above the local level (call = target: extrachromosomal amplifications of e.g.
PDGFRA or MYCN can differ between cells). Other amplified cells get call = unconfirmed: kept in cnv_focal.tsv, but
left out of the QC column focal_amplifications, the plots and the log (in single cells, most such loci are PTA
amplification noise or segmental duplications). Not validated against another method.

Sex chromosomes: as called per cell (ptato_cnv.py --sex; column sex of cnv_qc.tsv). On male X / Y the expected level
is 1 copy (karyogram dotted line, focal amplification baseline). A warning is printed when the cells disagree on sex.

Noise (reported only, does not change which calls are used; autosomes only): cov_sd = s.d. of the 100 kb depth (before
re-centring, 1 = two copies) outside the long regions; baf_sd = s.d. of the BAF deviation of balanced bins; gene_density_rho = mean
per-chromosome rank correlation of smoothed depth and gene count. noise_class from cov_sd: the cut for Fail is the 90th
percentile of cov_sd and that for Intermediate the 70th, each held within a fixed range. Cells of other batches can be
added to the percentiles with --qc-reference (their cnv_qc.tsv files).

Failed cells (CNV QC): their own calls are not trustworthy. A part of them is kept ("rescued", column source =
batch_support) where at least --min-support cells that pass have a region of at least --min-report-mb of the same
kind (allele loss, or gain) at that place. Private events of a failed cell are lost. --min-support 0 turns this off.
"""
import argparse
import csv
import glob
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ptato_cnv as cnv  # noqa: E402

COLUMNS = cnv.COLUMNS + ['source', 'kept_by']


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write_tsv(path, rows, columns):
    with open(path, 'w') as f:
        f.write('\t'.join(columns) + '\n')
        for r in rows:
            f.write('\t'.join(str(r.get(c, 'NA')) for c in columns) + '\n')


def merge(intervals):
    out = []
    for s, e in sorted(intervals):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def supported_mask(passing, min_support):
    """{(chrom, loh): [[start, end]]} covered by the regions of at least min_support passing cells."""
    changes = {}
    for rows in passing:
        per_cell = {}
        for r in rows:
            per_cell.setdefault((r['chrom'], r['loh']), []).append((int(r['start']), int(r['end'])))
        for key, iv in per_cell.items():
            for s, e in merge(iv):
                changes.setdefault(key, []).extend([(s, 1), (e + 1, -1)])
    mask = {}
    for key, ch in changes.items():
        depth, start = 0, None
        for pos, step in sorted(ch):
            depth += step
            if depth >= min_support and start is None:
                start = pos
            elif depth < min_support and start is not None:
                mask.setdefault(key, []).append([start, pos - 1])
                start = None
        mask[key] = merge([tuple(x) for x in mask.get(key, [])])
    return mask


def rescue(rows, mask, min_bp):
    """The parts of a failed cell's regions inside the supported mask (pieces shorter than min_bp dropped)."""
    out = []
    for r in rows:
        for s, e in mask.get((r['chrom'], r['loh']), []):
            a, b = max(s, int(r['start'])), min(e, int(r['end']))
            if b - a + 1 >= min_bp:
                out.append(dict(r, start=a, end=b, source='batch_support', n_bins='NA', n_sites='NA'))
    return out


def reciprocal(a, b):
    """Overlap as a share of the longer of two units; 0 if the kind or chromosome differs."""
    if a[0] != b[0]:
        return 0.0
    return max(0, min(a[2], b[2]) - max(a[1], b[1]) + 1) / max(a[2] - a[1] + 1, b[2] - b[1] + 1)


def recurrent_units(units, min_cells, max_end_diff, max_bp):
    """units: {cell: region_units}. -> {cell: set of unit numbers} of the units shorter than max_bp that are shared:
    seeds have both ends within max_end_diff of a unit in each of at least min_cells - 1 other cells; units that
    overlap a seed reciprocally by half or more are added."""
    short = {c: [(i, u) for i, u in enumerate(v) if u[2] - u[1] + 1 < max_bp] for c, v in units.items()}

    def same_ends(a, b):
        return a[0] == b[0] and abs(a[1] - b[1]) <= max_end_diff and abs(a[2] - b[2]) <= max_end_diff

    seeds = [u for c, v in short.items() for _, u in v
             if 1 + sum(any(same_ends(u, x) for x in units[o]) for o in units if o != c) >= min_cells]
    return {c: {i for i, u in v if any(reciprocal(u, s) >= 0.5 for s in seeds)} for c, v in short.items()}


def select_filtered(cells, min_bp, min_cells, max_end_diff):
    """Set c['shown'] and c['sized'] (long regions only) of the passing cells."""
    passing = {i: c for i, c in enumerate(cells) if c['status'] == 'PASS'}
    units = {i: cnv.region_units(c['table']) for i, c in passing.items()}
    shared = recurrent_units(units, min_cells, max_end_diff, min_bp) if min_cells > 0 else {}
    for i, c in passing.items():
        why = {}
        for n, (_, s, e, members) in enumerate(units[i]):
            if e - s + 1 >= min_bp:
                why.update({m: 'size' for m in members})
            elif n in shared.get(i, ()):
                why.update({m: 'recurrent' for m in members})
        c['shown'] = [dict(r, kept_by=why[m]) for m, r in enumerate(c['table']) if m in why]
        c['sized'] = [r for r in c['shown'] if r['kept_by'] == 'size']


def site_matrix(texts):
    """The comma-separated BAF values of the bins as a NaN padded array."""
    values = [[] if t in ('NA', '') else [float(x) for x in t.split(',')] for t in texts]
    out = np.full((len(values), max([len(x) for x in values] + [1])), np.nan)
    for i, x in enumerate(values):
        out[i, :len(x)] = x
    return out


def load_bins(path):
    arms = {}
    for r in read_tsv(path):
        arms.setdefault((cnv.bare(r['chrom']), r['arm']), []).append(r)
    out = []
    for (chrom, arm), v in arms.items():
        num = lambda k: np.array([np.nan if r[k] == 'NA' else float(r[k]) for r in v])
        out.append({'chrom': chrom, 'arm': arm, 'start': num('start').astype(np.int64),
                    'end': num('end').astype(np.int64), 'depth': num('depth_cn'), 'baf': num('baf_dev'),
                    'loh': np.array([r['loh_state'] == 'LOH' for r in v]),
                    'vaf': site_matrix([r.get('baf_values', 'NA') for r in v]),
                    'hap': np.array([np.nan if r.get('hap_baf', 'NA') == 'NA' else float(r['hap_baf']) for r in v]),
                    'ploidy': int(v[0].get('ploidy') or 2)})
    return out


def overview(path, cells, title, loci=(), lines=None):
    """cells: [dict(sample, status, arms, shown, reason, focal, info)] in the order to draw."""
    plt = cnv.pyplot()
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.patches import Patch, Rectangle
    from matplotlib.lines import Line2D

    lengths = {}
    for c in cells:
        for a in c['arms']:
            lengths[a['chrom']] = max(lengths.get(a['chrom'], 0), int(a['end'].max()))
    offset, total = cnv.genome_axis(lengths)
    failed_colour = {'loss': '#7f7f7f', 'cnLOH': '#bdbdbd', 'gain': '#4d4d4d'}
    with PdfPages(path) as pdf:
        # heat maps, 60 cells per page
        for first in range(0, len(cells), 60):
            page = cells[first:first + 60]
            height = max(4.0, 0.2 * len(page) + 2.0)
            fig, ax = plt.subplots(figsize=(16, height))
            for row, c in enumerate(page):
                for r in c['shown']:
                    chrom = cnv.bare(r['chrom'])
                    colours = cnv.CLASS_COLOURS if c['status'] == 'PASS' else failed_colour
                    ax.add_patch(Rectangle(((offset[chrom] + int(r['start'])) / 1e6, row + 0.08),
                                           (int(r['end']) - int(r['start']) + 1) / 1e6, 0.84,
                                           color=colours[r['event']], lw=0))
            for row, c in enumerate(page):
                for locus in c['focal']:
                    ax.plot((offset[locus['chrom']] + (locus['start'] + locus['end']) / 2) / 1e6, row + 0.5, '*',
                            ms=9, color=FOCAL_RED if c['status'] == 'PASS' else '#555555', mec='#000000', mew=0.4)
            ax.set_xlim(0, total / 1e6)
            ax.set_ylim(len(page), 0)
            for chrom in offset:
                ax.axvline(offset[chrom] / 1e6, color='#000000', lw=0.4)
            ends = list(offset.values())[1:] + [total]
            ax.set_xticks([(offset[ch] + e) / 2e6 for ch, e in zip(offset, ends)])
            ax.set_xticklabels(list(offset), fontsize=8)
            ax.set_xlabel('Chromosome')
            ax.set_yticks(np.arange(len(page)) + 0.5)
            ax.set_yticklabels(['%s%s' % (c['sample'], '' if c['status'] == 'PASS' else '  (QC FAIL)') for c in page],
                               fontsize=8, family='monospace')
            for sp in ax.spines.values():
                sp.set_color('#000000')
                sp.set_linewidth(1.3)
            ax.tick_params(color='#000000', width=1.3)
            for locus in loci:
                ax.annotate(locus['label'], ((offset[locus['chrom']] + (locus['start'] + locus['end']) / 2) / 1e6, 0),
                            xytext=(0, 3), textcoords='offset points', ha='center', va='bottom', fontsize=8,
                            color=FOCAL_RED)
            ax.set_title(title, loc='left', fontsize=11, pad=34)
            ax.legend(handles=cnv.legend_handles() + [Patch(color='#bdbdbd', label='Cell failing QC (greys)'),
                      Line2D([], [], ls='', marker='*', ms=9, color=FOCAL_RED, mec='#000000', mew=0.4,
                             label='Focal amplification')],
                      loc='lower right', bbox_to_anchor=(1, 1.04), ncol=5, frameon=False, fontsize=9)
            fig.tight_layout()
            pdf.savefig(fig, dpi=200)
            plt.close(fig)
        # profiles, 4 cells per page
        for first in range(0, len(cells), 4):
            page = cells[first:first + 4]
            fig = plt.figure(figsize=(16, 15))
            outer = fig.add_gridspec(4, 1, hspace=0.38, left=0.05, right=0.99, top=0.96, bottom=0.03)
            for slot, c in enumerate(page):
                inner = outer[slot].subgridspec(2, 1, hspace=0.08)
                axes = [fig.add_subplot(inner[0]), fig.add_subplot(inner[1])]
                ok = c['status'] == 'PASS'
                cnv.draw_profile(axes, c['arms'], c['shown'], offset, total, '#000000' if ok else '#9a9a9a',
                                 lines=lines)
                for locus in c['focal']:
                    x = (offset[locus['chrom']] + (locus['start'] + locus['end']) / 2) / 1e6
                    axes[0].plot(x, 4.55, '*', ms=10, color=FOCAL_RED if ok else '#555555', mec='#000000', mew=0.4)
                    axes[0].annotate(locus['label'], (x, 4.55), xytext=(7, 0), textcoords='offset points', va='center',
                                     fontsize=8, color=FOCAL_RED if ok else '#555555')
                axes[0].tick_params(labelbottom=False)
                head = c['sample'] if ok else ('%s    CNV QC FAIL: %s. Shaded: regions supported by other cells only'
                                               % (c['sample'], c['reason']))
                axes[0].set_title(head + '\n' + header_metrics(c), loc='left', fontsize=9)
            axes[1].set_xlabel('Chromosome', fontsize=9)
            fig.legend(handles=cnv.legend_handles(), loc='upper right', ncol=3, frameon=False, fontsize=9)
            pdf.savefig(fig, dpi=200)
            plt.close(fig)


# genes whose amplification is an established event in cancer (general literature, e.g. pan-cancer copy-number studies);
# used to put them first in the labels. Extend or replace with --amp-targets.
AMPLIFICATION_TARGETS = ('MYC MYCN MYCL MCL1 BCL2L1 MDM2 MDM4 CCND1 CCNE1 CDK4 CDK6 EGFR ERBB2 MET FGFR1 FGFR2 KRAS '
                         'PIK3CA PDGFRA KIT TERT SOX2 NKX2-1 AR KMT2A ERG ETS2 MECOM MYB REL BCL11A JAK2 CD274 PDCD1LG2 '
                         'ABL1 FLT3')


def read_genes(path):
    """{chrom: [(start, end, name)]} from a BED file (chrom, start, end, name) or a table name, chrom, start, end."""
    out = {}
    with cnv.opener(path) as f:
        for line in f:
            p = line.split()
            if len(p) < 4 or line.startswith('#'):
                continue
            if p[1].isdigit() and p[2].isdigit():
                chrom, start, end, name = p[0], p[1], p[2], p[3]
            elif p[2].isdigit() and p[3].isdigit():
                name, chrom, start, end = p[:4]
            else:
                continue
            out.setdefault(cnv.bare(chrom), []).append((int(start), int(end), name))
    return out


def read_drivers(path):
    """{gene: type} from a table with a gene symbol column, e.g. the OncoKB cancer gene list."""
    rows = read_tsv(path)
    symbol = next((k for k in ('Hugo Symbol', 'Gene Symbol', 'gene') if rows and k in rows[0]), None)
    if symbol is None:
        sys.exit('ptato_cnv_batch: %s has no column "Hugo Symbol", "Gene Symbol" or "gene"' % path)
    return {r[symbol]: r.get('Gene Type', '') for r in rows}


def read_amp_genes(path):
    """Genes known to be amplified in cancer, from a downloaded table: the COSMIC Cancer Gene Census (rows whose
    mutation types include A = amplification), any tab- or comma-separated table with a column "gene", "Gene Symbol" or
    "GENE_SYMBOL", or one gene symbol per line."""
    with cnv.opener(path) as f:
        lines = [x.rstrip('\r\n') for x in f if x.strip() and not x.startswith('#')]
    if not lines:
        sys.exit('ptato_cnv_batch: %s is empty' % path)
    sep = '\t' if '\t' in lines[0] else ','
    rows = list(csv.reader(lines, delimiter=sep))
    head = [h.strip().lower().replace('_', ' ') for h in rows[0]]
    symbol = next((head.index(k) for k in ('gene symbol', 'gene') if k in head), None)
    if symbol is None:
        if len(head) > 1:
            sys.exit('ptato_cnv_batch: %s has no column "gene", "Gene Symbol" or "GENE_SYMBOL"' % path)
        return {r[0].strip() for r in rows}
    kind = head.index('mutation types') if 'mutation types' in head else None
    genes = {r[symbol].strip() for r in rows[1:] if len(r) > symbol and r[symbol].strip()
             and (kind is None or 'A' in [x.strip() for x in r[kind].replace(';', ',').split(',')])}
    if not genes:
        sys.exit('ptato_cnv_batch: no amplified genes found in %s' % path)
    return genes


def local_level(depth, half=50, floor=2.0):
    """Per bin: median depth of the surrounding +/- half bins, at least floor copies (the expected copy number)."""
    out = np.full(len(depth), float(floor))
    for i in range(len(depth)):
        w = depth[max(0, i - half):i + half + 1]
        if np.isfinite(w).any():
            out[i] = max(float(floor), np.nanmedian(w))
    return out


def focal_loci(cells, seed, min_bp):
    """Loci [(chrom, start, end)] of high-level runs found in passing cells, merged across cells."""
    found = []
    for c in cells:
        if c['status'] != 'PASS':
            continue
        for a in c['arms']:
            high = np.nonzero(np.nan_to_num(a['depth']) >= local_level(a['depth'], floor=a['ploidy']) + seed)[0]
            for run in np.split(high, np.nonzero(np.diff(high) > 1)[0] + 1):
                if len(run) and a['end'][run[-1]] - a['start'][run[0]] + 1 >= min_bp:
                    found.append((a['chrom'], int(a['start'][run[0]]), int(a['end'][run[-1]])))
    loci = []
    for chrom, s, e in sorted(found, key=lambda x: (cnv.CHROMOSOMES.index(x[0]), x[1])):
        if loci and loci[-1][0] == chrom and s <= loci[-1][2] + 200000:
            loci[-1][2] = max(loci[-1][2], e)
        else:
            loci.append([chrom, s, e])
    return [tuple(x) for x in loci]


def score_locus(arms, chrom, start, end, flank=5000000):
    """(median copy number in the locus, local level from the flanks) of one cell; None without data."""
    inside, around, floor = [], [], 2.0
    for a in arms:
        if a['chrom'] != chrom:
            continue
        floor = float(a['ploidy'])
        hit = (a['end'] >= start) & (a['start'] <= end)
        near = ~hit & (a['end'] >= start - flank) & (a['start'] <= end + flank)
        inside += list(a['depth'][hit & np.isfinite(a['depth'])])
        around += list(a['depth'][near & np.isfinite(a['depth'])])
    if not inside:
        return None
    return float(np.median(inside)), max(floor, float(np.median(around))) if around else floor


def label_genes(genes, drivers, targets, chrom, start, end):
    """(amplification targets, other oncogenes, number of genes) overlapping the locus; a gene reaching outside the
    locus is marked (partial)."""
    here = [(s, e, n) for s, e, n in genes.get(chrom, []) if e >= start and s <= end]
    named = [(n, n if s >= start and e <= end else n + ' (partial)') for s, e, n in sorted(here)]
    first = [text for n, text in named if n in targets]
    onco = [text for n, text in named if n not in targets and 'ONCOGENE' in drivers.get(n, '')]
    return list(dict.fromkeys(first)), list(dict.fromkeys(onco)), len({n for _, _, n in here})


def focal_table(cells, genes, drivers, targets, seed, keep, min_bp, min_cells=2, target_keep=3.0):
    """Confirmed loci with labels, and one table row per locus and cell (all loci). Sets c['focal'] = confirmed
    loci of the cell (see the module notes: recurrent in min_cells passing cells, or an amplification target at
    target_keep copies above the local level)."""
    rows, loci = [], []
    for c in cells:
        c['focal'] = []
    for number, (chrom, start, end) in enumerate(focal_loci(cells, seed, min_bp), 1):
        first, onco, n_genes = label_genes(genes, drivers, targets, chrom, start, end)
        names = [n for n in first + onco if not n.endswith('(partial)')][:3]     # plots: genes wholly inside
        locus = {'locus': 'FA%d' % number, 'chrom': chrom, 'start': start, 'end': end,
                 'label': ', '.join(names) or 'chr%s: %.0f Mb' % (chrom, start / 1e6)}
        mine, scores = [], []
        for c in cells:
            score = score_locus(c['arms'], chrom, start, end)
            amplified = bool(score) and score[0] >= score[1] + keep
            scores.append(score)
            mine.append({'locus': locus['locus'], 'chrom': chrom, 'start': start, 'end': end, 'sample': c['sample'],
                         'qc_status': c['status'], 'median_cn': '%.2f' % score[0] if score else 'NA',
                         'local_level': '%.2f' % score[1] if score else 'NA', 'amplified': 'yes' if amplified else 'no',
                         'amp_targets': ';'.join(first) or 'NA', 'oncogenes': ';'.join(onco) or 'NA',
                         'n_genes': n_genes if genes else 'NA'})
        count = sum(r['amplified'] == 'yes' and r['qc_status'] == 'PASS' for r in mine)
        for c, row, score in zip(cells, mine, scores):
            if row['amplified'] != 'yes':
                row['call'] = 'no'
            elif count >= min_cells:
                row['call'] = 'recurrent'
            elif first and score[0] >= score[1] + target_keep:
                row['call'] = 'target'
            else:
                row['call'] = 'unconfirmed'
            if row['call'] in ('recurrent', 'target'):
                c['focal'].append(locus)
        rows += [dict(r, passing_cells_amplified=count) for r in mine]
        if any(r['call'] in ('recurrent', 'target') for r in mine):
            loci.append(locus)
    return loci, rows


def smooth(values, window=51):
    """Moving mean over a centred window, ignoring missing values; NaN within half a window of the ends."""
    out = np.full(len(values), np.nan)
    half = window // 2
    for i in range(half, len(values) - half):
        w = values[i - half:i + half + 1]
        if np.isfinite(w).any():
            out[i] = np.nanmean(w)
    return out


def gene_density_rho(arms, genes):
    """Mean over chromosomes of the rank correlation between smoothed depth and smoothed gene count per bin."""
    per_chrom = {}
    for a in arms:
        starts = np.sort(np.array([s for s, _, _ in genes.get(a['chrom'], [])], np.int64))
        count = (np.searchsorted(starts, a['end'], 'right') - np.searchsorted(starts, a['start'], 'left')).astype(float)
        x, y = per_chrom.setdefault(a['chrom'], ([], []))
        x.append(smooth(a['depth']))
        y.append(smooth(count))
    values = []
    for x, y in per_chrom.values():
        x, y = np.concatenate(x), np.concatenate(y)
        ok = np.isfinite(x) & np.isfinite(y)
        if ok.sum() > 20:
            rank = lambda v: np.unique(v, return_inverse=True)[1].astype(float)
            rx, ry = rank(x[ok]), rank(y[ok])
            if rx.std() and ry.std():
                values.append(np.corrcoef(rx, ry)[0, 1])
    return float(np.mean(values)) if values else None


def metrics(c, genes):
    """Noise metrics (autosomes, so cells of either sex compare) and the share of the genome in each class of region
    (all chromosomes called)."""
    ok = c['status'] == 'PASS'
    depth, baf, kinds, auto = [], [], [], []
    for a in c['arms']:
        mid = (a['start'] + a['end']) // 2
        kind = np.full(len(mid), '', dtype=object)
        for r in c['shown']:
            if cnv.bare(r['chrom']) == a['chrom']:
                kind[(mid >= int(r['start'])) & (mid <= int(r['end']))] = r['event']
        depth.append(a['depth'])
        if a['chrom'] in cnv.AUTOSOMES:
            baf.append(a['baf'][~a['loh']])
        auto.append(np.full(len(mid), a['chrom'] in cnv.AUTOSOMES))
        kinds.append(kind)
    depth, baf, kinds, auto = np.concatenate(depth), np.concatenate(baf), np.concatenate(kinds), np.concatenate(auto)
    covered = np.isfinite(depth)
    use = covered & auto & ((kinds == '') if ok else True)  # the regions of a failed cell are not its own result
    rescale = float(c['info']['depth_rescale'])
    out = {'cov_sd': '%.3f' % np.std(depth[use] * rescale / 2) if use.sum() > 1 else 'NA',
           'baf_sd': '%.3f' % np.nanstd(baf) if np.isfinite(baf).sum() > 1 else 'NA'}
    rho = gene_density_rho([a for a in c['arms'] if a['chrom'] in cnv.AUTOSOMES], genes) if genes else None
    out['gene_density_rho'] = 'NA' if rho is None else '%.2f' % rho
    for event in cnv.CLASS_NAMES:
        out['pct_' + event] = '%.1f' % (100 * np.mean(kinds[covered] == event)) if ok else 'NA'
    out['n_regions'] = len(cnv.region_units(c['shown'])) if ok else 'NA'
    return out


def noise_classes(values, reference, quantiles, int_range, fail_range):
    """Pass / Intermediate / Fail per value; cuts = quantiles of values + reference held within fixed ranges."""
    pool = [v for v in list(values) + list(reference) if v is not None]
    if not pool:
        return ['NA'] * len(values), None
    cut_int = float(np.clip(np.quantile(pool, quantiles[0]), *int_range))
    cut_fail = float(np.clip(np.quantile(pool, quantiles[1]), *fail_range))
    return ['NA' if v is None else 'Fail' if v > cut_fail else 'Intermediate' if v > cut_int else 'Pass'
            for v in values], (cut_int, cut_fail)


def header_metrics(c):
    i = c['info']
    text = 'Noise class %s    coverage s.d. %s    BAF deviation s.d. %s' % (i['noise_class'], i['cov_sd'], i['baf_sd'])
    if i['gene_density_rho'] != 'NA':
        text += '    gene-density rho %s' % i['gene_density_rho']
    if c['status'] == 'PASS':
        text += '    genome: loss %s%%, copy-neutral LOH %s%%, gain %s%%' % (i['pct_loss'], i['pct_cnLOH'],
                                                                      i['pct_gain'])
    return text


# chromosomes per row of a karyogram page (rows of similar total length)
KARYOGRAM_ROWS = [['1', '2', '3'], ['4', '5', '6', '7'], ['8', '9', '10', '11', '12', '13'],
                  ['14', '15', '16', '17', '18', '19', '20', '21', '22'], ['X', 'Y']]
POINT_COLOURS = {'normal': '#6e6e6e', 'loss': '#2166ac', 'cnLOH': '#e69f00', 'gain': '#d6301d'}
POINT_GREYS = {'normal': '#c4c4c4', 'loss': '#4d4d4d', 'cnLOH': '#808080', 'gain': '#000000'}
CN_CEILING = 4.6        # single bins above this are drawn as triangles at the top (not a call)
FOCAL_RED = '#d7191c'


def covered_mb(rows):
    out = {}
    for r in rows:
        out[r['event']] = out.get(r['event'], 0) + (int(r['end']) - int(r['start']) + 1) / 1e6
    return out


def karyograms(path, cells, min_report_mb, lines=None):
    """One page per cell: copy number and BAF per chromosome, coloured by the region they are in."""
    plt = cnv.pyplot()
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.lines import Line2D

    lengths = {}
    for c in cells:
        for a in c['arms']:
            lengths[a['chrom']] = max(lengths.get(a['chrom'], 0), int(a['end'].max()))
    rows = [[ch for ch in row if ch in lengths] for row in KARYOGRAM_ROWS]
    rows = [row for row in rows if row]
    widest = max(sum(lengths[ch] for ch in row) for row in rows)
    with PdfPages(path) as pdf:
        for c in cells:
            ok = c['status'] == 'PASS'
            colours = POINT_COLOURS if ok else POINT_GREYS
            fig = plt.figure(figsize=(16, 2.7 * len(rows) + 1.0))
            height = fig.get_figheight()
            outer = fig.add_gridspec(len(rows), 1, hspace=0.28, left=0.045, right=0.995,
                                     top=1 - 1.05 / height, bottom=0.25 / height)
            for number, row in enumerate(rows):
                widths = [lengths[ch] for ch in row]
                spare = widest - sum(widths)
                grid = outer[number].subgridspec(2, len(row) + (spare > 0), height_ratios=[2, 1.4], hspace=0.08,
                                                 wspace=0.04, width_ratios=widths + ([spare] if spare > 0 else []))
                for col, chrom in enumerate(row):
                    top, low = fig.add_subplot(grid[0, col]), fig.add_subplot(grid[1, col])
                    regions = [r for r in c['shown'] if cnv.bare(r['chrom']) == chrom]
                    for a in c['arms']:
                        if a['chrom'] != chrom:
                            continue
                        mid = (a['start'] + a['end']) // 2
                        event = np.full(len(mid), 'normal', dtype=object)
                        for r in regions:
                            event[(mid >= int(r['start'])) & (mid <= int(r['end']))] = r['event']
                        for name, colour in colours.items():
                            m = event == name
                            high = m & (a['depth'] > CN_CEILING)
                            top.plot(mid[m & ~high] / 1e6, a['depth'][m & ~high], '.', ms=1.6, color=colour,
)
                            top.plot(mid[high] / 1e6, np.full(high.sum(), CN_CEILING - 0.12), '^', ms=3.5,
                                     color=colour)
                            position, vaf, row_of = cnv.baf_points(a)
                            s = m[row_of]
                            low.plot(position[s] / 1e6, vaf[s], '.', ms=2.8 if cnv.is_phased(c['arms']) else 1.4, mew=0,
                                     color=colour)
                    expected = max([a['ploidy'] for a in c['arms'] if a['chrom'] == chrom] or [2])
                    top.axhline(expected, color='#000000', lw=0.5, ls=':')
                    for x in (lines or {}).get(chrom, []):
                        for ax in (top, low):
                            ax.axvline(x / 1e6, color='#555555', lw=0.7, ls=(0, (3, 2)))
                    for locus in c['focal']:
                        if locus['chrom'] != chrom:
                            continue
                        x = (locus['start'] + locus['end']) / 2e6
                        colour = FOCAL_RED if ok else '#555555'
                        top.plot(x, 4.15, '*', ms=11, color=colour, mec='#000000', mew=0.5, zorder=5)
                        where = x / (lengths[chrom] / 1e6)                    # keep the label inside the panel
                        top.annotate(locus['label'], (x, 4.15), xytext=(0, -7), zorder=5, textcoords='offset points',
                                     ha='left' if where < 0.2 else 'right' if where > 0.8 else 'center', va='top',
                                     fontsize=8, color=colour, bbox=dict(fc='white', ec='none', pad=0.5))
                    top.set_title(chrom, fontsize=9, pad=2)
                    for ax, lim, ticks, label in ((top, (0, CN_CEILING), [0, 1, 2, 3, 4], 'Copy number'),
                                                  (low, (-0.06, 1.06), [0, 0.5, 1],
                                                   'Phased BAF' if cnv.is_phased(c['arms']) else 'BAF')):
                        ax.set_xlim(0, lengths[chrom] / 1e6)
                        ax.set_ylim(*lim)
                        ax.set_yticks(ticks)
                        ax.set_xticks([])
                        ax.tick_params(color='#000000', width=1.3, labelsize=8, left=col == 0, labelleft=col == 0)
                        for sp in ax.spines.values():
                            sp.set_color('#000000')
                            sp.set_linewidth(1.3)
                        if col == 0:
                            ax.set_ylabel(label, fontsize=9)
            amount = covered_mb(c['shown'])
            summary = ', '.join('%s %.0f Mb' % (name[0].lower() + name[1:], amount.get(k, 0))
                                for k, name in cnv.CLASS_NAMES.items())
            head = '%s    CNV QC %s' % (c['sample'], 'PASS' if ok else 'FAIL: ' + c['reason'])
            note = ('Coloured: regions of at least %g Mb, or shared between cells. In them: %s' % (min_report_mb, summary)
                    if ok else 'Dark greys: regions supported by other cells only. In them: %s' % summary)
            fig.text(0.045, 1 - 0.2 / height, head, fontsize=12, va='top')
            fig.text(0.045, 1 - 0.43 / height, header_metrics(c), fontsize=9, va='top')
            fig.text(0.045, 1 - 0.64 / height, note + '    Star: focal amplification. Dashed: centromere region '
                     'left out. ' + ('Phased BAF: share of reads on one haplotype per 100 kb'
                                          if cnv.is_phased(c['arms']) else
                                          'BAF: single germline het sites (up to 8 per 100 kb)'), fontsize=8, va='top')
            names = dict(normal='Not in a region', **cnv.CLASS_NAMES)
            fig.legend(handles=[Line2D([], [], ls='', marker='o', ms=6, color=colours[k], label=names[k])
                                for k in colours], loc='upper right', ncol=4, frameon=False, fontsize=9)
            pdf.savefig(fig, dpi=200)
            plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--dir', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--min-support', type=int, default=3, help='passing cells needed to rescue a region (0: off)')
    ap.add_argument('--min-report-mb', type=float, default=10.0)
    ap.add_argument('--min-rescue-mb', type=float, default=2.0)
    ap.add_argument('--recurrent-cells', type=int, default=3,
                    help='cells sharing a short region that keep it in the filtered table (0: off)')
    ap.add_argument('--recurrent-ends-kb', type=float, default=200.0,
                    help='how close both ends must be for two regions to count as shared')
    ap.add_argument('--genes', help='gene positions: BED (chrom, start, end, name) or name, chrom, start, end')
    ap.add_argument('--drivers', help='cancer gene table, e.g. the OncoKB cancer gene list (needs --genes)')
    ap.add_argument('--amp-targets', default=AMPLIFICATION_TARGETS, help='space-separated genes labelled first')
    ap.add_argument('--amp-genes', help='table of genes known to be amplified (e.g. COSMIC Cancer Gene Census); '
                                        'replaces --amp-targets')
    ap.add_argument('--focal-seed', type=float, default=1.5, help='copies above the local level to find a locus')
    ap.add_argument('--focal-keep', type=float, default=1.0, help='copies above the local level to score a cell')
    ap.add_argument('--focal-min-kb', type=float, default=500.0)
    ap.add_argument('--focal-min-cells', type=int, default=2,
                    help='passing cells amplified at a locus to confirm it (fewer: only amplification targets)')
    ap.add_argument('--focal-target-keep', type=float, default=3.0,
                    help='copies above the local level to confirm an amplification target in fewer cells')
    ap.add_argument('--qc-reference', nargs='*', default=[], help='cnv_qc.tsv files of other batches')
    ap.add_argument('--noise-quantiles', type=float, nargs=2, default=[0.7, 0.9])
    ap.add_argument('--noise-int-range', type=float, nargs=2, default=[0.25, 0.40])
    ap.add_argument('--noise-fail-range', type=float, nargs=2, default=[0.35, 0.60])
    ap.add_argument('--centromeres', help='drawn as dashed lines in the plots')
    ap.add_argument('--centromere-extension', type=int, default=1000000)
    ap.add_argument('--no-plot', action='store_true')
    args = ap.parse_args(argv)

    qc_files = sorted(glob.glob(os.path.join(args.dir, '*.cnv.qc.tsv')))
    if not qc_files:
        sys.exit('ptato_cnv_batch: no *.cnv.qc.tsv in %s' % args.dir)
    cells = []
    for q in qc_files:
        stem = q[:-len('.cnv.qc.tsv')]
        info = read_tsv(q)[0]
        ok = info['status'] == 'PASS'
        cells.append({'sample': info['sample'], 'status': info['status'], 'reason': info['reason'], 'info': info,
                      'stem': stem,
                      'all': read_tsv(stem + ('.cnv.tsv' if ok else '.cnv.lowconfidence.tsv'))})

    sexes = sorted({c['info'].get('sex', 'none') for c in cells})
    if len(sexes) > 1:
        print('WARNING: the cells of %s disagree on sex (%s): see column sex of the QC table'
              % (args.out, ', '.join(sexes)), file=sys.stderr)
    for c in cells:
        if c['status'] == 'PASS':
            c['table'] = [dict(r, source='cell') for r in c['all']]
    select_filtered(cells, args.min_report_mb * 1e6, args.recurrent_cells, args.recurrent_ends_kb * 1e3)
    passing = [c['sized'] for c in cells if c['status'] == 'PASS']          # short shared regions rescue nothing
    mask = supported_mask(passing, args.min_support) if args.min_support > 0 else {}
    full, filtered = [], []
    for c in cells:
        if c['status'] != 'PASS':
            c['table'] = rescue(c['all'], mask, args.min_rescue_mb * 1e6)
            c['shown'] = [dict(r, kept_by='size') for r in
                          cnv.region_filter(c['table'], args.min_report_mb * 1e6)]
        full += c['table']
        filtered += c['shown']
        c['info']['rescued_mb'] = 'NA' if c['status'] == 'PASS' else \
            '%.1f' % (sum(int(r['end']) - int(r['start']) + 1 for r in c['table']) / 1e6)

    write_tsv(args.out + '.cnv_regions.tsv', full, COLUMNS[:-1])
    write_tsv(args.out + '.cnv_regions.filtered.tsv', filtered, COLUMNS)
    genes = read_genes(args.genes) if args.genes else {}
    drivers = read_drivers(args.drivers) if args.drivers else {}
    for c in cells:
        c['arms'] = load_bins(c['stem'] + '.cnv.bins.tsv')
        c['info'].update(metrics(c, genes))
    reference = [float(r['cov_sd']) for path in args.qc_reference for r in read_tsv(path)
                 if r.get('cov_sd', 'NA') != 'NA' and r['sample'] not in {c['sample'] for c in cells}]
    classes, cuts = noise_classes([None if c['info']['cov_sd'] == 'NA' else float(c['info']['cov_sd']) for c in cells],
                                  reference, args.noise_quantiles, args.noise_int_range, args.noise_fail_range)
    targets = read_amp_genes(args.amp_genes) if args.amp_genes else set(args.amp_targets.split())
    loci, focal = focal_table(cells, genes, drivers, targets, args.focal_seed, args.focal_keep,
                              args.focal_min_kb * 1e3, args.focal_min_cells, args.focal_target_keep)
    for c, name in zip(cells, classes):
        c['info']['noise_class'] = name
        c['info']['focal_amplifications'] = ';'.join(x['locus'] for x in c['focal']) or 'none'
    write_tsv(args.out + '.cnv_qc.tsv', [c['info'] for c in cells], list(cells[0]['info']))
    write_tsv(args.out + '.cnv_focal.tsv', focal,
              ['locus', 'chrom', 'start', 'end', 'sample', 'qc_status', 'median_cn', 'local_level', 'amplified',
               'call', 'passing_cells_amplified', 'amp_targets', 'oncogenes', 'n_genes'])
    lines = cnv.centromere_lines(cnv.read_centromeres(args.centromeres), args.centromere_extension) \
        if args.centromeres else None
    if not args.no_plot:
        order = sorted(cells, key=lambda c: (c['status'] != 'PASS', c['sample']))
        overview(args.out + '.cnv_overview.pdf', order,
                 'Copy number and LOH, %d cells (regions of at least %g Mb, or shared between cells)'
                 % (len(cells), args.min_report_mb), loci, lines)
        karyograms(args.out + '.cnv_karyograms.pdf', order, args.min_report_mb, lines)
    n_fail = sum(c['status'] != 'PASS' for c in cells)
    if cuts:
        print('noise class: Intermediate above cov_sd %.3f, Fail above %.3f (%d cells in the percentiles)'
              % (cuts[0], cuts[1], len(cells) + len(reference)))
    n_unconfirmed = len({r['locus'] for r in focal}) - len(loci)
    print('%d unconfirmed focal amplification loci (fewer than %d cells, no amplification target; in cnv_focal.tsv '
          'only, call = unconfirmed)' % (n_unconfirmed, args.focal_min_cells))
    print('%d confirmed focal amplification loci: %s' % (len(loci), '; '.join(
        '%s chr%s:%.1f-%.1f %s' % (x['locus'], x['chrom'], x['start'] / 1e6, x['end'] / 1e6, x['label']) for x in loci)
        or 'none'))
    print('%d cells (%d failing CNV QC), %d regions, %d in the filtered table (%d as recurrent)'
          % (len(cells), n_fail, len(full), len(filtered), sum(r['kept_by'] == 'recurrent' for r in filtered)))


if __name__ == '__main__':
    main()
