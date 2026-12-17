#!/usr/bin/env python3
"""
ptato_cnv.py - copy-number / LOH regions of one PTA single cell, from read depth and germline-het BAF.

Needs no structural-variant calls. Writes the table Dioscuri reads with --cnv-table.

  depth  COBALT 1 kb read counts of the cell, divided by the PTA panel of normals (--cobalt + --pon), or the
         already normalised v1 file (--depth, *.readcounts.filtered.1kb.txt)
  BAF    germline heterozygous SNP sites (--baf-sites, tab-separated with header):
           chromosome position normal_ref normal_alt cell_ref cell_alt   (the normal-het filters are applied here), or
           chromosome position VAF                                       (already filtered, e.g. v1 *.baf.filtered.txt)
         both with an optional column alt_hap (1 / 2: haplotype of the alternative allele); or, as in the pipeline,
         --germline-vcf + --normal-sample (allele depths) with --phased-vcf (SHAPEIT, the normal's haplotypes)

Method (autosomes):
  1. 100 kb bins: median copy number, median |0.5 - VAF|. Bins break into chromosome arms.
  2. BAF: two-state hidden Markov model per arm (balanced / LOH); the state levels are estimated from the cell.
  3. Depth is re-centred so that the balanced bins have a median of 2 copies.
  4. Depth: hidden Markov model per arm over copy number 0, 1, 2, 3, 4 (independent of the LOH states of step 2).
     With phased data every bin also has a haplotype BAF: the share of reads on haplotype 1, summed over its sites.
     |haplotype BAF - 0.5| is near 0 where both haplotypes are equally present, near 1/6 at 2:1 (gain) and near 0.5
     with LOH. In step 2 it is averaged with the unphased evidence (--phase-loh-weight); outside LOH it is added to
     the evidence for the copy-number states (--phase-weight). Without phased data both steps are unchanged.
  5. Each bin is classified from its two states:
       LOH and copy number 2      -> cnLOH
       LOH and copy number 0 / 1  -> loss
       LOH and copy number >= 3   -> gain (with LOH)
       balanced and >= 3          -> gain
       balanced and 0 / 1         -> not called (low depth without allele loss; listed in the bins file)
     Phased data only: a gain whose haplotypes are balanced and whose depth is below 3.5 copies is not called either
     (high_depth_unconfirmed in the bins file).
     An LOH run is kept or dropped as a whole (--min-loh-mb), so a depth change inside it never removes part of it.
  The model's levels (BAF, haplotype BAF, depth centre and noise) and the cell QC come from the autosomes only.

Sex chromosomes (--sex auto, the default; the pseudo-autosomal regions PAR1 / PAR2 are left out):
  The sex comes from the normal alone, so every cell of a donor gets the same one: sites heterozygous in the normal
  (normal depth and VAF filters only, not the cell's coverage) per Mb on X outside the PARs, relative to the
  autosomes (about 0.6 in a female, near 0 in a male). female >= --female-het-ratio; male <= --male-het-ratio. The
  cell's X depth plays no part (since 2026-12-12; before, a male cell with a gained X became 'unknown' and its X / Y
  were left out). unknown, and X / Y left out (as with --sex none): a ratio between the two limits, fewer than
  MIN_X_RECORDS records on X in the site input (no X data: a ratio of 0 would otherwise look male) or no X depth.
  --sex male / female sets it.
  female: X is modelled like an autosome (2 copies, BAF and LOH); Y is left out.
  male:   X and Y have one copy and no het sites, so depth only: copy number 0, 1, 2, 3, 4 with 1 expected; a run of
          0 is a loss, of 2 or more a gain, if at least --min-haploid-mb long. No cnLOH can be seen. Their rows have
          loh = yes (one haplotype only), so Dioscuri still marks the region (it ignores 2 copies without LOH).
  The PTA panel of normals is male (--pon-sex male): its X and Y counts are doubled before the comparison, as v1's
  /2 on the X / Y ratio. The v1 depth file (--depth) is already corrected that way.

Outputs: <out>.cnv.tsv          every region (Dioscuri --cnv-table format)
         <out>.cnv.filtered.tsv rows of regions of at least --min-report-mb (adjacent pieces joined); for reports
         <out>.cnv.bins.tsv, <out>.cnv.qc.tsv, <out>.cnv.pdf (unless --no-plot; shades the filtered regions)
A cell that fails QC gets header-only tables; its calls are in <out>.cnv.lowconfidence.tsv. ptato_cnv_batch.py
combines the cells of a batch and can recover regions of failed cells that other cells support.
Needs numpy; matplotlib for the plot.
"""
import argparse
import gzip
import math
import os
import sys

import numpy as np

VERSION = '0.3.1'
AUTOSOMES = [str(i) for i in range(1, 23)]
SEX_CHROMOSOMES = ['X', 'Y']
CHROMOSOMES = AUTOSOMES + SEX_CHROMOSOMES
# GRCh38 pseudo-autosomal regions (1-based, inclusive): two copies in both sexes, reads split between X and Y
PAR = {'X': [(10001, 2781479), (155701383, 156030895)], 'Y': [(10001, 2781479), (56887903, 57217415)]}
X_OUTSIDE_PAR_BP = PAR['X'][1][0] - PAR['X'][0][1] - 1
MIN_X_RECORDS = 100     # records on X (PARs included) in the site input below which the sex is not decided
PON_COPIES = {'male': {'X': 1, 'Y': 1}, 'female': {'X': 2, 'Y': 0}}     # copies of X / Y in the panel of normals
CN_STATES = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
COLUMNS = ['sample', 'chrom', 'start', 'end', 'copy_number', 'loh', 'event', 'depth_cn', 'baf_dev', 'phased_dev', 'n_bins',
           'n_sites']


# ------------------------------------------------------------------------------------------------ input

def opener(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def bare(chrom):
    return chrom[3:] if chrom.startswith('chr') else chrom


def read_columns(path, wanted, chromosomes=AUTOSOMES):
    """{chrom (without 'chr'): [rows of the wanted columns]} for the chromosomes asked for; and the prefix used."""
    data, prefix = {}, ''
    with opener(path) as f:
        head = f.readline().rstrip('\r\n').split('\t')
        missing = [c for c in wanted if c not in head]
        if missing:
            sys.exit('ptato_cnv: %s lacks the column(s) %s' % (path, ', '.join(missing)))
        ci = head.index('chromosome')
        idx = [head.index(c) for c in wanted]
        for line in f:
            p = line.rstrip('\r\n').split('\t')
            chrom = bare(p[ci])
            if chrom not in chromosomes:
                continue
            if p[ci] != chrom:
                prefix = 'chr'
            data.setdefault(chrom, []).append([p[i] for i in idx])
    return data, prefix


def header_of(path):
    with opener(path) as f:
        return f.readline().rstrip('\r\n').split('\t')


def read_centromeres(path):
    """{chrom: (start, end)} spanning every interval of the chromosome. Reads a UCSC centromere table (bin, chrom,
    start, end, name) or a CSV with the columns chrom, left.base, right.base (cytoband centromere regions)."""
    out = {}
    with opener(path) as f:
        for line in f:
            if line.startswith('#') or line.startswith('chrom,') or not line.strip():
                continue
            if '\t' in line:
                p = line.rstrip('\n').split('\t')[1:4]
            else:
                p = line.strip().split(',')[:3]
            chrom, start, end = bare(p[0]), int(p[1]), int(p[2])
            a, b = out.get(chrom, (start, end))
            out[chrom] = (min(a, start), max(b, end))
    return out


def in_centromere(chrom, starts, ends, centromeres, extension):
    if chrom not in centromeres:
        return np.zeros(len(starts), bool)
    a, b = centromeres[chrom]
    return (starts <= b + extension) & (ends >= a - extension)


def in_par(chrom, starts, ends):
    """True where [start, end] overlaps a pseudo-autosomal region (X and Y only)."""
    out = np.zeros(len(starts), bool)
    for a, b in PAR.get(chrom, ()):
        out |= (starts <= b) & (ends >= a)
    return out


def centromere_lines(centromeres, extension):
    """{chrom: [positions]}: the edges of the excluded centromere regions, for plots. Only the long-arm edge on the
    acrocentric chromosomes, which have no short-arm data."""
    out = {}
    for c, (a, b) in centromeres.items():
        out[c] = ([] if c in ('13', '14', '15', '21', '22') else [max(0, a - extension)]) + [b + extension]
    return out


def depth_from_cobalt(cobalt, pon, centromeres, extension, low_q, high_q, pon_sex='male'):
    """The v1 normalisation (Filter_COBALT.R): scale to the panel's autosomal total, divide by the panel mean per
    1 kb bin; drop bins with an extreme panel mean and bins at the centromeres. -> {chrom: (pos, copy number)}, prefix
    X and Y: the quantile limits come from the unscaled panel (as in v1, so the autosomal bins are unchanged); then the
    panel mean is scaled to two copies (a male panel has one), so 2 = two copies as on the autosomes. PAR bins are
    dropped. A female panel has no Y."""
    everything = CHROMOSOMES
    cell, prefix = read_columns(cobalt, ['position', 'tumorReadCount'], everything)
    panel, _ = read_columns(pon, ['position', 'mean'], everything)
    cell = {c: np.array(v, float) for c, v in cell.items()}
    panel = {c: np.array(v, float) for c, v in panel.items()}
    shared = [c for c in everything if c in cell and c in panel]
    autosomes = [c for c in shared if c in AUTOSOMES]
    if not autosomes:
        sys.exit('ptato_cnv: no autosome shared by the COBALT file and the panel of normals')
    factor = sum(cell[c][:, 1].sum() for c in autosomes) / sum(panel[c][:, 1].sum() for c in autosomes)
    merged = {}
    for c in shared:
        _, i, j = np.intersect1d(cell[c][:, 0], panel[c][:, 0], return_indices=True)
        merged[c] = (cell[c][i, 0].astype(np.int64), cell[c][i, 1], panel[c][j, 1])
    means = np.concatenate([merged[c][2] for c in shared])
    lo, hi = np.quantile(means, [low_q, high_q])
    out = {}
    for c in shared:
        copies = 2 if c in AUTOSOMES else PON_COPIES[pon_sex][c]
        if not copies:
            continue
        pos, count, mean = merged[c]
        scaled = mean * 2.0 / copies
        keep = (scaled >= lo) & (scaled <= hi) & (mean > 0) & ~in_centromere(c, pos, pos + 999, centromeres, extension)
        if c in SEX_CHROMOSOMES:
            keep &= ~in_par(c, pos, pos + 999)
        out[c] = (pos[keep], 2.0 * count[keep] / factor / scaled[keep])
    return out, prefix


def depth_from_v1(path, centromeres, extension):
    """v1's normalised depth: X and Y already corrected for the male panel (Filter_COBALT.R halves their ratio)."""
    rows, prefix = read_columns(path, ['position', 'filteredReadCount', 'FILTER'], CHROMOSOMES)
    out = {}
    for c, v in rows.items():
        keep = [r for r in v if r[2] == 'PASS']
        pos, value = np.array([int(r[0]) for r in keep], np.int64), 2.0 * np.array([float(r[1]) for r in keep])
        outside = ~in_centromere(c, pos, pos + 999, centromeres, extension) & ~in_par(c, pos, pos + 999)
        out[c] = (pos[outside], value[outside])
    return out, prefix


def baf_sites(path, centromeres, args):
    """{chrom: (pos, VAF, depth, phase)} at germline heterozygous sites. phase: +1 the alternative allele is on
    haplotype 1, -1 on haplotype 2, 0 not phased."""
    head = header_of(path)
    out = {}
    evidence = {'x_records': 0, 'normal_het': {}}
    phase_of = {'1': 1, '2': -1}                               # optional column alt_hap: haplotype of the alternative allele
    extra = ['alt_hap'] if 'alt_hap' in head else []
    if 'VAF' in head:
        depth_column = ['DP_Sample'] if 'DP_Sample' in head else []
        rows, _ = read_columns(path, ['position', 'VAF'] + depth_column + extra, CHROMOSOMES)
        for c, v in rows.items():
            v = [r for r in v if r[1] not in ('NA', 'NaN')]
            pos, vaf = np.array([int(r[0]) for r in v], np.int64), np.array([float(r[1]) for r in v])
            dp = np.array([float(r[2]) for r in v]) if depth_column else np.ones(len(v))
            hap = np.array([phase_of.get(r[-1], 0) if extra else 0 for r in v], np.int8)
            keep = ~in_centromere(c, pos, pos, centromeres, args.centromere_extension) & ~in_par(c, pos, pos)
            out[c] = (pos[keep], vaf[keep], dp[keep], hap[keep])
            evidence['normal_het'][c] = pos[keep]
            if c == 'X':
                evidence['x_records'] = len(v)
        return out, evidence                                  # normal-het and depth filters already applied upstream
    rows, _ = read_columns(path, ['position', 'normal_ref', 'normal_alt', 'cell_ref', 'cell_alt'] + extra, CHROMOSOMES)
    for c, v in rows.items():
        a = np.array([[0 if x in ('.', 'NA', '') else int(x) for x in r[:5]] for r in v], np.int64)
        hap = np.array([phase_of.get(r[5], 0) if extra else 0 for r in v], np.int8)
        out[c] = het_sites(c, *a.T, hap, centromeres, args)
        evidence['normal_het'][c] = normal_het_positions(c, a[:, 0], a[:, 1], a[:, 2], centromeres, args)
        if c == 'X':
            evidence['x_records'] = len(v)
    return out, evidence


def normal_het_positions(chrom, pos, nr, na, centromeres, args):
    """Positions heterozygous in the normal (its depth and VAF filters only), outside centromeres and PARs: the sex
    evidence, the same for every cell of the donor."""
    n_dp = nr + na
    n_vaf = na / np.maximum(n_dp, 1)
    keep = ((n_dp > args.min_depth_normal) & (n_vaf > args.normal_vaf[0]) & (n_vaf < args.normal_vaf[1])
            & ~in_centromere(chrom, pos, pos, centromeres, args.centromere_extension) & ~in_par(chrom, pos, pos))
    return pos[keep]


def het_sites(chrom, pos, nr, na, cr, ca, hap, centromeres, args):
    """The sites heterozygous in the normal and covered in the cell, as (pos, VAF, depth, phase)."""
    n_dp, c_dp = nr + na, cr + ca
    n_vaf = na / np.maximum(n_dp, 1)
    keep = ((n_dp > args.min_depth_normal) & (c_dp > args.min_depth_cell)
            & (n_vaf > args.normal_vaf[0]) & (n_vaf < args.normal_vaf[1])
            & ~in_centromere(chrom, pos, pos, centromeres, args.centromere_extension) & ~in_par(chrom, pos, pos))
    return pos[keep], ca[keep] / c_dp[keep], c_dp[keep].astype(float), hap[keep]


def vcf_samples(line, wanted, path):
    names = line.rstrip('\r\n').split('\t')[9:]
    missing = [w for w in wanted if w not in names]
    if missing:
        sys.exit('ptato_cnv: sample(s) %s not in %s' % (', '.join(missing), path))
    return [9 + names.index(w) for w in wanted]


def phase_from_vcfs(paths, normal):
    """{chrom: {(position, ref, alt): +1 | -1}} for the heterozygous phased genotypes of the normal (SHAPEIT output)."""
    out = {}
    for path in paths:
        with opener(path) as f:
            column = None
            for line in f:
                if line.startswith('#'):
                    if line.startswith('#CHROM'):
                        column = vcf_samples(line, [normal], path)[0]
                    continue
                p = line.rstrip('\r\n').split('\t')
                gt = p[column].split(':', 1)[0]
                if gt == '1|0' or gt == '0|1':
                    out.setdefault(bare(p[0]), {})[(int(p[1]), p[3], p[4])] = 1 if gt == '1|0' else -1
    return out


def sites_from_vcf(germline_vcf, phased_vcfs, normal, cell, centromeres, args):
    """Het sites of one cell from the batch germline VCF (allele depths of every sample) and the phased VCFs. With
    gnomAD's marker in the header only common population SNPs are used: other sites are kept in the germline VCF only
    when called in every sample, which would remove exactly the sites that lost an allele."""
    phase = phase_from_vcfs(phased_vcfs, normal) if phased_vcfs else {}
    data, common_only, x_records = {}, False, 0
    with opener(germline_vcf) as f:
        for line in f:
            if line.startswith('#'):
                common_only = common_only or line.startswith('##INFO=<ID=GNOMAD_COMMON,')
                if line.startswith('#CHROM'):
                    n_col, c_col = vcf_samples(line, [normal, cell], germline_vcf)
                continue
            p = line.rstrip('\r\n').split('\t')
            chrom = bare(p[0])
            x_records += chrom == 'X'
            if chrom not in CHROMOSOMES or len(p[3]) != 1 or len(p[4]) != 1 or (common_only and 'GNOMAD_COMMON=1' not in p[7]):
                continue
            keys = p[8].split(':')
            if 'AD' not in keys:
                continue
            k = keys.index('AD')
            counts = []
            for column in (n_col, c_col):
                values = p[column].split(':')
                ad = values[k].split(',') if k < len(values) else []
                counts += [int(x) if x.isdigit() else 0 for x in ad[:2]] if len(ad) >= 2 else [0, 0]
            position = int(p[1])
            data.setdefault(chrom, []).append([position] + counts + [phase.get(chrom, {}).get((position, p[3], p[4]), 0)])
    out, evidence = {}, {'x_records': x_records, 'normal_het': {}}
    for chrom, v in data.items():
        pos, nr, na, cr, ca, hap = np.array(v, np.int64).T
        out[chrom] = het_sites(chrom, pos, nr, na, cr, ca, hap.astype(np.int8), centromeres, args)
        evidence['normal_het'][chrom] = normal_het_positions(chrom, pos, nr, na, centromeres, args)
    total = sum(len(v[0]) for v in out.values())
    if phased_vcfs and total and not sum(int((v[3] != 0).sum()) for v in out.values()):
        sys.exit('ptato_cnv: none of the %d het sites is in the phased VCF(s): wrong files, sample or chromosome names?' % total)
    return out, evidence


# ------------------------------------------------------------------------------------------------ bins

def binned_median(pos, value, nbins, size, min_n):
    med, n = np.full(nbins, np.nan), np.zeros(nbins, np.int64)
    if len(pos):
        order = np.argsort(pos, kind='stable')
        pos, value = pos[order], value[order]
        b = (pos - 1) // size
        edges = np.searchsorted(b, np.arange(nbins + 1))
        for i in range(nbins):
            n[i] = edges[i + 1] - edges[i]
            if n[i] >= min_n:
                med[i] = np.median(value[edges[i]:edges[i + 1]])
    return med, n


def haplotype_baf(pos, vaf, depth, hap, nbins, size, min_n):
    """Per bin: share of the reads of the phased sites that carry the haplotype 1 allele; and the number of sites. The
    orientation of haplotype 1 changes at every phase switch, so only |value - 0.5| is meaningful across bins."""
    use = hap != 0
    b = (pos[use] - 1) // size
    alt = vaf[use] * depth[use]
    reads = np.where(hap[use] > 0, alt, depth[use] - alt)
    n = np.bincount(b, minlength=nbins)[:nbins]
    total = np.bincount(b, weights=depth[use], minlength=nbins)[:nbins]
    first = np.bincount(b, weights=reads, minlength=nbins)[:nbins]
    return np.where(n >= min_n, first / np.maximum(total, 1e-9), np.nan), n


def thinned_sites(pos, vaf, nbins, size, keep):
    """Up to `keep` BAF values per bin, taken evenly along the bin, for the plots (nbins x keep, NaN padded). Positions
    are not kept: they are germline sites."""
    out = np.full((nbins, keep), np.nan)
    order = np.argsort(pos, kind='stable')
    pos, vaf = pos[order], vaf[order]
    edges = np.searchsorted((pos - 1) // size, np.arange(nbins + 1))
    for i in range(nbins):
        n = edges[i + 1] - edges[i]
        k = min(n, keep)
        if k:
            out[i, :k] = vaf[edges[i] + ((np.arange(k) + 0.5) * n / k).astype(np.int64)]
    return out


BAF_JITTER = 0.025      # plots only: read fractions are discrete and would pile up on a few thin lines


def baf_points(arm):
    """What the plots show on the BAF axis: (position, value, bin number). With phased data one haplotype BAF per bin,
    else single sites."""
    hap = arm.get('hap')
    if hap is not None and np.isfinite(hap).any():
        i = np.flatnonzero(np.isfinite(hap))
        return (arm['start'][i] + arm['end'][i]) // 2, hap[i], i
    return site_points(arm)


def is_phased(arms):
    return any(a.get('hap') is not None and np.isfinite(a['hap']).any() for a in arms)


def site_points(arm):
    """(position, BAF, bin number) of the stored sites of an arm, for plotting: sites are spread evenly over their bin
    and moved up or down by at most BAF_JITTER (the same every run)."""
    values = arm['vaf']
    count = np.sum(~np.isnan(values), axis=1)
    row, col = np.nonzero(~np.isnan(values))
    x = arm['start'][row] + (col + 0.5) / count[row] * (arm['end'][row] - arm['start'][row])
    shift = ((np.arange(len(row)) * 0.6180339887) % 1 - 0.5) * 2 * BAF_JITTER
    return x, values[row, col] + shift, row


def x_het_ratio(evidence):
    """Sites heterozygous in the normal per bp on X outside the PARs, relative to the autosomes (over the span of their
    sites); NaN with too few autosomal sites. Normal filters only: a property of the donor, not of the cell."""
    het = evidence['normal_het']
    n_auto = sum(len(het[c]) for c in AUTOSOMES if c in het)
    span = sum(int(het[c].max() - het[c].min()) for c in AUTOSOMES if c in het and len(het[c]) > 1)
    if n_auto < 10000 or not span:
        return float('nan')
    n_x = len(het['X']) if 'X' in het else 0
    return (n_x / X_OUTSIDE_PAR_BP) / (n_auto / span)


def x_depth_ratio(depth):
    """Median depth of X outside the PARs relative to the autosomes, times 2 (about 2 female, 1 male); NaN without X."""
    x = depth.get('X', (np.array([]), np.array([])))[1]
    auto = np.concatenate([depth[c][1] for c in AUTOSOMES if c in depth] or [np.array([])])
    if len(x) < 1000 or not len(auto):
        return float('nan')
    return 2.0 * float(np.median(x)) / float(np.median(auto))


def decide_sex(evidence, depth, args):
    """('female' | 'male' | 'unknown', het ratio, reason): --sex, or with --sex auto from the normal's x_het_ratio.
    The cell's X depth is not used (a gained or lost X must not change the sex), only whether there is X depth at
    all. Unknown without X records in the site input (an autosome-only input has a ratio of 0 too), without X depth,
    with too few sites (NaN) or a ratio between the limits. 'none' leaves X / Y out."""
    ratio = x_het_ratio(evidence)
    if args.sex != 'auto':
        return args.sex, ratio, 'set'
    if evidence['x_records'] < MIN_X_RECORDS:
        return 'unknown', ratio, 'fewer than %d records on X in the site input' % MIN_X_RECORDS
    if not x_depth_ratio(depth) == x_depth_ratio(depth):
        return 'unknown', ratio, 'no X depth'
    if ratio >= args.female_het_ratio:
        return 'female', ratio, 'normal'
    if ratio <= args.male_het_ratio:
        return 'male', ratio, 'normal'
    return 'unknown', ratio, 'X het-site ratio between the limits'      # also NaN: too few sites to tell


def ploidy_of(sex):
    """{chrom: expected copies} of the chromosomes to call."""
    out = {c: 2 for c in AUTOSOMES}
    if sex == 'female':
        out['X'] = 2
    elif sex == 'male':
        out.update(X=1, Y=1)
    return out


def make_bins(depth, sites, centromeres, args, ploidy=None):
    """List of arms: dict(chrom, arm, start, end, depth, baf, vaf, n_kb, n_sites, ploidy), one array element per bin.
    baf is the median |0.5 - VAF| of the bin (LOH model); hap the haplotype BAF from phased sites (gain model and
    plots); vaf holds single sites for the plots of unphased data. Chromosomes with one expected copy (male X / Y) get
    no BAF: their het sites are mapping errors."""
    ploidy = ploidy or {c: 2 for c in AUTOSOMES}
    empty_sites = (np.array([], np.int64), np.array([]), np.array([]), np.array([], np.int8))
    arms = []
    for c in CHROMOSOMES:
        if c not in ploidy:
            continue
        if ploidy[c] == 1:
            sites = dict(sites, **{c: empty_sites})
        dpos, dval = depth.get(c, (np.array([], np.int64), np.array([])))
        spos, sval, sdp, shap = sites.get(c, (np.array([], np.int64), np.array([]), np.array([]), np.array([], np.int8)))
        top = max(dpos.max() + 999 if len(dpos) else 0, spos.max() if len(spos) else 0)
        if not top:
            continue
        nbins = int((top - 1) // args.bin) + 1
        d, n_kb = binned_median(dpos, dval, nbins, args.bin, args.min_kb)
        y, n_sites = binned_median(spos, np.abs(0.5 - sval), nbins, args.bin, args.min_sites)
        vaf = thinned_sites(spos, sval, nbins, args.bin, args.plot_sites)
        hap, _ = haplotype_baf(spos, sval, sdp, shap, nbins, args.bin, args.min_sites)
        start = np.arange(nbins, dtype=np.int64) * args.bin + 1
        end = np.minimum(start + args.bin - 1, top)
        used = ~(np.isnan(d) & np.isnan(y))
        mid = (centromeres[c][0] + centromeres[c][1]) // 2 if c in centromeres else 0
        for arm, side in (('p', start < mid), ('q', start >= mid)):
            i = np.flatnonzero(used & side)
            if len(i):
                arms.append({'chrom': c, 'arm': arm, 'start': start[i], 'end': end[i], 'depth': d[i], 'baf': y[i],
                             'n_kb': n_kb[i], 'n_sites': n_sites[i], 'vaf': vaf[i],
                             'hap': hap[i], 'ploidy': ploidy[c]})
    return arms


# ------------------------------------------------------------------------------------------------ models

def student_loglik(x, mu, sd, df=4.0):
    """Log density (up to a constant shared by all states) of a Student t; NaN observations carry no information."""
    z = (x[:, None] - mu[None, :]) / sd[None, :]
    ll = -(df + 1) / 2 * np.log1p(z * z / df) - np.log(sd[None, :])
    ll[np.isnan(x)] = 0.0
    return ll


def viterbi(loglik, switch_penalty, start_bonus):
    """Most likely state path; every change of state costs switch_penalty (natural log units)."""
    n, k = loglik.shape
    back = np.zeros((n, k), np.int64)
    score = loglik[0] + start_bonus
    cost = switch_penalty * (1 - np.eye(k))
    for i in range(1, n):
        trans = score[:, None] - cost                      # from (rows) -> to (columns)
        back[i] = np.argmax(trans, axis=0)
        score = trans[back[i], np.arange(k)] + loglik[i]
    path = np.zeros(n, np.int64)
    path[-1] = int(np.argmax(score))
    for i in range(n - 1, 0, -1):
        path[i - 1] = back[i, path[i]]
    return path


def mad(x):
    return 1.4826 * float(np.median(np.abs(x - np.median(x)))) if len(x) else float('nan')


def baf_levels(y, args):
    """(mean, sd) of the balanced and of the LOH bins, estimated from the cell (with floors)."""
    y = y[~np.isnan(y)]
    bal, loh = y[y < 0.35], y[y > 0.42]
    mu0 = float(np.median(bal)) if len(bal) >= 100 else args.default_balanced
    sd0 = max(mad(bal) if len(bal) >= 100 else 0.05, 0.04)
    mu1 = float(np.median(loh)) if len(loh) >= 100 else 0.48
    sd1 = max(mad(loh) if len(loh) >= 100 else 0.04, 0.04)
    return np.array([mu0, mu1]), np.array([sd0, sd1])


def phased_loh_loglik(arms, args, fit=None):
    """Per arm, the two-state (balanced / LOH) log likelihood of |haplotype BAF - 0.5|, or None without phased data.
    The levels come from the arms in fit (default: all)."""
    dev = [np.abs(a['hap'] - 0.5) for a in arms]
    pool = np.concatenate([np.abs(a['hap'] - 0.5) for a in (arms if fit is None else fit)])
    pool = pool[np.isfinite(pool)]
    if len(pool) < 500 or args.phase_loh_weight <= 0:
        return None
    bal, loh = pool[pool < 0.25], pool[pool > 0.38]
    mu = np.array([float(np.median(bal)) if len(bal) >= 100 else 0.05,
                   float(np.median(loh)) if len(loh) >= 100 else 0.48])
    sd = np.array([max(mad(bal) if len(bal) >= 100 else 0.04, 0.03),
                   max(mad(loh) if len(loh) >= 100 else 0.04, 0.03)])
    return [(student_loglik(d, mu, sd), np.isfinite(d)) for d in dev]


def phase_evidence(arms, args, fit=None):
    """Adds 'phase_ll' (bins x copy-number states) to every arm: what the haplotype BAF says about each state, for bins
    without LOH. Copy numbers 0-2 expect balanced haplotypes, 3 an imbalance of 2 to 1, 4 either (2:2 or 3:1).
    -> (balanced level, imbalanced level) of |haplotype BAF - 0.5|, or (nan, nan) without phased data. The levels
    come from the arms in fit (default: all)."""
    dev = [np.where(a['loh'], np.nan, np.abs(a['hap'] - 0.5)) for a in arms]
    pool = np.concatenate([np.where(a['loh'], np.nan, np.abs(a['hap'] - 0.5)) for a in (arms if fit is None else fit)])
    pool = pool[np.isfinite(pool)]
    for a in arms:
        a['phase_ll'] = np.zeros((len(a['loh']), len(CN_STATES)))
    if len(pool) < 500 or args.phase_weight <= 0:
        return float('nan'), float('nan')
    mu0 = float(np.median(pool))
    sd0 = max(mad(pool), 0.02)
    mu1 = max(args.gain_imbalance, mu0 + 0.08)
    sd1 = max(sd0, 0.04)
    for a, d in zip(arms, dev):
        ll = student_loglik(d, np.array([mu0, mu1]), np.array([sd0, sd1]))
        balanced, imbalanced = ll[:, 0], ll[:, 1]
        by_state = np.stack([balanced, balanced, balanced, imbalanced, np.maximum(balanced, imbalanced)], axis=1)
        by_state[~np.isfinite(d)] = 0.0
        a['phase_ll'] = args.phase_weight * by_state
    return mu0, mu1


def call_cell(arms, args):
    """Adds 'loh', 'cn' and 'cls' to every arm; returns the cell metrics. Levels, noise and the metrics come from the
    autosomes; arms with one expected copy (male X / Y) go to call_haploid."""
    auto = [a for a in arms if a['chrom'] in AUTOSOMES]
    haploid = [a for a in arms if a.get('ploidy', 2) == 1]
    arms = [a for a in arms if a.get('ploidy', 2) == 2]
    all_y = np.concatenate([a['baf'] for a in auto])
    mu_y, sd_y = baf_levels(all_y, args)
    phased_ll = phased_loh_loglik(arms, args, auto)
    for j, a in enumerate(arms):
        ll = student_loglik(a['baf'], mu_y, sd_y)
        if phased_ll:                              # bins with both measures: weighted mean of their log likelihoods
            llp, has = phased_ll[j]
            both = has & np.isfinite(a['baf'])
            ll[both] = (1 - args.phase_loh_weight) * ll[both] + args.phase_loh_weight * llp[both]
        a['loh'] = viterbi(ll, args.baf_penalty, np.array([0.0, -args.baf_penalty / 2])).astype(bool)
        for first, last in runs(a['loh']):                            # a run starts and ends on BAF evidence
            if a['loh'][first]:
                has = np.flatnonzero(~np.isnan(a['baf'][first:last + 1]))
                lo, hi = (first + has[0], first + has[-1]) if len(has) else (last + 1, last)
                a['loh'][first:lo] = False
                a['loh'][hi + 1:last + 1] = False
        drop_short(a, 'loh', args.min_loh_mb * 1e6)

    balanced = np.concatenate([a['depth'][~a['loh'] & ~np.isnan(a['baf'])] for a in auto])
    balanced = balanced[~np.isnan(balanced)]
    centre = float(np.median(balanced)) / 2.0 if len(balanced) >= 500 else 1.0
    rescaled = args.min_rescale <= centre <= args.max_rescale
    if not rescaled:
        centre = 1.0
    for a in arms + haploid:
        a['depth'] = a['depth'] / centre
    steps = np.concatenate([np.diff(a['depth']) for a in auto])
    steps = steps[~np.isnan(steps)]
    noise = mad(steps) / math.sqrt(2) if len(steps) else float('nan')
    sd = max(noise, 0.15)
    sd_cn = sd * np.sqrt(np.maximum(CN_STATES, 0.5) / 2.0)           # noise grows with the copy number
    start = np.where(CN_STATES == 2, 0.0, -args.depth_penalty / 2)
    phase_levels = phase_evidence(arms, args, auto)
    for a in arms:
        ll = student_loglik(np.minimum(a['depth'], 5.0), CN_STATES, sd_cn) + a['phase_ll']
        a['cn'] = CN_STATES[viterbi(ll, args.depth_penalty, start)].astype(np.int64)
        cls = np.full(len(a['cn']), 'normal', dtype=object)
        cls[a['loh'] & (a['cn'] == 2)] = 'cnLOH'
        cls[a['loh'] & (a['cn'] < 2)] = 'loss'
        cls[(a['cn'] >= 3)] = 'gain'
        cls[~a['loh'] & (a['cn'] < 2)] = 'low_depth_unconfirmed'
        a['cls'] = cls
        if np.isfinite(phase_levels[0]):     # 3 copies cannot be balanced: such a gain needs depth near 4
            for first, last in runs(cls):
                s = slice(first, last + 1)
                dev = np.abs(a['hap'][s] - 0.5)
                if cls[first] == 'gain' and not a['loh'][s].any() and np.isfinite(dev).mean() >= 0.5 \
                        and np.nanmedian(dev) < sum(phase_levels) / 2 and np.nanmedian(a['depth'][s]) < 3.5:
                    cls[s] = 'high_depth_unconfirmed'
        for first, last in runs(cls):                                 # short balanced gains are noise
            if cls[first] == 'gain' and not a['loh'][first:last + 1].any() \
                    and a['end'][last] - a['start'][first] + 1 < args.min_gain_mb * 1e6:
                cls[first:last + 1] = 'normal'

    for a in haploid:
        call_haploid(a, sd_cn, args)

    n = sum(len(a['cls']) for a in auto)
    frac = {k: sum(int((a['cls'] == k).sum()) for a in auto) / n
            for k in ('cnLOH', 'loss', 'gain', 'low_depth_unconfirmed', 'high_depth_unconfirmed')}
    return {'baf_balanced': float(mu_y[0]), 'baf_balanced_sd': float(sd_y[0]), 'baf_loh': float(mu_y[1]),
            'depth_rescale': centre, 'depth_rescaled': 'yes' if rescaled else 'no', 'depth_noise': noise,
            'bins': n, **{'frac_' + k: v for k, v in frac.items()},
            'phased_bins': sum(int(np.isfinite(a['hap']).sum()) for a in auto),
            'phased_balanced': phase_levels[0], 'phased_gain': phase_levels[1]}


def call_haploid(a, sd_cn, args):
    """One expected copy (male X / Y): no het sites, so depth only. Copy number 0-4 with 1 expected; runs of 0 are
    losses, of 2 or more gains, kept if at least --min-haploid-mb long."""
    a['loh'] = np.zeros(len(a['depth']), bool)
    a['phase_ll'] = np.zeros((len(a['depth']), len(CN_STATES)))
    start = np.where(CN_STATES == 1, 0.0, -args.depth_penalty / 2)
    ll = student_loglik(np.minimum(a['depth'], 5.0), CN_STATES, sd_cn)
    a['cn'] = CN_STATES[viterbi(ll, args.depth_penalty, start)].astype(np.int64)
    cls = np.full(len(a['cn']), 'normal', dtype=object)
    cls[a['cn'] == 0] = 'loss'
    cls[a['cn'] >= 2] = 'gain'
    for first, last in runs(cls):
        if cls[first] != 'normal' and a['end'][last] - a['start'][first] + 1 < args.min_haploid_mb * 1e6:
            cls[first:last + 1] = 'normal'
    a['cls'] = cls


def sex_metrics(arms, sex, ratio):
    """Sex-chromosome columns of the QC table: the sex used, its het-site evidence, median depth of X and Y."""
    def median_depth(chrom):
        d = np.concatenate([a['depth'] for a in arms if a['chrom'] == chrom] or [np.array([])])
        d = d[np.isfinite(d)]
        return float(np.median(d)) if len(d) else float('nan')
    out = {'sex': sex, 'x_het_ratio': ratio, 'x_depth_cn': median_depth('X'), 'y_depth_cn': median_depth('Y')}
    for k in ('loss', 'cnLOH', 'gain'):
        out['sexchrom_%s_mb' % k] = sum(int(a['end'][last] - a['start'][first] + 1)
                                        for a in arms if a['chrom'] in SEX_CHROMOSOMES
                                        for first, last in runs(a['cls']) if a['cls'][first] == k) / 1e6
    return out


def runs(labels):
    """[(first, last)] index runs of equal values."""
    out, first = [], 0
    for i in range(1, len(labels) + 1):
        if i == len(labels) or labels[i] != labels[first]:
            out.append((first, i - 1))
            first = i
    return out


def drop_short(arm, key, min_bp):
    for first, last in runs(arm[key]):
        if arm[key][first] and arm['end'][last] - arm['start'][first] + 1 < min_bp:
            arm[key][first:last + 1] = False


def segments(arms, sample, prefix, args):
    """Adjacent bins of one class -> rows of the output table."""
    rows = []
    for a in arms:
        for first, last in runs(a['cls']):
            cls = a['cls'][first]
            if cls == 'normal' or cls.endswith('_unconfirmed'):
                continue
            s = slice(first, last + 1)
            d, y = a['depth'][s], a['baf'][s]
            loh = bool(a['loh'][s].mean() > 0.5) or a.get('ploidy', 2) == 1    # one copy expected: one haplotype
            cn = int(np.median(a['cn'][s]))
            rows.append({'sample': sample, 'chrom': prefix + a['chrom'], 'start': int(a['start'][first]),
                         'end': int(a['end'][last]), 'copy_number': cn, 'loh': 'yes' if loh else 'no',
                         'event': cls,
                         'depth_cn': '%.2f' % np.nanmedian(d) if not np.isnan(d).all() else 'NA',
                         'baf_dev': '%.3f' % np.nanmedian(y) if not np.isnan(y).all() else 'NA',
                         'phased_dev': '%.3f' % np.nanmedian(np.abs(a['hap'][s] - 0.5))
                                       if np.isfinite(a['hap'][s]).any() else 'NA',
                         'n_bins': last - first + 1, 'n_sites': int(a['n_sites'][s].sum())})
    return rows


def region_units(rows, max_gap=1000000):
    """Regions: rows of one kind (allele loss, or gain without allele loss) on one chromosome joined across gaps of
    up to max_gap, so that a small loss inside a long LOH stretch counts with it. -> [((chrom, loh), start, end,
    [row numbers])]"""
    groups = {}
    for i, r in enumerate(rows):
        groups.setdefault((r['chrom'], r['loh']), []).append((int(r['start']), int(r['end']), i))
    units = []
    for key, v in groups.items():
        for s, e, i in sorted(v):
            if units and units[-1][0] == key and s - units[-1][2] - 1 <= max_gap:
                units[-1][2] = max(units[-1][2], e)
                units[-1][3].append(i)
            else:
                units.append([key, s, e, [i]])
    return [tuple(u) for u in units]


def region_filter(rows, min_bp, max_gap=1000000):
    """The rows belonging to regions of at least min_bp."""
    keep = {i for _, s, e, members in region_units(rows, max_gap) if e - s + 1 >= min_bp for i in members}
    return [r for i, r in enumerate(rows) if i in keep]


def qc_status(m, args):
    reasons = []
    if m['baf_balanced'] > args.max_baf_balanced:
        reasons.append('BAF deviation of balanced bins %.3f > %g' % (m['baf_balanced'], args.max_baf_balanced))
    if not m['depth_noise'] <= args.max_depth_noise:
        reasons.append('depth noise %.2f > %g copies' % (m['depth_noise'], args.max_depth_noise))
    altered = m['frac_cnLOH'] + m['frac_loss'] + m['frac_low_depth_unconfirmed']
    if altered > args.max_frac_altered:
        reasons.append('%.0f%% of the bins lost, LOH or low depth (limit %.0f%%)'
                       % (100 * altered, 100 * args.max_frac_altered))
    if m['depth_rescaled'] == 'no':
        reasons.append('balanced depth too far from 2 copies to re-centre')
    return ('FAIL' if reasons else 'PASS'), '; '.join(reasons) or '-'


# ------------------------------------------------------------------------------------------------ output

def write_table(path, rows):
    with open(path, 'w') as f:
        f.write('\t'.join(COLUMNS) + '\n')
        for r in rows:
            f.write('\t'.join(str(r[c]) for c in COLUMNS) + '\n')


def write_bins(path, arms, prefix):
    with open(path, 'w') as f:
        f.write('chrom\tarm\tstart\tend\tdepth_cn\tbaf_dev\tn_kb\tn_sites\tcn_state\tloh_state\tclass\tbaf_values\thap_baf'
                '\tploidy\n')
        for a in arms:
            ploidy = a.get('ploidy', 2)
            for i in range(len(a['start'])):
                f.write('%s%s\t%s\t%d\t%d\t%s\t%s\t%d\t%d\t%d\t%s\t%s\t%s\t%s\t%d\n' % (
                    prefix, a['chrom'], a['arm'], a['start'][i], a['end'][i],
                    'NA' if np.isnan(a['depth'][i]) else '%.3f' % a['depth'][i],
                    'NA' if np.isnan(a['baf'][i]) else '%.3f' % a['baf'][i],
                    a['n_kb'][i], a['n_sites'][i], a['cn'][i],
                    'haploid' if ploidy == 1 else 'LOH' if a['loh'][i] else 'balanced', a['cls'][i],
                    ','.join('%.2f' % v for v in a['vaf'][i] if not np.isnan(v)) or 'NA',
                    'NA' if np.isnan(a['hap'][i]) else '%.3f' % a['hap'][i], ploidy))


CLASS_COLOURS = {'loss': '#9ebcda', 'cnLOH': '#ffe58a', 'gain': '#f4a6a0'}
CLASS_NAMES = {'loss': 'Loss', 'cnLOH': 'Copy-neutral LOH', 'gain': 'Gain'}


def pyplot():
    os.environ.setdefault('MPLCONFIGDIR', os.path.join(os.environ.get('TMPDIR', '/tmp'), 'ptato_cnv_mpl'))
    import matplotlib
    matplotlib.use('Agg')
    matplotlib.rcParams['pdf.fonttype'] = 42
    import matplotlib.pyplot as plt
    return plt


def genome_axis(lengths):
    """{chrom: offset} on a concatenated axis (autosomes, then X and Y when present), and its total length."""
    offset, total = {}, 0
    for c in CHROMOSOMES:
        if c in lengths:
            offset[c] = total
            total += lengths[c]
    return offset, total


def draw_profile(axes, arms, regions, offset, total, dot_colour='#000000', labels=True, lines=None):
    """Depth per bin (axes[0]) and BAF of single sites (axes[1]) along the genome; the regions shaded by event."""
    for r in regions:
        c = bare(r['chrom'])
        for ax in axes:
            ax.axvspan((offset[c] + int(r['start'])) / 1e6, (offset[c] + int(r['end'])) / 1e6,
                       color=CLASS_COLOURS[r['event']], lw=0)
    for a in arms:
        x = (offset[a['chrom']] + a['start']) / 1e6
        axes[0].plot(x, np.minimum(a['depth'], 5), '.', ms=1.2, color=dot_colour)
        position, value, _ = baf_points(a)
        axes[1].plot((offset[a['chrom']] + position) / 1e6, value, '.', ms=2.6 if is_phased(arms) else 1.1, mew=0,
                     color=dot_colour)
    for c, positions in (lines or {}).items():
        for x in positions:
            if c in offset:
                for ax in axes:
                    ax.axvline((offset[c] + x) / 1e6, color='#555555', lw=0.6, ls=(0, (3, 2)))
    names = ('Copy number', 'Phased BAF' if is_phased(arms) else 'BAF') if labels else ('', '')
    axes[1].set_yticks([0, 0.5, 1])
    for ax, label, lim in zip(axes, names, ((0, 5), (-0.06, 1.06))):
        ax.set_ylim(*lim)
        ax.set_ylabel(label, fontsize=9)
        for c in offset:
            ax.axvline(offset[c] / 1e6, color='#000000', lw=0.4)
        for sp in ax.spines.values():
            sp.set_color('#000000')
            sp.set_linewidth(1.3)
        ax.tick_params(color='#000000', width=1.3, labelsize=8)
    ends = list(offset.values())[1:] + [total]
    for ax in axes:
        ax.set_xlim(0, total / 1e6)
        ax.set_xticks([(offset[c] + e) / 2e6 for c, e in zip(offset, ends)])
        ax.set_xticklabels(list(offset), fontsize=8)


def legend_handles():
    from matplotlib.patches import Patch
    return [Patch(color=CLASS_COLOURS[k], label=v) for k, v in CLASS_NAMES.items()]


def plot(path, arms, regions, sample, status, min_report_mb, lines=None):
    plt = pyplot()
    lengths = {}
    for a in arms:
        lengths[a['chrom']] = max(lengths.get(a['chrom'], 0), int(a['end'].max()))
    offset, total = genome_axis(lengths)
    fig, axes = plt.subplots(2, 1, figsize=(16, 7), sharex=True)
    draw_profile(axes, arms, regions, offset, total, '#000000' if status == 'PASS' else '#9a9a9a', lines=lines)
    axes[0].set_ylabel('Copy number (100 kb)')
    axes[1].set_ylabel('Phased BAF (100 kb)' if is_phased(arms) else 'BAF (germline het sites)')
    axes[1].set_xlabel('Chromosome')
    axes[0].set_title('%s    CNV QC: %s    shaded: regions of at least %g Mb' % (sample, status, min_report_mb),
                      loc='left', fontsize=11)
    axes[0].legend(handles=legend_handles(), loc='lower right', bbox_to_anchor=(1, 1.0), ncol=3, frameon=False,
                   fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--version', action='version', version=VERSION)
    ap.add_argument('--sample', required=True, help='sample name, as in the BAM / VCF (written to the table)')
    ap.add_argument('--out', required=True, help='output prefix')
    ap.add_argument('--cobalt', help='<cell>.cobalt.ratio.tsv[.gz]')
    ap.add_argument('--pon', help='PTA COBALT panel of normals (columns chromosome, position, ..., mean)')
    ap.add_argument('--depth', help='normalised v1 file *.readcounts.filtered.1kb.txt, instead of --cobalt / --pon')
    ap.add_argument('--baf-sites', help='table of germline het sites (see above), instead of --germline-vcf')
    ap.add_argument('--germline-vcf', help='germline VCF of the batch with allele depths (AD) of the normal and the cells')
    ap.add_argument('--phased-vcf', action='append', default=[],
                    help="SHAPEIT's phased VCF(s) of the donor (repeat per chromosome); with --germline-vcf")
    ap.add_argument('--centromeres', required=True, help='regions to exclude: cytoband CSV (chrom,left.base,right.base) or UCSC centromere table')
    ap.add_argument('--no-plot', action='store_true')
    g = ap.add_argument_group('bins and filters')
    g.add_argument('--bin', type=int, default=100000)
    g.add_argument('--min-kb', type=int, default=20, help='1 kb depth bins needed per bin')
    g.add_argument('--plot-sites', type=int, default=8, help='BAF values per bin kept for the plots')
    g.add_argument('--normal-sample', help='name of the normal in the VCFs (with --germline-vcf)')
    g.add_argument('--min-sites', type=int, default=5, help='het sites needed per bin')
    g.add_argument('--centromere-extension', type=int, default=1000000)
    g.add_argument('--pon-quantiles', type=float, nargs=2, default=[0.01, 0.99])
    g.add_argument('--min-depth-cell', type=int, default=5, help='cell depth must be above this')
    g.add_argument('--min-depth-normal', type=int, default=10, help='normal depth must be above this')
    g.add_argument('--normal-vaf', type=float, nargs=2, default=[0.3, 0.7])
    m = ap.add_argument_group('model')
    m.add_argument('--phase-weight', type=float, default=1.0,
                   help='weight of the haplotype BAF in the copy-number states (0: depth only)')
    m.add_argument('--phase-loh-weight', type=float, default=0.5,
                   help='weight of the haplotype BAF against the unphased BAF deviation in the LOH states (0 to 1)')
    m.add_argument('--gain-imbalance', type=float, default=0.16, help='expected |haplotype BAF - 0.5| of a 2:1 gain')
    m.add_argument('--baf-penalty', type=float, default=15.0, help='cost of a BAF state change')
    m.add_argument('--depth-penalty', type=float, default=15.0, help='cost of a copy-number state change')
    m.add_argument('--min-loh-mb', type=float, default=2.0, help='shortest LOH run')
    m.add_argument('--min-gain-mb', type=float, default=5.0, help='shortest gain without LOH')
    m.add_argument('--min-report-mb', type=float, default=10.0,
                   help='smallest region in the filtered table and the plot')
    m.add_argument('--default-balanced', type=float, default=0.15)
    m.add_argument('--min-rescale', type=float, default=0.67)
    m.add_argument('--max-rescale', type=float, default=1.5)
    x = ap.add_argument_group('sex chromosomes')
    x.add_argument('--sex', choices=['auto', 'female', 'male', 'none'], default='auto',
                   help='auto: from the normal\'s het sites on X; none: autosomes only (as up to 0.2.0)')
    x.add_argument('--female-het-ratio', type=float, default=0.3,
                   help='auto: female at or above this X / autosome het-site density (about 0.6 expected)')
    x.add_argument('--male-het-ratio', type=float, default=0.1,
                   help='auto: male at or below this (near 0 expected); between the two: unknown, X / Y left out')
    x.add_argument('--pon-sex', choices=['male', 'female'], default='male',
                   help='sex of the panel of normals (the PTA panel is male); with --cobalt')
    x.add_argument('--min-haploid-mb', type=float, default=5.0,
                   help='shortest loss or gain on a chromosome with one expected copy (male X / Y)')
    q = ap.add_argument_group('cell QC (provisional limits)')
    q.add_argument('--max-baf-balanced', type=float, default=0.22)
    q.add_argument('--max-depth-noise', type=float, default=0.28)
    q.add_argument('--max-frac-altered', type=float, default=0.5)
    args = ap.parse_args(argv)
    if bool(args.depth) == bool(args.cobalt or args.pon) or bool(args.cobalt) != bool(args.pon):
        ap.error('give either --depth, or both --cobalt and --pon')
    if bool(args.baf_sites) == bool(args.germline_vcf):
        ap.error('give either --baf-sites or --germline-vcf')
    if bool(args.germline_vcf) != bool(args.normal_sample) or (args.phased_vcf and not args.germline_vcf):
        ap.error('--germline-vcf needs --normal-sample; --phased-vcf needs --germline-vcf')
    return args


def main(argv=None):
    args = parse_args(argv)
    centromeres = read_centromeres(args.centromeres)
    if args.depth:
        depth, prefix = depth_from_v1(args.depth, centromeres, args.centromere_extension)
    else:
        depth, prefix = depth_from_cobalt(args.cobalt, args.pon, centromeres, args.centromere_extension,
                                          *args.pon_quantiles, pon_sex=args.pon_sex)
    if args.germline_vcf:
        sites, evidence = sites_from_vcf(args.germline_vcf, args.phased_vcf, args.normal_sample, args.sample,
                                         centromeres, args)
    else:
        sites, evidence = baf_sites(args.baf_sites, centromeres, args)
    sex, ratio, why = decide_sex(evidence, depth, args)
    if sex == 'unknown':
        print('WARNING: %s: sex not clear (%s; X / autosome het-site ratio of the normal %.3f): X and Y left out; '
              'set --sex' % (args.sample, why, ratio), file=sys.stderr)
    arms = make_bins(depth, sites, centromeres, args, ploidy_of(sex))
    if not any(a['chrom'] in AUTOSOMES for a in arms) or not any(len(sites[c][0]) for c in AUTOSOMES if c in sites):
        sys.exit('ptato_cnv: no usable depth bins or BAF sites')
    metrics = call_cell(arms, args)
    metrics.update(sex_metrics(arms, sex, ratio))
    status, reason = qc_status(metrics, args)
    rows = segments(arms, args.sample, prefix, args)

    filtered = region_filter(rows, args.min_report_mb * 1e6)
    low = args.out + '.cnv.lowconfidence.tsv'
    if status == 'PASS':
        write_table(args.out + '.cnv.tsv', rows)
        write_table(args.out + '.cnv.filtered.tsv', filtered)
        if os.path.exists(low):
            os.remove(low)
    else:
        write_table(args.out + '.cnv.tsv', [])
        write_table(args.out + '.cnv.filtered.tsv', [])
        write_table(low, rows)
        print('WARNING: %s fails CNV QC (%s): header-only table, calls in %s' % (args.sample, reason, low),
              file=sys.stderr)
    write_bins(args.out + '.cnv.bins.tsv', arms, prefix)
    mb = {k: sum(r['end'] - r['start'] + 1 for r in rows if r['event'] == k) / 1e6 for k in ('loss', 'cnLOH', 'gain')}
    info = {'sample': args.sample, 'version': VERSION, 'status': status, 'reason': reason,
            **{k: ('%.4f' % v if isinstance(v, float) else v) for k, v in metrics.items()},
            'segments': len(rows), **{k + '_mb': '%.1f' % v for k, v in mb.items()}}
    with open(args.out + '.cnv.qc.tsv', 'w') as f:
        f.write('\t'.join(info) + '\n' + '\t'.join(str(v) for v in info.values()) + '\n')
    if not args.no_plot:
        plot(args.out + '.cnv.pdf', arms, filtered, args.sample, status, args.min_report_mb,
             centromere_lines(centromeres, args.centromere_extension))
    print('%s: %s, sex %s (X het ratio %.2f), %d segments (loss %.0f Mb, cnLOH %.0f Mb, gain %.0f Mb)'
          % (args.sample, status, sex, ratio, len(rows), mb['loss'], mb['cnLOH'], mb['gain']))


if __name__ == '__main__':
    main()
