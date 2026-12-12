#!/usr/bin/env python3
"""PTATO PostQC report: one section per cell plus a short batch overview (<out>.pdf and <out>.txt).

Nothing assumes that the cells of a batch are related. Inputs are the files PTATO already writes, collected in --dir:
  <cell>.snvs.ptato.annotated.vcf[.gz]     every SNV candidate with PTATO / Dioscuri annotation (published as
  <cell>.indels.ptato.annotated.vcf[.gz]   <cell>.<type>.ptato.vcf.gz; either name is read)
  <cell>.ptatotable.txt, <cell>.ptaprobcutoff.txt, <cell>.ptatocosine.tsv
  <cell>.dioscuri.qc.tsv
  <cell>.cnv.bins.tsv                      optional (CNV stage)
Optional: --germline-vcf (the annotated multi-sample input VCF) + --normal-sample (germline SNP recovery per cell), --cnv-regions (batch table: those regions
are left out of the recovery), --signatures + --signature-names (refit of the 96-channel profiles; the artefact
signature first) + --extra-artefacts (other candidate artefact signatures, e.g. SBS54,SBS57: each is added to the
artefact signature in turn, and the combined artefact share is reported; the main estimate stays as it is).
Needs numpy and matplotlib (the Dioscuri image has both)."""

import argparse
import collections
import csv
import glob
import gzip
import os
import re
import sys
import textwrap

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt                      # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
import numpy as np                                    # noqa: E402

VERSION = '0.2.0'
FIT_COSINE_MIN = 0.9      # below: the refit set does not describe the SNVs well; their artefact share is marked
BLUE, AQUA, YELLOW, RED, VIOLET, GREY, INK = '#2a78d6', '#1baf7a', '#eda100', '#e34948', '#4a3aa7', '#a8a7a1', '#000000'
CLASSES = [('supported', BLUE), ('intermediate', YELLOW), ('contradicted', RED), (None, GREY)]
AUTOSOMES = {str(i) for i in range(1, 23)}
SBS96 = ['%s[%s>%s]%s' % (a, ref, alt, b) for ref, alts in (('C', 'AGT'), ('T', 'ACG')) for alt in alts
         for a in 'ACGT' for b in 'ACGT']
SUB_COLOURS = ['#2a78d6'] * 16 + ['#000000'] * 16 + ['#e34948'] * 16 + ['#a8a7a1'] * 16 + ['#1baf7a'] * 16 + ['#e87ba4'] * 16
STATUSES = [('PASS', BLUE), ('PTAprob_above_cutoff', GREY), ('Dioscuri_contradicted', RED), ('Known_variant', VIOLET),
            ('Fail_flag', YELLOW), ('No_PTAprob', '#52514e')]
A4 = (11.69, 8.27)
STRAT_SHORT = {'GIAB_AllTandemRepeatsandHomopolymers_slop5': 'Repeats + homopol.', 'GIAB_AllTandemRepeats': 'Tandem repeats',
               'GIAB_segdups': 'Segmental dups', 'GIAB_satellites_slop5': 'Satellites', 'GEM_lowmappability_150bp': 'Low mappability',
               'ENCODE_blacklist': 'ENCODE blacklist', 'GIAB_MHC': 'MHC'}

plt.rcParams.update({'font.size': 8, 'axes.linewidth': 1.3, 'xtick.major.width': 1.3, 'ytick.major.width': 1.3,
                     'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42, 'legend.frameon': False,
                     'axes.titlesize': 9, 'axes.titlelocation': 'left'})


# ------------------------------------------------------------------------------------------------------------- reading
def opener(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path, encoding='utf-8')


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float('nan')


def read_annotated(path):
    """(sample name, records, header lines) of an annotated per-cell VCF."""
    rows, header, sample = [], [], None
    with opener(path) as f:
        for line in f:
            if line.startswith('##'):
                header.append(line.rstrip('\n'))
                continue
            v = line.rstrip('\n').split('\t')
            if line.startswith('#'):
                sample = v[9] if len(v) > 9 else None
                continue
            info = dict(kv.split('=', 1) if '=' in kv else (kv, '1') for kv in v[7].split(';'))
            fmt = dict(zip(v[8].split(':'), v[9].split(':'))) if len(v) > 9 else {}
            ad = [num(x) for x in fmt.get('AD', '').split(',')]
            chrom = v[0][3:] if v[0].startswith('chr') else v[0]
            text = lambda key: None if info.get(key) in (None, '.', '') else info[key]  # noqa: E731
            rows.append({
                'key': (chrom, v[1], v[3], v[4]), 'chrom': chrom, 'auto': chrom in AUTOSOMES, 'status': text('PTATO_STATUS') or 'No_PTAprob',
                'p': num(info.get('PTATO_PTAPROB')), 'pass_p': info.get('PTATO_PASS_PTAPROB') == '1',
                'cls': text('DIOSCURI_CLASS'), 'region': text('DIOSCURI_CNV'), 'ds': num(info.get('DIOSCURI_DS')),
                'dsf': num(info.get('DIOSCURI_DSF')), 'context': text('PTATO_CONTEXT'),
                'clonal': 'PTATO_CLONAL_RESCUE' in info,
                'known': any(num(x) >= 1 for x in info.get('GNOMAD_COMMON', '0').split(',')),
                'failflag': 'GATK_1000G_PON' in info,
                'strat': [s for s in (text('STRATIFICATION') or '').split(',') if s],
                'vaf': ad[1] / (ad[0] + ad[1]) if len(ad) == 2 and ad[0] + ad[1] > 0 else float('nan')})
    return sample, rows, header


def read_tsv(path, sep='\t'):
    with open(path, encoding='utf-8') as f:
        return list(csv.DictReader((x for x in f if not x.startswith('#')), delimiter=sep))


def stems(cell, run=None):
    """File-name stems of a cell's files: the sample name (work folder: <sample>.<suffix>), the name without the
    "<run>_" prefix (CNV bins), and the published "<run>.<cell>" / "<run>_<cell>"."""
    short = cell[len(run) + 1:] if run and cell.startswith(run + '_') else cell
    out = [cell, short] + (['%s.%s' % (run, short), '%s_%s' % (run, short)] if run else [])
    return list(dict.fromkeys(out))


def find(files, cell, suffix, run=None):
    """The cell's file ending in suffix: the base name must be exactly <stem>.<suffix> (suffix may be a regex
    pattern via find_re). A looser match gave cell B the files of cell A_B."""
    return find_re(files, cell, re.escape(suffix), run)


def find_re(files, cell, suffix_re, run=None):
    names = {os.path.basename(p): p for p in files}
    for stem in stems(cell, run):
        hits = sorted(p for n, p in names.items() if n.startswith(stem + '.') and re.fullmatch(suffix_re, n[len(stem) + 1:]))
        if hits:
            return hits[0]
    return None


def load_cells(folder, run=None):
    files = sorted(glob.glob(os.path.join(folder, '**', '*'), recursive=True))
    cells = collections.OrderedDict()
    pattern = re.compile(r'\.snvs\.ptato(\.annotated)?\.vcf(\.gz)?$')
    for path in files:
        if not pattern.search(path) or path.endswith('.filtered.vcf') or '.filtered.' in os.path.basename(path):
            continue
        sample, rows, header = read_annotated(path)
        if sample is None:
            continue
        # clonal rescue: records added for cells where the site was no candidate are counted, not analysed
        rescue_run = any(h.startswith('##PTATO_ClonalRescue') for h in header)
        n_clonal = sum(r['clonal'] for r in rows) if rescue_run else float('nan')
        rows = [r for r in rows if not r['status'].startswith('Not_a_candidate')]
        c = {'name': sample, 'snvs': rows, 'indels': [], 'table': [], 'cosine': None, 'cutoffs': [float('nan')] * 3,
             'dio': {}, 'bins': None, 'clonal_rescue': n_clonal, 'replicates': []}
        indel = find_re(files, sample, r'indels\.ptato(\.annotated)?\.vcf(\.gz)?', run)
        if indel:
            c['indels'] = read_annotated(indel)[1]
        p = find(files, sample, 'ptatotable.txt', run)
        if p and os.path.getsize(p):
            c['table'] = read_tsv(p, sep=' ')
        p = find(files, sample, 'ptaprobcutoff.txt', run)
        if p and os.path.getsize(p):
            with open(p) as f:
                tok = f.read().split()
            c['cutoffs'] = ([num(x) for x in tok] + [float('nan')] * 3)[:3]      # used, linked reads, cosine
        p = find(files, sample, 'ptatocosine.tsv', run)
        if p and os.path.getsize(p):
            c['cosine'] = read_tsv(p)
            with open(p, encoding='utf-8') as f:
                for line in f:
                    if line.startswith('# replicate_cutoffs'):
                        c['replicates'] = [v for v in (num(x) for x in line.split('\t', 1)[1].split(',')) if v == v]
        p = find(files, sample, 'dioscuri.qc.tsv', run)
        if p:
            for r in read_tsv(p):
                if r.get('sample') == sample:
                    c['dio'][r['metric']] = r['value']
        p = find(files, sample, 'cnv.bins.tsv', run)
        if p:
            c['bins'] = {(r['chrom'], r['start']): (num(r.get('hap_baf')), r.get('class'))
                         for r in read_tsv(p) if r['chrom'] in AUTOSOMES or r['chrom'].replace('chr', '') in AUTOSOMES}
        cells[sample] = c
    return cells


def read_thresholds(path):
    out = {'coverage': 5, 'sample_gq_heterozygous': 20, 'clonal_threshold': 0.15, 'min_alt_reads': 2,
           'indel_gq_heterozygous': 99,
           'dioscuri_min_precision': 0.7, 'signature_check': '',
           'related_min_shared': 50, 'related_min_fraction': 0.05, 'spectra_min_mutations': 100}
    if path:
        with open(path, encoding='utf-8') as f:
            for line in f:
                m = re.match(r'\s*([A-Za-z_]+)\s*=\s*(.*?)\s*$', line)
                if m and m.group(1) in out:
                    out[m.group(1)] = m.group(2)
    return out


def germline_recovery(path, normal, cells, regions, th):
    """Per cell: share of the normal's autosomal heterozygous SNVs and (separately, with indel_gq_heterozygous) indels (GT 0/1, VAF > 0.3, depth >= 10 in the normal)
    that the cell would also call (the SMuRF sample
    rules: depth >= coverage, ALT reads >= min_alt_reads, VAF >= clonal_threshold, GQ >= sample_gq_heterozygous).
    Sites inside the cell's copy-number / LOH regions are left out. All SNVs, SNVs with INFO/GNOMAD_COMMON, and indels."""
    cov, gq, vaf, alt = int(th['coverage']), float(th['sample_gq_heterozygous']), float(th['clonal_threshold']), int(th['min_alt_reads'])
    excluded = collections.defaultdict(list)
    for r in regions:
        excluded[r['sample'], r['chrom'].replace('chr', '')].append((int(r['start']), int(r['end'])))
    out = {c: {'all': [0, 0, 0], 'gnomad': [0, 0, 0], 'indel': [0, 0, 0]} for c in cells}       # sites, covered, recovered
    columns, normal_col = {}, None
    with opener(path) as f:
        for line in f:
            if line.startswith('##'):
                continue
            v = line.rstrip('\n').split('\t')
            if line.startswith('#'):
                columns = {c: v.index(c) for c in cells if c in v[9:]}
                present = [n for n in normal.split(',') if n in v[9:]]
                if not present:
                    sys.exit('ptato_postqc.py: normal sample %s is not in the germline VCF' % normal)
                normal_col = v.index(present[0])
                if len(columns) < len(cells):
                    print('ptato_postqc.py: WARNING %d cells are not in the germline VCF' % (len(cells) - len(columns)))
                continue
            chrom = v[0][3:] if v[0].startswith('chr') else v[0]
            if chrom not in AUTOSOMES or ',' in v[4] or v[4] == '*':
                continue
            indel = len(v[3]) != 1 or len(v[4]) != 1
            if indel and len(v[3]) == len(v[4]):
                continue
            min_gq = float(th['indel_gq_heterozygous']) if indel else gq
            keys = v[8].split(':')
            i_gt = keys.index('GT') if 'GT' in keys else 0
            host = dict(zip(keys, v[normal_col].split(':')))
            if re.split(r'[/|]', v[normal_col].split(':')[i_gt]) not in (['0', '1'], ['1', '0']):
                continue
            had = [num(x) for x in host.get('AD', '').split(',')]
            if len(had) != 2 or had[0] + had[1] < 10 or had[1] / (had[0] + had[1]) <= 0.3:
                continue
            common = re.search(r'(^|;)GNOMAD_COMMON=1(,|;|$)', v[7]) is not None
            pos = int(v[1])
            for cell, col in columns.items():
                if any(a <= pos <= b for a, b in excluded.get((cell, chrom), ())):
                    continue
                call = dict(zip(keys, v[col].split(':')))
                ad = [num(x) for x in call.get('AD', '').split(',')]
                depth = num(call.get('DP'))
                if not depth == depth and len(ad) == 2:
                    depth = ad[0] + ad[1]
                covered = depth >= cov
                found = (covered and '1' in re.split(r'[/|]', call.get('GT', '.')) and len(ad) == 2 and ad[1] >= alt
                         and ad[1] / max(1.0, ad[0] + ad[1]) >= vaf and num(call.get('GQ')) >= min_gq)
                for k in ('indel',) if indel else ('all',) + (('gnomad',) if common else ()):
                    out[cell][k][0] += 1
                    out[cell][k][1] += covered
                    out[cell][k][2] += found
    return {c: v for c, v in out.items() if c in columns}


def read_signatures(path, names):
    with open(path, encoding='utf-8') as f:
        header = f.readline().rstrip('\n').split('\t')
        rows = {x.split('\t')[0]: x.rstrip('\n').split('\t')[1:] for x in f if x.strip()}
    keep = [n for n in header[1:] if not names or n in names]
    if not keep or any(t not in rows for t in SBS96):
        return [], None
    m = np.array([[num(rows[t][header[1:].index(n)]) for n in keep] for t in SBS96])
    return keep, m / m.sum(axis=0, keepdims=True)


def nnls(a, b, iterations=5000):
    """Non-negative least squares by coordinate descent (the signature refit)."""
    x = np.zeros(a.shape[1])
    gram, rhs = a.T @ a, a.T @ b
    for _ in range(iterations):
        biggest = 0.0
        for j in range(len(x)):
            if gram[j, j] <= 0:
                continue
            new = max(0.0, x[j] + (rhs[j] - gram[j] @ x) / gram[j, j])
            biggest = max(biggest, abs(new - x[j]))
            x[j] = new
        if biggest < 1e-8:
            break
    return x


def cosine(a, b):
    n = np.linalg.norm(a) * np.linalg.norm(b)
    return float(a @ b / n) if n else float('nan')


def spectrum(rows):
    cnt = collections.Counter(r['context'] for r in rows if r['context'])
    return np.array([cnt[t] for t in SBS96], float)


def ab_correlation(cells):
    """Pearson correlation between cells of the haplotype-resolved allele balance per 100 kb (after Luquette et al.
    2022, Extended Data Fig. 1e), over autosomal bins called normal in both cells. NaN without CNV bins."""
    names = list(cells)
    m = np.full((len(names), len(names)), np.nan)
    data = {n: {k: v[0] for k, v in c['bins'].items() if v[1] == 'normal' and v[0] == v[0]}
            for n, c in cells.items() if c['bins']}
    for i, a in enumerate(names):
        for j, b in enumerate(names):
            if a in data and b in data:
                keys = data[a].keys() & data[b].keys()
                if len(keys) > 100:
                    x = np.array([data[a][k] for k in keys])
                    y = np.array([data[b][k] for k in keys])
                    m[i, j] = np.corrcoef(x, y)[0, 1]
    return m


def relatedness(cells, th):
    """Which cells of the batch are related, decided from the calls alone. Two cells are related if at least
    related_min_shared autosomal SNVs PASS in both AND these are at least related_min_fraction of the PASS SNVs of the
    cell with fewer. Groups = cells connected by related pairs. Returns (groups of >= 2 cells, matrix of shared
    fractions, matrix of shared counts)."""
    names = list(cells)
    passed = [{r['key'] for r in cells[n]['snvs'] if r['auto'] and r['status'] == 'PASS'} for n in names]
    count = np.zeros((len(names), len(names)), int)
    share = np.full((len(names), len(names)), np.nan)
    link = {n: n for n in names}

    def root(n):
        while link[n] != n:
            n = link[n]
        return n
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            both, small = len(passed[i] & passed[j]), min(len(passed[i]), len(passed[j]))
            count[i, j] = count[j, i] = both
            share[i, j] = share[j, i] = both / small if small else 0.0
            if both >= int(th['related_min_shared']) and share[i, j] >= float(th['related_min_fraction']):
                link[root(names[j])] = root(names[i])
    groups = collections.OrderedDict()
    for n in names:
        groups.setdefault(root(n), []).append(n)
    return [g for g in groups.values() if len(g) > 1], share, count


def shared_private(cells, group):
    """The autosomal SNVs of one group of related cells, each mutation once. shared: PASS in >= 2 cells of the group.
    private: PASS in one cell and not even a candidate in any other cell of the batch. (A call that PASSes in one cell
    and is only a candidate elsewhere is in neither.) Returns (shared, private) as {key: record}."""
    n_pass, record = collections.Counter(), {}
    for name in group:
        for r in cells[name]['snvs']:
            if r['auto'] and r['status'] == 'PASS':
                n_pass[r['key']] += 1
                record[r['key']] = r
    seen = collections.Counter()
    for c in cells.values():
        seen.update({r['key'] for r in c['snvs']})
    shared = {k: record[k] for k, n in n_pass.items() if n >= 2}
    private = {k: record[k] for k, n in n_pass.items() if n == 1 and seen[k] == 1}
    return shared, private


def artefact_fit(v, refit, minimum):
    """Refit of a 96-channel count vector. refit: (names, matrix[, n]) with the n artefact signatures (default 1) in
    the first columns. Returns (share of the artefact signatures together, weights as shares, cosine of the fit);
    None below `minimum` SNVs."""
    if refit is None or v.sum() < minimum:
        return None
    m, n = refit[1], refit[2] if len(refit) > 2 else 1
    w = nnls(m, v / v.sum())
    if not w.sum():
        return None
    return float(w[:n].sum() / w.sum()), w / w.sum(), cosine(m @ w, v / v.sum())


def signature_sets(path, wanted, extra=()):
    """Refit sets (names, matrix, number of artefact columns): the main set (first name = PTA artefact signature), the
    same set with each other PTA_* signature of the file in its place (how much the share depends on which artefact
    signature is taken), then the main set with each extra candidate artefact signature added to the artefact one."""
    if not wanted:
        return []
    names, m = read_signatures(path, [])
    if not names or wanted[0] not in names:
        print('ptato_postqc.py: WARNING artefact signature %s not in the signatures file - no artefact shares' % wanted[0])
        return []
    missing = [x for x in list(wanted[1:]) + list(extra) if x not in names]
    if missing:
        print('ptato_postqc.py: WARNING signature(s) %s not in the signatures file - left out' % ', '.join(missing))
    true = [x for x in wanted[1:] if x in names]
    arts = [[wanted[0]]] + [[x] for x in names if x.startswith('PTA_') and x != wanted[0]]
    arts += [[wanted[0], x] for x in extra if x in names and x not in true]
    return [(a + true, m[:, [names.index(x) for x in a + true]], len(a)) for a in arts]


def set_label(refit):
    """'PTA_x' or 'PTA_x + SBS54' (the artefact signatures of a refit set)."""
    return ' + '.join(refit[0][:refit[2]])


def add_shares(summaries, cells, groups, sets, th):
    """Per cell: share of the artefact signature in all, shared and private autosomal PASS SNVs."""
    minimum = int(th['spectra_min_mutations'])
    parts = [shared_private(cells, g) for g in groups]
    for s in summaries:
        gi = next((i for i, g in enumerate(groups) if s['cell'] in g), None)
        passed = [r for r in cells[s['cell']]['snvs'] if r['auto'] and r['status'] == 'PASS']
        subsets = {'all': passed, 'shared': None, 'private': None}
        if gi is not None:
            for k, kind in enumerate(('shared', 'private')):
                subsets[kind] = [r for r in passed if r['key'] in parts[gi][k]]
        s['related_group'] = '' if gi is None else gi + 1
        for kind, rows in subsets.items():
            s['snv_pass_%s' % kind if kind != 'all' else 'snv_pass_autosomal_in_refit'] = float('nan') if rows is None else len(rows)
            fit = None if rows is None or not sets else artefact_fit(spectrum(rows), sets[0], minimum)
            s['artefact_share_%s' % kind] = fit[0] if fit else float('nan')
            s['artefact_fit_cosine_%s' % kind] = fit[2] if fit else float('nan')
    for s in summaries:
        for refit in sets[1:]:                    # extra candidate artefact signatures: share with each one added
            passed = [r for r in cells[s['cell']]['snvs'] if r['auto'] and r['status'] == 'PASS']
            if refit[2] > 1:
                fit = artefact_fit(spectrum(passed), refit, minimum)
                s['artefact_share_all_with_%s' % refit[0][1]] = fit[0] if fit else float('nan')


def summarise(c, germ):
    s, ind = c['snvs'], c['indels']
    passed = [r for r in s if r['status'] == 'PASS']
    d = c['dio']
    out = collections.OrderedDict(
        cell=c['name'], snv_candidates=len(s), snv_pass=len(passed), snv_pass_autosomal=sum(r['auto'] for r in passed),
        indel_candidates=len(ind), indel_pass=sum(r['status'] == 'PASS' for r in ind),
        cutoff=c['cutoffs'][0], cutoff_linked_reads=c['cutoffs'][1], cutoff_cosine=c['cutoffs'][2],
        dioscuri_scored=sum(r['cls'] is not None for r in s), dioscuri_supported=sum(r['cls'] == 'supported' for r in s),
        dioscuri_intermediate=sum(r['cls'] == 'intermediate' for r in s),
        dioscuri_contradicted=sum(r['cls'] == 'contradicted' for r in s),
        dioscuri_rescued=sum(r['status'] == 'PASS' and not r['pass_p'] for r in s),
        dioscuri_removed=sum(r['status'] == 'Dioscuri_contradicted' and r['pass_p'] for r in s),
        clonal_rescue=c['clonal_rescue'],
        snv_pass_ghet_linked_percent=100.0 * sum(r['dsf'] > 0 for r in passed) / len(passed) if passed else float('nan'),
        known_variant_would_pass=sum(r['status'] == 'Known_variant' for r in s),
        fail_flag_would_pass=sum(r['status'] == 'Fail_flag' for r in s),
        dioscuri_burden=num(d.get('burden_snvs')), dioscuri_burden_low=num(d.get('burden_snvs_low')),
        dioscuri_burden_high=num(d.get('burden_snvs_high')), dioscuri_burden_posterior=num(d.get('burden_snvs_posterior')),
        stratified_pass_percent=100.0 * sum(bool(r['strat']) for r in passed) / len(passed) if passed else float('nan'))
    for k, label in (('all', 'germline'), ('gnomad', 'gnomad'), ('indel', 'germline_indel')):
        n, covered, found = germ.get(c['name'], {}).get(k, [0, 0, 0])
        out[label + '_het_sites'] = n
        out[label + '_het_covered_percent'] = 100.0 * covered / n if n else float('nan')
        out[label + '_het_recovered_percent'] = 100.0 * found / n if n else float('nan')
    r = out['germline_het_recovered_percent'] / 100.0
    out['snv_pass_autosomal_per_germline_recovery'] = out['snv_pass_autosomal'] / r if r > 0 else float('nan')
    return out


# ------------------------------------------------------------------------------------------------------------- drawing
def fmt(x, digits=0, suffix=''):
    if isinstance(x, str):
        return x
    return 'NA' if x != x else ('{:,.%df}' % digits).format(x) + suffix


def page(title, note=''):
    fig = plt.figure(figsize=A4)
    fig.text(0.04, 0.962, title, fontsize=13, weight='bold')
    if note:
        fig.text(0.04, 0.94, textwrap.fill(note, 175), va='top', linespacing=1.35)
    return fig


def table(ax, header, rows, widths=None, size=7, header_lines=2):
    ax.axis('off')
    t = ax.table(cellText=rows, colLabels=header, loc='upper left', cellLoc='right', colWidths=widths)
    t.auto_set_font_size(False)
    t.set_fontsize(size)
    t.scale(1, 1.15)
    for (r, _), cell in t.get_celld().items():
        cell.set_linewidth(0)
        if r == 0:
            cell.set_text_props(weight='bold')
            cell.set_height(cell.get_height() * header_lines)
        elif r % 2 == 0:
            cell.set_facecolor('#f1f0ec')


def heatmap(ax, m, labels, title, vmin, vmax, values=True):
    im = ax.imshow(m, cmap='Blues', vmin=vmin, vmax=vmax, aspect='equal')
    ax.set_xticks(range(len(labels)), labels, rotation=90, fontsize=6)
    ax.set_yticks(range(len(labels)), labels, fontsize=6)
    ax.set_title(title)
    if values and len(labels) <= 16:
        for i in range(len(labels)):
            for j in range(len(labels)):
                if m[i, j] == m[i, j]:
                    ax.text(j, i, '%.2f' % m[i, j], ha='center', va='center', fontsize=4.8,
                            color='white' if m[i, j] > (vmin + vmax) / 2 else INK)
    return im


def batch_pages(pdf, run, summaries, cells, corr):
    chunk = 24
    for start in range(0, len(summaries), chunk):
        part = summaries[start:start + chunk]
        fig = page('%s: PostQC, batch overview' % run,
                   'PASS = PTATO_STATUS PASS (autosomes and sex chromosomes). gHet-linked: PASS SNVs with linked-read '
                   'evidence (a read pair also covers a germline het SNV). Dioscuri rescued / removed: PASS although PTAprob '
                   'is above the cutoff / not PASS although it is at or below it. Clonal rescue: not PASS in this cell but '
                   'confirmed in other cells (flag PTATO_CLONAL_RESCUE; not counted as PASS). Het recovery: share of the '
                   "normal's heterozygous SNVs / indels the cell would call (candidate calling only, not the PTAprob "
                   'filter). gnomAD calls that would pass indicate germline leakage.')
        rows = [[s['cell'], fmt(s['snv_candidates']), fmt(s['snv_pass']), fmt(s['snv_pass_ghet_linked_percent'], 1, '%'),
                 fmt(s['indel_pass']), fmt(s['cutoff'], 3), fmt(s['dioscuri_rescued']), fmt(s['dioscuri_removed']),
                 fmt(s['clonal_rescue']),
                 '%s (%s-%s)' % (fmt(s['dioscuri_burden']), fmt(s['dioscuri_burden_low']), fmt(s['dioscuri_burden_high'])),
                 fmt(s['germline_het_recovered_percent'], 1, '%'), fmt(s['germline_indel_het_recovered_percent'], 1, '%'),
                 fmt(s['known_variant_would_pass']), fmt(s['stratified_pass_percent'], 1, '%')] for s in part]
        table(fig.add_axes([0.02, 0.07, 0.96, 0.75]),
              ['Cell', 'SNV\ncandidates', 'SNV\nPASS*', 'PASS SNVs\ngHet-\nlinked', 'Indel\nPASS*', 'PTAprob\ncutoff',
               'Dioscuri\nrescued', 'Dioscuri\nremoved', 'Clonal\nrescue', 'Dioscuri SNV\nburden\u2020 (95%)',
               'Germline\nhet SNV\nrecovery', 'Germline\nhet indel\nrecovery', 'gnomAD\nwould\npass', 'PASS in\nstratif.'],
              rows, [0.12, 0.065, 0.055, 0.07, 0.055, 0.058, 0.065, 0.065, 0.055, 0.12, 0.068, 0.068, 0.056, 0.058],
              size=6.5, header_lines=3)
        fig.text(0.02, 0.018, '* Call counts, NOT corrected for the callable fraction of the genome: not a mutation burden.\n'
                 '\u2020 Autosomal SNVs per diploid genome, already scaled for linked-read coverage; a lower bound (losses at '
                 'candidate calling are not corrected).', fontsize=7)
        pdf.savefig(fig)
        plt.close(fig)
    names = [s['cell'] for s in summaries]
    fig = page('%s: burden, germline recovery and allele-balance correlation' % run,
               'Right: correlation between cells of the haplotype-resolved allele balance in 100 kb bins without copy-number '
               'calls (after Luquette et al. 2022, Extended Data Fig. 1e). PTA imbalance is largely random, so unrelated '
               'amplifications correlate weakly; a high value points to a shared event, a shared bias or mixed-up material.')
    x = np.arange(len(names))
    ax = fig.add_axes([0.07, 0.52, 0.42, 0.34])
    ax.bar(x - 0.2, [s['snv_pass_autosomal'] for s in summaries], 0.4, color=BLUE, label='PTATO PASS count, autosomal (not corrected for callable fraction)')
    ax.bar(x + 0.2, [s['dioscuri_burden'] for s in summaries], 0.4, color=GREY, label='Dioscuri burden, autosomal (corrected for linked-read coverage)')
    ax.set_xticks(x, [])
    ax.set_ylabel('SNVs')
    ax.legend(fontsize=7, loc='lower left', bbox_to_anchor=(0, 1.0))
    bx = fig.add_axes([0.07, 0.17, 0.42, 0.27])
    bx.bar(x - 0.2, [s['germline_het_covered_percent'] for s in summaries], 0.4, color=GREY, label='Covered')
    bx.bar(x + 0.2, [s['germline_het_recovered_percent'] for s in summaries], 0.4, color=AQUA, label='Recovered')
    bx.set_xticks(x, names, rotation=90, fontsize=6)
    bx.set_ylim(0, 100)
    bx.set_ylabel('Germline het SNVs (%)')
    if any(s['germline_het_sites'] for s in summaries):
        bx.legend(loc='lower right', bbox_to_anchor=(1, 1.0), ncol=2)
    else:
        bx.text(0.5, 0.5, 'No germline VCF given', transform=bx.transAxes, ha='center')
    cx = fig.add_axes([0.62, 0.17, 0.33, 0.66])
    if np.isfinite(corr).any():
        off = np.where(np.eye(len(names), dtype=bool), np.nan, corr)       # the diagonal is left blank
        top = max(0.1, float(np.nanmax(off))) if np.isfinite(off).any() else 1.0
        im = heatmap(cx, off, names, 'Allele-balance correlation', 0, top)
        fig.colorbar(im, cax=cx.inset_axes([1.03, 0, 0.04, 1]))
    else:
        cx.axis('off')
        cx.text(0.5, 0.5, 'No CNV bins (CNV stage off)', ha='center')
    pdf.savefig(fig)
    plt.close(fig)


def spectrum_axis(fig, box, v, title):
    ax = fig.add_axes(box)
    ax.bar(range(96), v / max(1.0, v.sum()), color=SUB_COLOURS, width=0.7)
    ax.set_xlim(-0.7, 95.7)
    ax.set_xticks([])
    ax.tick_params(labelsize=6)
    ax.set_ylabel('Share', fontsize=7)
    ax.set_title(title, fontsize=8, pad=2)
    return ax


def relatedness_page(pdf, run, summaries, groups, share, count, sets, th):
    names = [s['cell'] for s in summaries]
    note = ('Cells are related if >= %s autosomal SNVs PASS in both and these are >= %s%% of the PASS SNVs of the smaller cell '
            '([PostQC] in thresholds.ini). %s' % (th['related_min_shared'], fmt(100 * float(th['related_min_fraction']), 0),
            'Related groups: ' + '; '.join('%d: %d cells' % (i + 1, len(g)) for i, g in enumerate(groups)) + '.' if groups else
            'No related cells found: there are no shared / private pages.'))
    if sets:
        note += (' Artefact share: share of %s in a refit of the autosomal PASS SNVs with %s (needs >= %s SNVs). It is a '
                 'model estimate, not a count of false calls.' % (sets[0][0][0], ', '.join(sets[0][0][1:]), th['spectra_min_mutations']))
        poor = ['%s %s %.2f' % (s['cell'], kind, s['artefact_fit_cosine_%s' % kind]) for s in summaries
                for kind in ('all', 'shared', 'private') if s['artefact_fit_cosine_%s' % kind] < FIT_COSINE_MIN]
        if poor:
            note += (' Hatched: refit cosine below %.1f, the set does not describe these SNVs well and the share is not '
                     'reliable (%s).' % (FIT_COSINE_MIN, '; '.join(poor[:6]) + ('; ...' if len(poor) > 6 else '')))
        extra = [refit[0][1] for refit in sets if refit[2] > 1]
        if extra:
            note += (' Other candidate artefact signatures (%s): artefact share with each added, in the .txt table '
                     '(artefact_share_all_with_*) and the shared / private pages.' % ', '.join(extra))
    fig = page('%s: relatedness and PTA artefact signature share' % run, note)
    ax = fig.add_axes([0.11, 0.22, 0.36, 0.58])
    if len(names) > 1:
        im = heatmap(ax, 100 * share, names, 'PASS SNVs shared (% of the smaller cell)', 0, max(10.0, float(np.nanmax(share)) * 100), values=False)
        if len(names) <= 16:
            for i in range(len(names)):
                for j in range(len(names)):
                    if i != j:
                        ax.text(j, i, '%d' % count[i, j], ha='center', va='center', fontsize=4.8,
                                color='white' if share[i, j] > 0.4 else INK)
        fig.colorbar(im, cax=ax.inset_axes([1.02, 0, 0.025, 1]))
        fig.text(0.11, 0.1, 'Numbers: SNVs that PASS in both cells.', fontsize=7)
    else:
        ax.axis('off')
        ax.text(0.5, 0.5, 'One cell only', ha='center')
    bx = fig.add_axes([0.6, 0.22, 0.36, 0.58])
    x = np.arange(len(names))
    for k, (kind, colour, label) in enumerate((('all', GREY, 'All PASS'), ('shared', AQUA, 'Shared'), ('private', VIOLET, 'Private'))):
        bars = bx.bar(x + 0.27 * (k - 1), [100 * s['artefact_share_%s' % kind] for s in summaries], 0.27, color=colour,
                      label=label)
        for bar, s in zip(bars, summaries):
            if s.get('artefact_fit_cosine_%s' % kind, 1.0) < FIT_COSINE_MIN:
                bar.set_hatch('////')
                bar.set_edgecolor(INK)
    bx.set_xticks(x, names, rotation=90, fontsize=6)
    bx.set_ylim(0, 100)
    bx.set_ylabel('Artefact signature share (%)')
    bx.set_title('Per cell')
    if sets:
        bx.legend(fontsize=7)
    else:
        bx.text(0.5, 0.5, 'No signatures file', transform=bx.transAxes, ha='center')
    pdf.savefig(fig)
    plt.close(fig)


def group_page(pdf, run, number, group, cells, summaries, sets, th):
    minimum = int(th['spectra_min_mutations'])
    shared, private = shared_private(cells, group)
    parts = [('Shared', shared, AQUA), ('Private', private, VIOLET)]
    vectors = [spectrum(d.values()) for _, d, _ in parts]
    fig = page('%s: shared and private SNVs, related group %d (%d cells)' % (run, number, len(group)),
               'Autosomal PASS SNVs, each mutation once. Shared = PASS in >= 2 cells of the group (seen in independent '
               'amplifications, so few PTA artefacts). Private = PASS in one cell and not a candidate in any other cell. A '
               'difference between the two points to artefacts among the private calls, but late mutational processes (for '
               'example treatment) can also cause it. Cells: %s.' % ', '.join(group))
    for i, ((label, d, _), v) in enumerate(zip(parts, vectors)):
        cpg = 100.0 * sum(v[k] for k, t in enumerate(SBS96) if '[C>T]G' in t) / max(1.0, v.sum())
        title = '%s (n = %s; C>T %s, C>T at CpG %s)' % (label, fmt(v.sum()), fmt(100 * v[32:48].sum() / max(1.0, v.sum()), 0, '%'), fmt(cpg, 0, '%'))
        if i:
            title += ', cosine to shared %s' % fmt(cosine(v, vectors[0]), 2)
        spectrum_axis(fig, [0.05, 0.7 - 0.14 * i, 0.6, 0.1], v, title)
    for j, sub in enumerate(('C>A', 'C>G', 'C>T', 'T>A', 'T>C', 'T>G')):
        fig.text(0.05 + 0.6 * (j * 16 + 8) / 96, 0.535, sub, ha='center', fontsize=7.5)

    gx = fig.add_axes([0.79, 0.54, 0.18, 0.27])
    gx.set_title('Signature refit')
    fits = [artefact_fit(v, sets[0], minimum) if sets else None for v in vectors]
    if any(fits):
        names = sets[0][0]
        y = np.arange(len(names))[::-1]
        for k, ((label, _, colour), fit) in enumerate(zip(parts, fits)):
            if fit:
                gx.barh(y + 0.2 - 0.4 * k, 100 * fit[1], 0.4, color=colour, label='%s (fit cosine %.2f)' % (label, fit[2]))
        gx.set_yticks(y, [n + ' (artefact)' if i == 0 else n for i, n in enumerate(names)], fontsize=6.5)
        gx.set_xlabel('Share of SNVs (%)')
        gx.legend(fontsize=6, loc='upper left', bbox_to_anchor=(-0.15, -0.2))
    else:
        gx.axis('off')
        gx.text(0.5, 0.5, 'No signatures file or too few SNVs', ha='center')

    ax = fig.add_axes([0.05, 0.05, 0.3, 0.32])
    ax.set_title('Artefact share by choice of artefact signature')
    if sets:
        rows = []
        for refit in sets:
            out = [set_label(refit)]
            for v in vectors:
                fit = artefact_fit(v, refit, minimum)
                out += [fmt(100 * fit[0], 0, '%') if fit else 'NA', fmt(fit[2], 3) if fit else 'NA']
            rows.append(out)
        table(ax, ['Artefact signature', 'Shared', 'Fit\ncosine', 'Private', 'Fit\ncosine'], rows, [0.4, 0.15, 0.15, 0.15, 0.15])
    else:
        ax.axis('off')
    bx = fig.add_axes([0.45, 0.05, 0.52, 0.32])
    bx.set_title('Per cell (PASS calls of that cell)')
    rows = [[s['cell'], fmt(s['snv_pass_shared']), fmt(s['snv_pass_private']), fmt(100 * s['artefact_share_shared'], 0, '%'),
             fmt(100 * s['artefact_share_private'], 0, '%'), fmt(100 * s['artefact_share_all'], 0, '%')]
            for s in summaries if s['cell'] in group]
    table(bx, ['Cell', 'Shared\nSNVs', 'Private\nSNVs', 'Artefact\nshared', 'Artefact\nprivate', 'Artefact\nall'], rows[:18],
          [0.25, 0.13, 0.13, 0.13, 0.13, 0.13])
    if len(rows) > 18:
        fig.text(0.45, 0.02, '%d more cells: see the .txt table.' % (len(rows) - 18), fontsize=7)
    pdf.savefig(fig)
    plt.close(fig)


def cell_filter_page(pdf, c, s, th):
    name = c['name']
    fig = page('%s: calls and filtering' % name,
               '%s SNV candidates, %s PASS. PTAprob cutoff %s (linked reads %s, cosine %s; the linked-read half is used only '
               'if its precision reaches %s). Dioscuri: %s supported, %s intermediate, %s contradicted; %s rescued above the '
               'cutoff, %s removed below it. Noise: epsilon %s, q %s; phase agreement %s; purity (admixture) %s.' % (
                   fmt(s['snv_candidates']), fmt(s['snv_pass']), fmt(s['cutoff'], 3), fmt(s['cutoff_linked_reads'], 3),
                   fmt(s['cutoff_cosine'], 3), th['dioscuri_min_precision'], fmt(s['dioscuri_supported']),
                   fmt(s['dioscuri_intermediate']), fmt(s['dioscuri_contradicted']), fmt(s['dioscuri_rescued']), fmt(s['dioscuri_removed']),
                   fmt(num(c['dio'].get('epsilon')), 4), fmt(num(c['dio'].get('noise_q')), 3),
                   fmt(num(c['dio'].get('ghet_phase_agreement')), 3), fmt(num(c['dio'].get('purity_admixture')), 2)))
    rows = [r for r in c['snvs'] if r['p'] == r['p']]
    cut = s['cutoff']
    ax = fig.add_axes([0.06, 0.55, 0.26, 0.29])
    for cls, colour in CLASSES:
        v = [r['p'] for r in rows if r['cls'] == cls]
        if v:
            ax.hist(v, bins=np.linspace(0, 1, 41), histtype='step', color=colour, lw=1.5,
                    label='%s (%s)' % ((cls or 'unscored').capitalize(), fmt(len(v))))
    ax.axvline(cut, color=INK, lw=1, ls=':', label='Cutoff used')
    ax.set_xlim(0, 1)
    ax.set_xlabel('PTAprob')
    ax.set_ylabel('Candidates')
    ax.set_title('PTAprob by Dioscuri class')
    ax.legend(fontsize=6)
    bx = fig.add_axes([0.39, 0.55, 0.26, 0.29])
    for cls, colour in CLASSES[:3]:
        q = [r for r in rows if r['cls'] == cls and r['ds'] == r['ds']]
        if q:
            bx.scatter([r['p'] for r in q], [r['ds'] for r in q], s=3, c=colour, lw=0, alpha=0.4)
    bx.set_yscale('symlog', linthresh=1)
    bx.set_ylim(-0.1, None)
    bx.set_xlim(0, 1)
    bx.axvline(cut, color=INK, lw=1, ls=':')
    bx.set_xlabel('PTAprob')
    bx.set_ylabel('Dioscuri score (DS)')
    bx.set_title('PTAprob against DS')
    px = fig.add_axes([0.72, 0.55, 0.25, 0.29])
    if c['table']:
        grid = [num(r['PTAprob_cutoff']) for r in c['table']]
        px.plot(grid, [num(r['precision']) for r in c['table']], color=BLUE, lw=1.5, label='Precision: supported share')
        px.plot(grid, [num(r['recall']) for r in c['table']], color=AQUA, lw=1.5, ls='--', label='Recall: supported retained')
        px.axhline(num(th['dioscuri_min_precision']), color=GREY, lw=1)
        px.axvline(cut, color=INK, lw=1, ls=':', label='Cutoff used')
        first = c['table'][0]
        n_true = num(first.get('TP')) + num(first.get('FN'))
        n_false = num(first.get('FP')) + num(first.get('TN'))
        px.legend(loc='center right', fontsize=5.5, title='%s supported, %s contradicted' % (fmt(n_true), fmt(n_false)),
                  title_fontsize=5.5)
    px.set_xlim(0, 1)
    px.set_ylim(0, 1.02)
    px.set_xlabel('PTAprob cutoff')
    px.set_title('Cutoff tested on linked-read calls')

    # the cosine-similarity clustering behind the second half of the cutoff
    hx = fig.add_axes([0.06, 0.09, 0.27, 0.34])
    if c['cosine']:
        labels = [r['cutoff'] for r in c['cosine']]
        m = np.array([[num(r[k]) for k in labels] for r in c['cosine']])
        im = hx.imshow(m, cmap='Blues', vmin=float(np.nanquantile(m, 0.05)), vmax=1, aspect='equal')
        ticks = range(0, len(labels), 4)
        hx.set_xticks(ticks, [labels[i] for i in ticks], rotation=90, fontsize=6)
        hx.set_yticks(ticks, [labels[i] for i in ticks], fontsize=6)
        hx.set_xlabel('PTAprob cutoff')
        hx.set_ylabel('PTAprob cutoff')
        fig.colorbar(im, cax=hx.inset_axes([1.02, 0, 0.035, 1]))
        kx = fig.add_axes([0.43, 0.09, 0.22, 0.34])
        grid = [num(x) for x in labels]
        group = [r['cluster'] for r in c['cosine']]
        colours = {'1': BLUE, '2': AQUA, '3': YELLOW, '4': RED}
        for i in range(1, len(group)):                              # cluster boundaries on the heatmap
            if group[i] != group[i - 1]:
                hx.axhline(i - 0.5, color=INK, lw=0.8)
                hx.axvline(i - 0.5, color=INK, lw=0.8)
        for i, g in enumerate(group):                               # cluster colour strip above it
            if g in colours:
                hx.add_patch(plt.Rectangle((i - 0.5, -2.1), 1, 1.4, color=colours[g], clip_on=False, lw=0))
        for g in sorted(set(group) - {'NA'}):
            idx = [i for i, v in enumerate(group) if v == g]
            kx.plot([grid[i] for i in idx], [num(c['cosine'][i]['n_pass']) for i in idx], 'o', ms=4, color=colours.get(g, GREY),
                    label='Cluster %s' % g)
        reps = c['replicates']
        if reps:
            kx.axvspan(min(reps), max(reps), color=GREY, alpha=0.25, lw=0, label='Range of noisy repeats')
        third = [grid[i] for i, v in enumerate(group) if v == '3']
        if third:
            kx.axvline(sum(third) / len(third), color=GREY, lw=1.2, ls='-.', label='Mean of cluster 3 dots (no noise)')
        if abs(cut - s['cutoff_cosine']) < 1e-6:
            kx.axvline(cut, color=INK, lw=1.2, ls=':', label='Cutoff used = cosine cutoff')
        else:
            kx.axvline(s['cutoff_cosine'], color=VIOLET, lw=1.2, ls='--', label='Cosine cutoff')
            if s['cutoff_linked_reads'] == s['cutoff_linked_reads']:
                kx.axvline(s['cutoff_linked_reads'], color=BLUE, lw=0.8, label='Linked-read cutoff')
            kx.axvline(cut, color=INK, lw=1.2, ls=':', label='Cutoff used')
        kx.set_xlabel('PTAprob cutoff')
        kx.set_ylabel('SNVs retained')
        kx.set_title('Clusters of the cutoffs')
        kx.legend(fontsize=5.5, loc='upper left', frameon=True, framealpha=0.9, edgecolor='none')
    else:
        hx.axis('off')
        hx.text(0.5, 0.5, 'No clustering table', ha='center')
    hx.set_title('Cosine similarity of PASS spectra', pad=19)
    fig.text(0.04, 0.012, 'Cosine cutoff = median over repeats, each with small random noise on PTAprob, of the mean cutoff in '
             'cluster 3 of 4.\nDots, colours and lines show the clustering WITHOUT noise, so its cluster 3 mean can differ. The first 7 '
             'cutoffs are not clustered.', fontsize=7, linespacing=1.3)
    dx = fig.add_axes([0.72, 0.09, 0.25, 0.34])
    if rows:
        grid = np.arange(0.05, 0.901, 0.01)
        auto = [r for r in rows if r['auto'] and not r['known'] and not r['failflag']]
        for override, colour, style, label in ((True, BLUE, '-', 'With Dioscuri'), (False, AQUA, '--', 'PTAprob alone')):
            n = []
            for g in grid:
                total = 0
                for r in auto:
                    ok = r['p'] <= g
                    if override and r['cls'] and not r['region']:
                        ok = True if r['cls'] == 'supported' else False if r['cls'] == 'contradicted' else ok
                    total += ok
                n.append(total)
            dx.plot(grid, n, color=colour, ls=style, lw=1.5, label=label)
        if s['dioscuri_burden'] == s['dioscuri_burden']:
            dx.axhspan(s['dioscuri_burden_low'], s['dioscuri_burden_high'], color=INK, alpha=0.1, lw=0)
            dx.axhline(s['dioscuri_burden'], color=INK, lw=1, label='Dioscuri burden (95%)')
        dx.axvline(cut, color=INK, lw=1, ls=':', label='Cutoff used')
        dx.legend(fontsize=6)
    dx.set_xlabel('PTAprob cutoff')
    dx.set_ylabel('Autosomal SNVs')
    dx.set_title('Burden against the cutoff')
    pdf.savefig(fig)
    plt.close(fig)


def cell_quality_page(pdf, c, s, sig_names, sig_matrix, corr_row, names, artefact=None):
    name = c['name']
    fig = page('%s: spectra, signatures and quality' % name,
               'Burden: %s autosomal PASS SNVs; Dioscuri %s (%s-%s), posterior-weighted %s. Germline het recovery %s (covered '
               '%s; gnomAD sites %s); PASS / recovery = %s (indicative only: not corrected for PTAprob losses). gnomAD variants '
               'that would pass: %s; panel-of-normals: %s.' % (
                   fmt(s['snv_pass_autosomal']), fmt(s['dioscuri_burden']), fmt(s['dioscuri_burden_low']),
                   fmt(s['dioscuri_burden_high']), fmt(s['dioscuri_burden_posterior']),
                   fmt(s['germline_het_recovered_percent'], 1, '%'), fmt(s['germline_het_covered_percent'], 1, '%'),
                   fmt(s['gnomad_het_recovered_percent'], 1, '%'), fmt(s['snv_pass_autosomal_per_germline_recovery']),
                   fmt(s['known_variant_would_pass']), fmt(s['fail_flag_would_pass'])))
    snv = c['snvs']
    sets = [('PASS', [r for r in snv if r['status'] == 'PASS']),
            ('Not PASS', [r for r in snv if r['status'] != 'PASS']),
            ('Rescued by Dioscuri', [r for r in snv if r['status'] == 'PASS' and not r['pass_p']]),
            ('Removed by Dioscuri', [r for r in snv if r['status'] == 'Dioscuri_contradicted' and r['pass_p']])]
    spectra = {label: spectrum(rr) for label, rr in sets}
    for i, (label, rr) in enumerate(sets):
        v = spectra[label]
        like = [] if label == 'PASS' else ['PASS %s' % fmt(cosine(v, spectra['PASS']), 2)]
        if label != 'Not PASS':
            like.append('Not PASS %s' % fmt(cosine(v, spectra['Not PASS']), 2))
        if artefact:
            like.append('%s (artefact) %s' % (artefact[0], fmt(cosine(v, artefact[1]), 2)))
        ax = fig.add_axes([0.05, 0.765 - 0.105 * i, 0.6, 0.07])
        ax.bar(range(96), v / max(1.0, v.sum()), color=SUB_COLOURS, width=0.7)
        ax.set_xlim(-0.7, 95.7)
        ax.set_xticks([])
        ax.tick_params(labelsize=6)
        ax.set_ylabel('Share', fontsize=7)
        ax.set_title('%s (n = %s); cosine to %s' % (label, fmt(v.sum()), ', '.join(like)), fontsize=7.5, pad=2)
    for j, sub in enumerate(('C>A', 'C>G', 'C>T', 'T>A', 'T>C', 'T>G')):
        fig.text(0.05 + 0.6 * (j * 16 + 8) / 96, 0.425, sub, ha='center', fontsize=7.5)

    gx = fig.add_axes([0.78, 0.5, 0.19, 0.33])
    if sig_names:
        share = {}
        for label in ('PASS', 'Not PASS'):
            v = spectra[label]
            if v.sum():
                w = nnls(sig_matrix, v / v.sum())
                share[label] = (w / w.sum() if w.sum() else w, cosine(sig_matrix @ w, v / v.sum()))
        y = np.arange(len(sig_names))[::-1]
        for k, (label, colour) in enumerate((('PASS', BLUE), ('Not PASS', GREY))):
            if label in share:
                gx.barh(y + 0.2 - 0.4 * k, 100 * share[label][0], 0.4, color=colour,
                        label='%s (fit cosine %.2f)' % (label, share[label][1]))
        gx.set_yticks(y, sig_names, fontsize=6.5)
        gx.set_xlabel('Share of SNVs (%)')
        gx.legend(fontsize=6, loc='upper left', bbox_to_anchor=(-0.1, -0.17))
    else:
        gx.axis('off')
        gx.text(0.5, 0.5, 'No signatures file', ha='center')
    gx.set_title('Signature refit')

    ax = fig.add_axes([0.05, 0.09, 0.18, 0.26])
    for label, rows, colour in (('PASS', sets[0][1], BLUE), ('Not PASS', sets[1][1], GREY)):
        v = [r['vaf'] for r in rows if r['vaf'] == r['vaf']]
        if v:
            ax.hist(v, bins=np.linspace(0, 1, 21), weights=np.ones(len(v)) / len(v), histtype='step', color=colour, lw=1.5, label=label)
    ax.set_xlabel('Variant allele fraction')
    ax.set_ylabel('Share')
    ax.set_title('VAF')
    ax.legend(fontsize=6)

    bx = fig.add_axes([0.34, 0.09, 0.14, 0.26])
    y = np.arange(len(STATUSES))[::-1]
    for k, (rows, label) in enumerate(((snv, 'SNVs'), (c['indels'], 'Indels'))):
        n = [sum(r['status'] == st for r in rows) for st, _ in STATUSES]
        bx.barh(y + 0.2 - 0.4 * k, n, 0.4, color=BLUE if k == 0 else AQUA, label=label)
    bx.set_yticks(y, [st.replace('_', ' ') for st, _ in STATUSES], fontsize=6.5)
    bx.set_xlabel('Candidates')
    bx.set_title('PTATO status')
    bx.legend(fontsize=6)

    cx = fig.add_axes([0.66, 0.09, 0.1, 0.26])
    labels = sorted({x for r in snv for x in r['strat']}, key=lambda k: -sum(k in r['strat'] for r in snv))[:7]
    if labels:
        y = np.arange(len(labels))[::-1]
        for k, (rows, colour, label) in enumerate(((sets[0][1], BLUE, 'PASS'), (sets[1][1], GREY, 'Not PASS'))):
            cx.barh(y + 0.2 - 0.4 * k, [100.0 * sum(x in r['strat'] for r in rows) / max(1, len(rows)) for x in labels], 0.4,
                    color=colour, label=label)
        cx.set_yticks(y, [STRAT_SHORT.get(x, x.replace('GIAB_', '').replace('_', ' ')) for x in labels], fontsize=6)
        cx.set_xlabel('SNVs (%)')
        cx.legend(fontsize=6)
    else:
        cx.axis('off')
        cx.text(0.5, 0.5, 'No STRATIFICATION', ha='center')
    cx.set_title('Stratification regions')

    dx = fig.add_axes([0.82, 0.12, 0.15, 0.23])
    others = [(n, v) for n, v in zip(names, corr_row) if n != name and v == v]
    if others:
        dx.bar(range(len(others)), [v for _, v in others], color=VIOLET)
        dx.set_xticks(range(len(others)), [n[-6:] for n, _ in others], rotation=90, fontsize=5.5)
        dx.set_ylabel('Correlation')
    else:
        dx.axis('off')
        dx.text(0.5, 0.5, 'No CNV bins', ha='center')
    dx.set_title('Allele balance with others')
    pdf.savefig(fig)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--dir', required=True)
    ap.add_argument('--run', required=True)
    ap.add_argument('--out', required=True, help='prefix of <out>.pdf and <out>.txt')
    ap.add_argument('--germline-vcf')
    ap.add_argument('--normal-sample')
    ap.add_argument('--cnv-regions')
    ap.add_argument('--thresholds')
    ap.add_argument('--signatures')
    ap.add_argument('--signature-names', help='comma-separated, the artefact signature first (the pipeline gives '
                                              'thresholds.ini [Signatures] artefact + params.signature_set)')
    ap.add_argument('--extra-artefacts', default='', help='comma-separated other candidate artefact signatures')
    a = ap.parse_args(argv)
    th = read_thresholds(a.thresholds)
    cells = load_cells(a.dir, a.run)
    if not cells:
        sys.exit('ptato_postqc.py: no <cell>.snvs.ptato(.annotated).vcf in %s' % a.dir)
    germ = {}
    if a.germline_vcf and a.normal_sample:
        regions = read_tsv(a.cnv_regions) if a.cnv_regions and os.path.getsize(a.cnv_regions) else []
        germ = germline_recovery(a.germline_vcf, a.normal_sample, list(cells), regions, th)
    sig_names, sig_matrix = [], None
    if a.signatures:
        wanted = [x.strip() for x in (a.signature_names or th['signature_check']).split(',') if x.strip()]
        sig_names, sig_matrix = read_signatures(a.signatures, wanted)
    summaries = [summarise(c, germ) for c in cells.values()]
    corr = ab_correlation(cells)
    wanted = [x.strip() for x in (a.signature_names or th['signature_check']).split(',') if x.strip()]
    extra = [x.strip() for x in a.extra_artefacts.split(',') if x.strip()]
    sets = signature_sets(a.signatures, wanted, extra) if a.signatures else []
    groups, share, count = relatedness(cells, th)
    add_shares(summaries, cells, groups, sets, th)
    with open(a.out + '.txt', 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(summaries[0].keys())
        for s in summaries:
            w.writerow(['%.6g' % v if isinstance(v, float) else v for v in s.values()])
    with PdfPages(a.out + '.pdf') as pdf:
        batch_pages(pdf, a.run, summaries, cells, corr)
        relatedness_page(pdf, a.run, summaries, groups, share, count, sets, th)
        minimum = int(th['spectra_min_mutations'])
        for i, g in enumerate(groups):
            if len(shared_private(cells, g)[0]) >= minimum:
                group_page(pdf, a.run, i + 1, g, cells, summaries, sets, th)
            else:
                print('ptato_postqc.py: related group %d has fewer than %d shared SNVs: no shared / private page' % (i + 1, minimum))
        for i, (c, s) in enumerate(zip(cells.values(), summaries)):
            cell_filter_page(pdf, c, s, th)
            cell_quality_page(pdf, c, s, sig_names, sig_matrix, corr[i], list(cells),
                              (sets[0][0][0], sets[0][1][:, 0]) if sets else None)
    print('ptato_postqc.py %s: %d cells, germline recovery %s, signatures %d' % (
        VERSION, len(cells), 'yes' if germ else 'no', len(sig_names)))


if __name__ == '__main__':
    main()
