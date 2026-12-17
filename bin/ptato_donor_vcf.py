#!/usr/bin/env python3
"""
ptato_donor_vcf.py - one annotated VCF per batch with every variant PTATO scored in any cell (phase B3).

    ptato_donor_vcf.py --run <run_id> --samples s1,s2 --snv-scored a,b --snv-pass a,b --indel-scored a,b \
        --indel-pass a,b --dioscuri a,b --cutoff a,b --out <run_id>.ptato.donor.vcf [--purity-warn 0.03]

Comma-separated lists in the same cell order (per cell: PTATO's scored SNV VCF, its filtered (PASS) SNV VCF, the
scored and filtered indel VCFs, the Dioscuri VCF, ptaprobcutoff.txt). Sites: every SNV / indel scored in >= 1 cell,
in the contig order of the first scored VCF's header. One column per cell, FORMAT:
  GT   genotype (from the cell's scored VCF)      PTA  PTAprob used (model 1; model 2 / 3 when missing)
  PTP  1 = PASS in this cell, 0 = FAIL
  DS   Dioscuri score    DSP  Dioscuri P(artefact)    DSC  Dioscuri class    DSR  copy-number / LOH region (Dioscuri)
(PASS: Dioscuri decides the calls it classes supported / contradicted outside DSR regions; PTAprob the rest)
(not PP / PS: reserved VCF FORMAT keys - genotype posteriors and phase set)
INFO: TYPE (SNV / INDEL), NCALLED (cells with the variant), NPASS (cells where it passes). The header has each
cell's cutoff (##PTATO_cutoff) and Dioscuri purity (##PTATO_dioscuri). A cell without the variant: '.'. Standard library only (bgzip/tabix afterwards).
--flags F1,F2: INFO flags copied per site when set in any cell's scored record (declared if a scored VCF declares
them), e.g. the exclude-list flags MIDDELKAMP_RECURRENT_INDEL, CRITICAL_MASS_RECURRENT_INDEL,
PTA_HOMOPOLYMER_INSERTION and GATK_1000G_PON.
"""
import argparse
import gzip
import os
import re


def opener(path):
    with open(path, 'rb') as fh:
        gz = fh.read(2) == b'\x1f\x8b'
    return gzip.open(path, 'rt') if gz else open(path)


def records(path):
    """(contig ids from the header, list of records as column lists)"""
    contigs, recs = [], []
    with opener(path) as fh:
        for line in fh:
            if line.startswith('##contig=<ID='):
                contigs.append(line[len('##contig=<ID='):].split(',')[0].split('>')[0])
            elif not line.startswith('#') and line.strip():
                recs.append(line.rstrip('\n').split('\t'))
    return contigs, recs


def header_lines(path):
    """'##' header lines"""
    out = []
    with opener(path) as fh:
        for line in fh:
            if not line.startswith('##'):
                break
            out.append(line.rstrip('\n'))
    return out


def key(c):
    return (c[0], int(c[1]), c[3], c[4])


def fmt_value(c, field, col=9):
    """FORMAT value of the sample in column col (default the first sample), or None."""
    if len(c) <= col:
        return None
    v = dict(zip(c[8].split(':'), c[col].split(':'))).get(field)
    return None if v in (None, '', '.') else v


def dioscuri_column(recs):
    """The cell's column in a Dioscuri VCF: the sample column with the most DS values (it keeps its input's samples)."""
    if not recs:
        return 9
    n = max(len(c) for c in recs)
    counts = {col: sum(1 for c in recs if fmt_value(c, 'DS', col) is not None) for col in range(9, n)}
    return max(counts, key=lambda col: (counts[col], -col)) if counts else 9


def sample_names(path):
    """sample names from the #CHROM line"""
    with opener(path) as fh:
        for line in fh:
            if line.startswith('#CHROM'):
                return line.rstrip('\n').split('\t')[9:]
            if not line.startswith('#'):
                break
    return []


def dioscuri_purity(path, col):
    """The cell's purity (admixture) from ##dioscuriArtefactModel (SNV fit; the line of the cell in column col), or None."""
    found = [x for x in header_lines(path)
             if x.startswith('##dioscuriArtefactModel=<') and 'Type=SNV' in x and 'Purity=' in x]
    names = sample_names(path)
    if len(found) > 1 and 0 <= col - 9 < len(names):
        found = [x for x in found if 'Sample=%s,' % names[col - 9] in x] or found
    m = re.search(r'Purity=([^,>]*)', found[0]) if found else None
    return m.group(1) if m else None


def ptaprob_used(value):
    """PTAprob 'p1,p2,p3' -> model 1, or 2 / 3 when missing (as ptatoCutoff.R / ptatoFilter.R since B1)."""
    if value is None:
        return None
    for v in value.split(','):
        if v not in ('.', 'NA', ''):
            return v
    return None


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--run', required=True)
    p.add_argument('--out', required=True)
    for opt in ('--samples', '--snv-scored', '--snv-pass', '--indel-scored', '--indel-pass', '--dioscuri', '--cutoff'):
        p.add_argument(opt, required=True)
    # admixture from which a cell gets a purity warning in the header (thresholds.ini [PTATO] dioscuri_purity_warn)
    p.add_argument('--purity-warn', type=float, default=0.03)
    # INFO key of known population variants (e.g. GNOMAD_COMMON): flagged per site as KNOWN; they never PASS
    p.add_argument('--known-info', default='')
    # INFO flags copied per site from the scored records (set in any cell), e.g. the exclude-list flags
    p.add_argument('--flags', default='')
    a = p.parse_args()
    flag_names = [f for f in a.flags.split(',') if f]
    lists = [x.split(',') for x in (a.samples, a.snv_scored, a.snv_pass, a.indel_scored, a.indel_pass, a.dioscuri, a.cutoff)]
    if len({len(x) for x in lists}) != 1:
        raise SystemExit('ptato_donor_vcf.py: the lists differ in length')
    cells = sorted(zip(*lists))
    names = [s[len(a.run) + 1:] if s.startswith(a.run + '_') else s for s, *_ in cells]

    contig_order, sites, per_cell, cutoffs, purities, known = [], {}, [], [], [], set()
    site_flags, flag_desc = {}, {}
    for sample, snv_scored, snv_pass, indel_scored, indel_pass, dioscuri, cutoff in cells:
        data = {}
        for scored, passed, vtype in ((snv_scored, snv_pass, 'SNV'), (indel_scored, indel_pass, 'INDEL')):
            contigs, recs = records(scored)
            for line in header_lines(scored):
                for f in flag_names:
                    if line.startswith('##INFO=<ID=%s,' % f) and f not in flag_desc:
                        m = re.search(r'Description="(.*)"', line)
                        flag_desc[f] = m.group(1) if m else f
            if not contig_order and contigs:
                contig_order = contigs
            pass_keys = {key(c) for c in records(passed)[1]}
            for c in recs:
                k = key(c)
                sites.setdefault(k, (vtype, '.'))   # the ID column holds VariantAnnotation row names, not IDs
                info = dict(x.split('=', 1) if '=' in x else (x, '') for x in c[7].split(';'))
                if a.known_info and info.get(a.known_info, '').split(',')[0] == '1':
                    known.add(k)
                for f in flag_names:
                    if f in info:
                        site_flags.setdefault(k, set()).add(f)
                data[k] = {'GT': fmt_value(c, 'GT'), 'PTA': ptaprob_used(fmt_value(c, 'PTAprob')),
                           'PTP': '1' if k in pass_keys else '0'}
        dio_recs = records(dioscuri)[1]
        col = dioscuri_column(dio_recs)
        for c in dio_recs:
            k = key(c)
            if k in data:
                for f in ('DS', 'DSP', 'DSC', 'DSR'):
                    data[k][f] = fmt_value(c, f, col)
        purities.append(dioscuri_purity(dioscuri, col))
        per_cell.append(data)
        with open(cutoff) as fh:
            cutoffs.append((fh.read().split() + ['NA', 'NA', 'NA'])[:3])

    rank = {c: i for i, c in enumerate(contig_order)}
    order = sorted(sites, key=lambda k: (rank.get(k[0], len(rank)), k[0], k[1], k[2], k[3]))
    fields = ['GT', 'PTA', 'PTP', 'DS', 'DSP', 'DSC', 'DSR']
    with open(a.out, 'w') as out:
        out.write('##fileformat=VCFv4.2\n')
        out.write('##source=PTATO ptato_donor_vcf.py\n')
        out.write('##PTATO_version=%s\n' % os.environ.get('PTATO_VERSION', 'unknown'))
        for c in contig_order:
            out.write('##contig=<ID=%s>\n' % c)
        out.write('##INFO=<ID=TYPE,Number=1,Type=String,Description="SNV or INDEL">\n')
        out.write('##INFO=<ID=NCALLED,Number=1,Type=Integer,Description="Cells with this variant (scored by PTATO)">\n')
        out.write('##INFO=<ID=NPASS,Number=1,Type=Integer,Description="Cells in which this variant passes PTATO">\n')
        if a.known_info:
            out.write('##INFO=<ID=KNOWN,Number=0,Type=Flag,Description="Known population variant (INFO/%s = 1 in the '
                      'candidate calls); never PASS - likely germline leakage">\n' % a.known_info)
        for f in flag_names:
            if f in flag_desc:
                out.write('##INFO=<ID=%s,Number=0,Type=Flag,Description="%s">\n' % (f, flag_desc[f]))
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write('##FORMAT=<ID=PTA,Number=1,Type=Float,Description="PTAprob used (random forest model 1; model 2 or 3 '
                  'when missing). Indels: 1 = on an indel exclude list or a C/T insertion of 5+ bases, else 0">\n')
        out.write('##FORMAT=<ID=PTP,Number=1,Type=Integer,Description="1 = PASS in this cell: Dioscuri class supported, '
                  'or no decisive Dioscuri class (or in a DSR region) and PTAprob <= the cell\'s cutoff (indels: PTA <= '
                  '0.5); never for known population variants or fail flags. 0 = FAIL">\n')
        out.write('##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dioscuri score: -10 log10 P(artefact | linked '
                  'reads), equal priors; missing = no linked-read evidence">\n')
        out.write('##FORMAT=<ID=DSP,Number=1,Type=Float,Description="Dioscuri: posterior probability of a PTA artefact '
                  '(learned per cell)">\n')
        out.write('##FORMAT=<ID=DSC,Number=1,Type=String,Description="Dioscuri class in this cell: supported (decides '
                  'PASS), contradicted (decides FAIL) or intermediate (PTAprob decides)">\n')
        out.write('##FORMAT=<ID=DSR,Number=1,Type=String,Description="Dioscuri: copy-number / LOH region of the cell '
                  '(--cnv-table); PTAprob decides here">\n')
        for n, (cut, linked, cos) in zip(names, cutoffs):
            out.write('##PTATO_cutoff=<ID=%s,Cutoff=%s,Dioscuri=%s,Cossim=%s>\n' % (n, cut, linked, cos))
        for n, pur in zip(names, purities):
            try:
                warn = 'yes' if float(pur) >= a.purity_warn else 'no'
            except (TypeError, ValueError):
                warn = 'NA'
            out.write('##PTATO_dioscuri=<ID=%s,Purity=%s,PurityWarning=%s>\n' % (n, pur if pur is not None else 'NA', warn))
        out.write('\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT'] + names) + '\n')
        for k in order:
            vtype, vid = sites[k]
            cols, n_called, n_pass = [], 0, 0
            for data in per_cell:
                d = data.get(k)
                if d is None:
                    cols.append('.')
                    continue
                n_called += 1
                n_pass += d['PTP'] == '1'
                cols.append(':'.join(d.get(f) or '.' for f in fields))
            out.write('\t'.join([k[0], str(k[1]), vid or '.', k[2], k[3], '.', '.',
                                 'TYPE=%s;NCALLED=%d;NPASS=%d%s%s' % (vtype, n_called, n_pass,
                                                                      ';KNOWN' if k in known else '',
                                                                      ''.join(';' + f for f in flag_names
                                                                              if f in site_flags.get(k, ()))),
                                 ':'.join(fields)] + cols) + '\n')


if __name__ == '__main__':
    main()
