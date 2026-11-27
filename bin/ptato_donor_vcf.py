#!/usr/bin/env python3
"""
ptato_donor_vcf.py - one annotated VCF per batch with every variant PTATO scored in any cell (phase B3).

    ptato_donor_vcf.py --run <run_id> --samples s1,s2 --snv-scored a,b --snv-pass a,b --indel-scored a,b \
        --indel-pass a,b --walker a,b --cutoff a,b --out <run_id>.ptato.donor.vcf \
        [--walker-supported-ws 1000 --walker-contradicted-ws 1]

Comma-separated lists in the same cell order (per cell: PTATO's scored SNV VCF, its filtered (PASS) SNV VCF, the
scored and filtered indel VCFs, the Walker VCF, ptaprobcutoff.txt). Sites: every SNV / indel scored in >= 1 cell,
in the contig order of the first scored VCF's header. One column per cell, FORMAT:
  GT   genotype (from the cell's scored VCF)      PTA  PTAprob used (model 1; model 2 / 3 when missing)
  PTP  1 = PASS in this cell, 0 = FAIL            WS   Walker score;  WC  1 = Walker contradicts (WS < --walker-contradicted-ws)
(not PP / PS: reserved VCF FORMAT keys - genotype posteriors and phase set)
INFO: TYPE (SNV / INDEL), NCALLED (cells with the variant), NPASS (cells where it passes). The header has each
cell's cutoff (##PTATO_cutoff). A cell without the variant: '.'. Standard library only (bgzip/tabix afterwards).
--flags F1,F2: INFO flags copied per site when set in any cell's scored record (declared if a scored VCF declares
them), e.g. the exclude-list flags MIDDELKAMP_RECURRENT_INDEL, CRITICAL_MASS_RECURRENT_INDEL,
PTA_HOMOPOLYMER_INSERTION and GATK_1000G_PON.
"""
import argparse
import gzip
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


def fmt_value(c, field):
    """FORMAT value of the first sample, or None."""
    if len(c) < 10:
        return None
    v = dict(zip(c[8].split(':'), c[9].split(':'))).get(field)
    return None if v in (None, '', '.') else v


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
    for opt in ('--samples', '--snv-scored', '--snv-pass', '--indel-scored', '--indel-pass', '--walker', '--cutoff'):
        p.add_argument(opt, required=True)
    # Walker score classes (thresholds.ini [PTATO]); defaults = Walker 2.x scale
    p.add_argument('--walker-supported-ws', type=float, default=1000.0)
    p.add_argument('--walker-contradicted-ws', type=float, default=1.0)
    # INFO key of known population variants (e.g. GNOMAD_COMMON): flagged per site as KNOWN; they never PASS
    p.add_argument('--known-info', default='')
    # INFO flags copied per site from the scored records (set in any cell), e.g. the exclude-list flags
    p.add_argument('--flags', default='')
    a = p.parse_args()
    flag_names = [f for f in a.flags.split(',') if f]
    lists = [x.split(',') for x in (a.samples, a.snv_scored, a.snv_pass, a.indel_scored, a.indel_pass, a.walker, a.cutoff)]
    if len({len(x) for x in lists}) != 1:
        raise SystemExit('ptato_donor_vcf.py: the lists differ in length')
    cells = sorted(zip(*lists))
    names = [s[len(a.run) + 1:] if s.startswith(a.run + '_') else s for s, *_ in cells]

    contig_order, sites, per_cell, cutoffs, known = [], {}, [], [], set()
    site_flags, flag_desc = {}, {}
    for sample, snv_scored, snv_pass, indel_scored, indel_pass, walker, cutoff in cells:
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
        for c in records(walker)[1]:
            k = key(c)
            if k in data:
                ws = fmt_value(c, 'WS')
                data[k]['WS'] = ws
                try:
                    data[k]['WC'] = '1' if ws is not None and float(ws) < a.walker_contradicted_ws else ('0' if ws is not None else None)
                except ValueError:
                    data[k]['WC'] = None
        per_cell.append(data)
        with open(cutoff) as fh:
            cutoffs.append((fh.read().split() + ['NA', 'NA', 'NA'])[:3])

    rank = {c: i for i, c in enumerate(contig_order)}
    order = sorted(sites, key=lambda k: (rank.get(k[0], len(rank)), k[0], k[1], k[2], k[3]))
    fields = ['GT', 'PTA', 'PTP', 'WS', 'WC']
    with open(a.out, 'w') as out:
        out.write('##fileformat=VCFv4.2\n')
        out.write('##source=PTATO 2.0.0 ptato_donor_vcf.py\n')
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
        out.write('##FORMAT=<ID=PTP,Number=1,Type=Integer,Description="1 = PASS in this cell (PTAprob <= the cell\'s '
                  'cutoff; indels: PTA <= 0.5), 0 = FAIL">\n')
        out.write('##FORMAT=<ID=WS,Number=1,Type=Float,Description="Walker score (linked reads; >= %g supports, '
                  '< %g contradicts; missing = no informative reads)">\n'
                  % (a.walker_supported_ws, a.walker_contradicted_ws))
        out.write('##FORMAT=<ID=WC,Number=1,Type=Integer,Description="1 = Walker contradicts this variant in this '
                  'cell (WS < %g)">\n' % a.walker_contradicted_ws)
        for n, (cut, walk, cos) in zip(names, cutoffs):
            out.write('##PTATO_cutoff=<ID=%s,Cutoff=%s,Walker=%s,Cossim=%s>\n' % (n, cut, walk, cos))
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
