#!/usr/bin/env python3
"""
compare_outputs.py - are two PTATO runs of the same batch identical? File by file, matched on the path relative to
each out_dir. Standard library only. Prints file paths and counts, no variant or sample data.

    python3 tools/compare_outputs.py <out_dir A> <out_dir B> [--ignore-qual-text]

- .vcf / .vcf.gz: the records compared as text (decompressed: bgzip block layout and the .tbi bytes may differ);
  header lines compared too, except lines that name a tool version, a command or a date (##*Version=, ##*Command=,
  ##fileDate, ##SnpSift*, SnpSift's ##FILTER line). --ignore-qual-text compares QUAL as a number (SnpSift wrote
  "50.0" where bcftools writes "50").
- .tsv / .txt / .csv / .bed / .len: text compared line by line.
- .rds: compared byte for byte (R serialisation of identical objects is identical).
- skipped: .tbi / .csi (follow the compressed bytes), .pdf / .html / .png (embed dates), log/ (run reports),
  work/ (a Nextflow work folder inside the out_dir), versions.yml.
Exit status 0 when every compared file is identical and both runs have the same files.
"""
import argparse
import gzip
import os
import sys

SKIP_EXT = ('.tbi', '.csi', '.pdf', '.html', '.png', '.svg')
SKIP_DIRS = ('log', 'pipeline_info', 'work')
VARYING_HEADER = ('Version=', 'Command=', '##fileDate', '##SnpSift', '##FILTER=<ID=SnpSift')


def files_of(root):
    out = {}
    for d, dirs, names in os.walk(root, followlinks=True):
        rel_d = os.path.relpath(d, root)
        if rel_d.split(os.sep)[0] in SKIP_DIRS:
            continue
        for n in names:
            if n.endswith(SKIP_EXT) or n == 'versions.yml' or n.startswith('.'):
                continue
            out[os.path.normpath(os.path.join(rel_d, n))] = os.path.join(d, n)
    return out


def opener(path):
    with open(path, 'rb') as fh:
        gz = fh.read(2) == b'\x1f\x8b'
    return gzip.open(path, 'rt') if gz else open(path)


def vcf_lines(path, numeric_qual):
    head, body = [], []
    with opener(path) as fh:
        for line in fh:
            line = line.rstrip('\n')
            if line.startswith('##'):
                if not any(v in line for v in VARYING_HEADER):
                    head.append(line)
            elif line.startswith('#'):
                head.append(line)
            else:
                if numeric_qual:
                    f = line.split('\t')
                    if len(f) > 5 and f[5] != '.':
                        try:
                            f[5] = repr(float(f[5]))
                        except ValueError:
                            pass
                    line = '\t'.join(f)
                body.append(line)
    return head, body


def text_lines(path):
    with opener(path) as fh:
        return [l.rstrip('\n') for l in fh]


def n_diff(a, b):
    """lines in one list and not the other (as multisets), and whether only the order differs"""
    from collections import Counter
    ca, cb = Counter(a), Counter(b)
    only = sum(((ca - cb) + (cb - ca)).values())
    return only, (only == 0 and a != b)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('a')
    ap.add_argument('b')
    ap.add_argument('--ignore-qual-text', action='store_true')
    args = ap.parse_args()
    fa, fb = files_of(args.a), files_of(args.b)
    only_a, only_b = sorted(fa.keys() - fb.keys()), sorted(fb.keys() - fa.keys())
    same, differ = [], []
    for rel in sorted(fa.keys() & fb.keys()):
        pa, pb = fa[rel], fb[rel]
        name = rel[:-3] if rel.endswith('.gz') else rel
        if name.endswith('.vcf'):
            ha, ba = vcf_lines(pa, args.ignore_qual_text)
            hb, bb = vcf_lines(pb, args.ignore_qual_text)
            if ha == hb and ba == bb:
                same.append(rel)
            else:
                nd, order = n_diff(ba, bb)
                differ.append((rel, 'records: %d vs %d, %d differ%s; header %s' % (
                    len(ba), len(bb), nd, ' (order only)' if order else '', 'same' if ha == hb else 'differs')))
        elif name.endswith('.rds'):
            with open(pa, 'rb') as x, open(pb, 'rb') as y:
                if x.read() == y.read():
                    same.append(rel)
                else:
                    differ.append((rel, 'bytes differ'))
        else:
            la, lb = text_lines(pa), text_lines(pb)
            if la == lb:
                same.append(rel)
            else:
                nd, order = n_diff(la, lb)
                differ.append((rel, 'lines: %d vs %d, %d differ%s' % (len(la), len(lb), nd, ' (order only)' if order else '')))
    print('A: %s\nB: %s' % (args.a, args.b))
    print('files compared: %d   identical: %d   different: %d   only in A: %d   only in B: %d' % (
        len(same) + len(differ), len(same), len(differ), len(only_a), len(only_b)))
    for rel, why in differ:
        print('DIFFERENT  %s  (%s)' % (rel, why))
    for rel in only_a:
        print('ONLY IN A  %s' % rel)
    for rel in only_b:
        print('ONLY IN B  %s' % rel)
    sys.exit(0 if not differ and not only_a and not only_b else 1)


if __name__ == '__main__':
    main()
