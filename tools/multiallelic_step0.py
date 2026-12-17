#!/usr/bin/env python3
"""
multiallelic_step0.py - phase B2, Step 0: how many multi-allelic records of a batch VCF fall in each class of the
multi-allelic rescue rule R1 (PTATO_2.0.0_PLAN.md). Standard library only; prints aggregate counts only.

    python3 tools/multiallelic_step0.py --vcf <batch>.vcf.gz --normal <NORMAL> > multiallelic_step0.txt

Per record with >= 2 ALT alleles (germline alleles = ALT alleles in the normal's genotype; an allele is carried
by a cell when the cell has >= --min-alt-reads reads of it, depth >= --min-dp and allele VAF >= --min-vaf, from AD):
  U  the normal has no (complete) genotype
  A  the normal carries >= 2 ALT alleles                     (germline + germline: never rescued)
  D  the normal carries exactly 1 ALT allele                 (germline + another allele: never rescued)
  C  no germline allele, one allele is '*' (spanning deletion)
  B  no germline allele, >= 1 allele carried by a cell       (the rescue target)
       B_one   exactly one allele carried by cells
       B_strict  B_one and every other allele in <= 1 cell with <= 1 read (the stricter eligibility of R1)
       B_multi >= 2 alleles carried by cells
  E  no germline allele, no allele carried by any cell        (noise only)
Counts are given for all records, for FILTER PASS (or '.'), and for PASS with QUAL >= --qual; next to the number
of biallelic PASS records for scale. 'carrier pairs' = cell-allele pairs that rule R1 could add (B_one / B_strict / C).
"""
import argparse
import collections
import gzip


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--vcf', required=True)
    p.add_argument('--normal', required=True)
    p.add_argument('--min-alt-reads', type=int, default=2)
    p.add_argument('--min-dp', type=int, default=5)
    p.add_argument('--min-vaf', type=float, default=0.15)
    p.add_argument('--qual', type=float, default=100)
    return p.parse_args()


def opener(path):
    with open(path, 'rb') as fh:
        gz = fh.read(2) == b'\x1f\x8b'
    return gzip.open(path, 'rt') if gz else open(path)


def gt_alleles(gt):
    """Allele indices of a GT ('0/1', '1|2'); None if any allele is missing."""
    parts = gt.replace('|', '/').split('/')
    if any(p in ('.', '') for p in parts):
        return None
    try:
        return [int(p) for p in parts]
    except ValueError:
        return None


def to_int(x):
    try:
        return int(x)
    except (TypeError, ValueError):
        return 0


def classify(alts, normal_gt, cells, a):
    """cells: list of (AD list, DP). Returns (class, sub-class, carrier pairs)."""
    n_alt = len(alts)
    germ = gt_alleles(normal_gt) if normal_gt is not None else None
    if germ is None:
        return 'U', None, 0
    germline = {x for x in germ if x > 0}
    carriers = collections.Counter()      # allele -> number of cells carrying it
    any_reads = collections.defaultdict(list)   # allele -> read counts in cells with >= 1 read
    for ad, dp in cells:
        total = sum(ad)
        for i in range(1, n_alt + 1):
            reads = ad[i] if i < len(ad) else 0
            if reads >= 1:
                any_reads[i].append(reads)
            if reads >= a.min_alt_reads and dp >= a.min_dp and total > 0 and reads / total >= a.min_vaf:
                carriers[i] += 1
    if len(germline) >= 2:
        return 'A', None, 0
    if len(germline) == 1:
        return 'D', None, 0
    star = [i for i in range(1, n_alt + 1) if alts[i - 1] == '*']
    if star:
        other = [i for i in range(1, n_alt + 1) if i not in star]
        pairs = sum(carriers[i] for i in other)
        return 'C', ('C_carrier' if pairs else 'C_no_carrier'), pairs
    carried = [i for i in range(1, n_alt + 1) if carriers[i] > 0]
    if not carried:
        return 'E', None, 0
    if len(carried) >= 2:
        return 'B', 'B_multi', 0
    others = [i for i in range(1, n_alt + 1) if i != carried[0]]
    strict = all(len(any_reads[i]) <= 1 and all(r <= 1 for r in any_reads[i]) for i in others)
    return 'B', ('B_strict' if strict else 'B_one'), carriers[carried[0]]


def main():
    a = parse_args()
    subsets = ('all', 'PASS', 'PASS_QUAL')
    counts = collections.Counter()
    pairs = collections.Counter()
    biallelic = collections.Counter()
    with opener(a.vcf) as fh:
        samples = []
        for line in fh:
            if line.startswith('##'):
                continue
            if line.startswith('#CHROM'):
                samples = line.rstrip('\n').split('\t')[9:]
                if a.normal not in samples:
                    raise SystemExit("Normal '%s' not in the VCF header" % a.normal)
                continue
            f = line.rstrip('\n').split('\t')
            alts = f[4].split(',')
            is_pass = f[6] in ('PASS', '.')
            try:
                qual_ok = f[5] != '.' and float(f[5]) >= a.qual
            except ValueError:
                qual_ok = False
            in_sets = ['all'] + (['PASS'] if is_pass else []) + (['PASS_QUAL'] if is_pass and qual_ok else [])
            if len(alts) < 2:
                for s in in_sets:
                    biallelic[s] += 1
                continue
            keys = f[8].split(':')
            normal_gt, cells = None, []
            for name, raw in zip(samples, f[9:]):
                v = dict(zip(keys, raw.split(':')))
                if name == a.normal:
                    normal_gt = v.get('GT')
                    continue
                ad = [to_int(x) for x in v.get('AD', '.').split(',')] if v.get('AD', '.') != '.' else [0]
                cells.append((ad, to_int(v.get('DP'))))
            cls, sub, n_pairs = classify(alts, normal_gt, cells, a)
            for s in in_sets:
                counts[(s, cls)] += 1
                if sub:
                    counts[(s, sub)] += 1
                pairs[(s, sub or cls)] += n_pairs
    print("settings\tmin_alt_reads=%d min_dp=%d min_vaf=%.2f qual=%g" % (a.min_alt_reads, a.min_dp, a.min_vaf, a.qual))
    print("records\t" + "\t".join(subsets))
    print("biallelic\t" + "\t".join(str(biallelic[s]) for s in subsets))
    print("multiallelic\t" + "\t".join(str(sum(counts[(s, c)] for c in 'UADCBE')) for s in subsets))
    for c in ('U', 'A', 'D', 'C', 'C_carrier', 'C_no_carrier', 'B', 'B_strict', 'B_one', 'B_multi', 'E'):
        print("class_%s\t%s" % (c, "\t".join(str(counts[(s, c)]) for s in subsets)))
    for c in ('B_strict', 'B_one', 'C_carrier'):
        print("carrier_pairs_%s\t%s" % (c, "\t".join(str(pairs[(s, c)]) for s in subsets)))


if __name__ == '__main__':
    main()
