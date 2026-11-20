#!/usr/bin/env python3
"""
Make the Middelkamp et al. indel exclude list readable by htslib tools (bcftools, R VariantAnnotation).

    python3 tools/clean_excludelist_vcf.py PTA_Indel_ExcludeList_Middelkamp.vcf [out.clean.vcf.gz]

The recovered file has two header defects: the #CHROM line ends in FORMAT with no sample columns (each record has a
lone 'GT' there), and the header declares DC/DF (twice) while the records use SC/SF/IC/IF. The clean copy:
  - drops the FORMAT column (header and records) and the ##FORMAT=GT line;
  - drops the DC/DF declarations and declares SC, SF, IC, IF;
  - keeps every record (CHROM..INFO unchanged), the contig lines and the order; bgzipped + tabix-indexed.
Needs bgzip and tabix on the PATH.
"""
import os
import subprocess
import sys

INFO = [
    '##INFO=<ID=SC,Number=1,Type=Integer,Description="Number of samples (PTA cells) with this indel in the database">',
    '##INFO=<ID=SF,Number=1,Type=Float,Description="Fraction of samples in the database with this indel">',
    '##INFO=<ID=IC,Number=1,Type=Integer,Description="Number of individuals with this indel in the database">',
    '##INFO=<ID=IF,Number=1,Type=Float,Description="Fraction of individuals in the database with this indel">',
]
NOTE = ('##PTATO_note="Clean copy of PTA_Indel_ExcludeList_Middelkamp.vcf (PTA indel exclude list, Middelkamp et al. '
        '2023): empty FORMAT column removed; SC/SF/IC/IF declared (undeclared DC/DF lines removed); records unchanged. '
        'Made with PTATO tools/clean_excludelist_vcf.py"')


def main(src, out):
    plain = out[:-3] if out.endswith('.gz') else out
    n = 0
    with open(src) as f, open(plain, 'w') as o:
        for line in f:
            if line.startswith('##'):
                if line.startswith(('##INFO=<ID=DC,', '##INFO=<ID=DF,', '##FORMAT=<ID=GT,')):
                    continue
                o.write(line)
                if line.startswith('##fileformat'):
                    o.write('\n'.join(INFO + [NOTE]) + '\n')
                continue
            fields = line.rstrip('\n').split('\t')
            if line.startswith('#CHROM'):
                o.write('\t'.join(fields[:8]) + '\n')
                continue
            o.write('\t'.join(fields[:8]) + '\n')
            n += 1
    subprocess.run(['bgzip', '-f', plain], check=True)
    subprocess.run(['tabix', '-f', '-p', 'vcf', plain + '.gz'], check=True)
    print('%d records -> %s.gz (+ .tbi)' % (n, plain))
    return 0


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    src = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(
        os.path.dirname(os.path.abspath(src)), 'PTA_Indel_ExcludeList_Middelkamp.clean.vcf.gz')
    sys.exit(main(src, out))
