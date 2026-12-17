#!/usr/bin/env python3
"""bgzip + tabix (VCF preset) for each VCF given: <f> -> <f>.gz and <f>.gz.tbi, with pysam (htslib).

Runs at the end of the steps in the SMuRF and Dioscuri images (both have pysam), so the compressed copy no longer
needs a separate TABIX_BGZIPTABIX task (on Google Batch every task waits ~2 min for its VM). Same records as
`bgzip -c f > f.gz; tabix -p vcf f.gz`; the compressed bytes may differ (htslib version), the content does not.

    bgzip_tabix.py a.vcf [b.vcf ...]
"""
import sys

import pysam


def main(paths):
    if not paths:
        sys.exit('usage: bgzip_tabix.py file.vcf [file.vcf ...]')
    for path in paths:
        pysam.tabix_compress(path, path + '.gz', force=True)
        pysam.tabix_index(path + '.gz', preset='vcf', force=True)


if __name__ == '__main__':
    main(sys.argv[1:])
