#!/usr/bin/env python3
"""
rf_fix_check.py - effect of the phase C random-forest fix on one cell: the old and the new test_randomforest.R
output for the SAME inputs, record by record. Standard library; counts only.

    python3 tools/rf_fix_check.py <old>.snvs.ptato.vcf <new>.snvs.ptato.vcf [cutoff]

Prints: records in each file, records with any PTAprob in each, identical / changed scores (PTAprob of model 1,
else 2, else 3, as ptatoFilter.R uses it), and with a cutoff the PASS count (PTAprob <= cutoff) of each and how many
calls change PASS/FAIL. 0 changed = the bug did not occur in this cell.
"""
import gzip
import sys


def opener(path):
    with open(path, 'rb') as fh:
        gz = fh.read(2) == b'\x1f\x8b'
    return gzip.open(path, 'rt') if gz else open(path)


def used(field):
    for v in field.split(','):
        if v not in ('.', 'NA', ''):
            return float(v)
    return None


def scores(path):
    out = {}
    with opener(path) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            c = line.rstrip('\n').split('\t')
            fmt = dict(zip(c[8].split(':'), c[9].split(':')))
            out[(c[0], c[1], c[3], c[4])] = used(fmt.get('PTAprob', '.'))
    return out


def main(old_path, new_path, cutoff=None):
    old, new = scores(old_path), scores(new_path)
    keys = [k for k in old if k in new]
    changed = sum(1 for k in keys if (old[k] is None) != (new[k] is None)
                  or (old[k] is not None and abs(old[k] - new[k]) > 1e-9))
    print('records\told %d\tnew %d\tin both %d' % (len(old), len(new), len(keys)))
    print('with a PTAprob\told %d\tnew %d' % (sum(v is not None for v in old.values()),
                                             sum(v is not None for v in new.values())))
    print('score identical\t%d\nscore changed\t%d' % (len(keys) - changed, changed))
    if cutoff is not None:
        p_old = {k for k in keys if old[k] is not None and old[k] <= cutoff}
        p_new = {k for k in keys if new[k] is not None and new[k] <= cutoff}
        print('PASS at %g\told %d\tnew %d\tPASS only old %d\tPASS only new %d' % (
            cutoff, len(p_old), len(p_new), len(p_old - p_new), len(p_new - p_old)))


if __name__ == '__main__':
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], float(sys.argv[3]) if len(sys.argv) == 4 else None)
