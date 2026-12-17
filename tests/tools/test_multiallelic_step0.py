#!/usr/bin/env python3
"""Synthetic test of tools/multiallelic_step0.py:  python3 tests/tools/test_multiallelic_step0.py"""
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, '..', '..', 'tools', 'multiallelic_step0.py')
H = ["##fileformat=VCFv4.2", "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
                                       "NORMAL", "C1", "C2", "C3"])]
def rec(pos, alt, qual, filt, normal, c1, c2, c3):
    return "\t".join(["1", str(pos), ".", "A", alt, str(qual), filt, ".", "GT:AD:DP", normal, c1, c2, c3])
ref = "0/0:30,0,0:30"
rows = [
    rec(10, "G", 500, "PASS", "0/0:30,0:30", "0/1:10,10:20", "0/0:20,0:20", "0/0:20,0:20"),         # biallelic
    rec(20, "G,T", 500, "PASS", "./.:.:.", "0/1:10,10,0:20", ref, ref),                           # U
    rec(30, "G,T", 500, "PASS", "1/2:0,15,15:30", "1/2:0,10,10:20", ref, ref),                   # A
    rec(40, "G,T", 500, "PASS", "0/1:15,15,0:30", "1/2:0,10,10:20", ref, ref),                   # D
    rec(50, "G,*", 500, "PASS", ref, "0/1:10,10,0:20", "0/2:10,0,10:20", ref),                   # C_carrier (1 pair)
    rec(60, "G,*", 500, "PASS", ref, "0/0:20,0,0:20", "0/2:10,0,10:20", ref),                    # C_no_carrier
    rec(70, "G,T", 500, "PASS", ref, "0/1:10,10,0:20", "0/0:19,0,1:20", ref),                    # B_strict (1 pair)
    rec(80, "G,T", 500, "PASS", ref, "0/1:10,10,0:20", "0/0:19,0,1:20", "0/0:19,0,1:20"),        # B_one (2 cells w/ T)
    rec(90, "G,T", 500, "PASS", ref, "0/1:10,10,0:20", "0/2:10,0,10:20", ref),                   # B_multi
    rec(100, "G,T", 500, "PASS", ref, "0/0:19,1,0:20", "0/0:19,0,1:20", ref),                    # E
    rec(110, "G,T", 50, "PASS", ref, "0/1:10,10,0:20", ref, ref),                                # B_strict, low QUAL
    rec(120, "G,T", 500, "VQSRTrancheSNP99.90to100.00", ref, "0/1:10,10,0:20", ref, ref),        # B_strict, not PASS
]
with tempfile.NamedTemporaryFile("w", suffix=".vcf", delete=False) as fh:
    fh.write("\n".join(H + rows) + "\n")
out = subprocess.run([sys.executable, SCRIPT, "--vcf", fh.name, "--normal", "NORMAL"], capture_output=True,
                     text=True, check=True).stdout
os.unlink(fh.name)
got = {l.split("\t")[0]: l.split("\t")[1:] for l in out.splitlines()[1:]}
want = {  # all, PASS, PASS_QUAL
    "biallelic": ["1", "1", "1"], "multiallelic": ["11", "10", "9"],
    "class_U": ["1", "1", "1"], "class_A": ["1", "1", "1"], "class_D": ["1", "1", "1"],
    "class_C": ["2", "2", "2"], "class_C_carrier": ["1", "1", "1"], "class_C_no_carrier": ["1", "1", "1"],
    "class_B": ["5", "4", "3"], "class_B_strict": ["3", "2", "1"], "class_B_one": ["1", "1", "1"],
    "class_B_multi": ["1", "1", "1"], "class_E": ["1", "1", "1"],
    "carrier_pairs_B_strict": ["3", "2", "1"], "carrier_pairs_B_one": ["1", "1", "1"],
    "carrier_pairs_C_carrier": ["1", "1", "1"],
}
for k, v in want.items():
    assert got.get(k) == v, (k, got.get(k), v)
print(out)
print("multiallelic_step0.py: all checks passed")
