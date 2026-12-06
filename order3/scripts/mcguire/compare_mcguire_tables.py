"""Compare the list of [BK] with Tables 2 and 3 of McGuire's preprint (hexagonmath.org/2612.00471v1).

usage: python3 -I compare_mcguire_tables.py PARTNER_U32 FIRST_RUN_OUT_DIR
  PARTNER_U32         partner.u32: conjugate of each of the 26,924,931 codes of the list
  FIRST_RUN_OUT_DIR   the raw first-run outputs BBBBB.txt: one line per code up to conjugation: list index, |Aut_M|, A_8, ...

|Aut_M| is the order of the monomial automorphism group, scalars included, as stored in the list.
For a self-conjugate code |Aut_Gamma| = 2|Aut_M|, otherwise |Aut_Gamma| = |Aut_M|.

Output: for each A_8 the number of codes up to monomial equivalence and conjugation, the number of self-conjugate
ones, the number with |Aut_Gamma| > 3, the number of monomial classes and the exact sum of 1/|Aut_Gamma| (Table 2 of
the preprint), and for each |Aut_Gamma| the number of codes and of self-conjugate ones (Table 3).
"""
import glob
import sys
from collections import defaultdict
from fractions import Fraction

import numpy as np

MCGUIRE_MASS = Fraction(939253247414167, 209848320)


def main(partner_path, out_dir):
    partner = np.fromfile(partner_path, dtype=np.uint32)
    assert len(partner) == 26924931
    by_a8 = defaultdict(lambda: [0, 0, 0, 0, Fraction(0)])
    by_aut = defaultdict(lambda: [0, 0])
    lines = 0
    for path in sorted(glob.glob(f"{out_dir}/*.txt")):
        with open(path) as fh:
            for line in fh:
                p = line.split()
                if not p or not p[0].isdigit():
                    continue  # HIT lines
                idx, aut_m, a8 = int(p[0]), int(p[1]), int(p[2])
                sc = 1 if int(partner[idx]) == idx else 0
                aut_g = aut_m * (1 + sc)
                e = by_a8[a8]
                e[0] += 1
                e[1] += sc
                e[2] += aut_g > 3
                e[3] += 2 - sc
                e[4] += Fraction(1, aut_g)
                by_aut[aut_g][0] += 1
                by_aut[aut_g][1] += sc
                lines += 1
    print("codes up to conjugation:", lines)
    print("A8 (beta) classes sc=1 |AutG|>3 monomial mass")
    total = [0, 0, 0, 0, Fraction(0)]
    for a8 in sorted(by_a8):
        e = by_a8[a8]
        print(f"{a8:5d} ({a8 // 9:3d}) {e[0]:10d} {e[1]:6d} {e[2]:7d} {e[3]:10d} {e[4]}")
        for i in range(5):
            total[i] += e[i]
    print("total", total[0], total[1], total[2], total[3], total[4])
    print("number of A8 values:", len(by_a8), " mass equals McGuire (6):", total[4] == MCGUIRE_MASS)
    print("|AutG| classes (sc=1); number of values:", len(by_aut))
    for g in sorted(by_aut):
        print(g, by_aut[g][0], f"({by_aut[g][1]})")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
