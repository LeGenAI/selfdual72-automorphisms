"""Exact mass-formula checks for the levels of the order-5 chain.
|Gamma_n| = 5^n n! 4 (block rotations, block permutations, Frobenius).  For a class X with G0-stabilizer order g and
Frobenius factor f, the number of labelled codes in its class is |Gamma_n| / (g f).
  level 1: sum over classes = (number of admissible isotropic vectors of length 8) / 15        (direct count)
  level 2: sum over classes x (nonzero columns)/9 = sum over level-1 classes x children        (border bijection)
  level 3: sum over classes = sum over level-2 classes x children (zero-column-free)            (border bijection)"""
from fractions import Fraction as Fr
from math import factorial, comb
import sys, glob
def gamma(n): return 5**n * factorial(n) * 4
def load_mass(paths):
    d = {}
    for p in paths:
        for line in open(p):
            i, n, j, g, f, nz, ok = line.split()
            assert ok == '1', line
            d[int(i)] = (int(n), int(j), int(float(g)), int(f), int(nz))
    return d
def load_children(path):
    return {int(a): int(b) for a, b in (l.split() for l in open(path))}
m1 = load_mass(['mass_level1.txt']); m2 = load_mass(['mass_level2.txt'])
# level 1, direct count
direct = 0
for n1 in range(9):
    for nw in range(9 - n1):
        for nw2 in range(9 - n1 - nw):
            k = n1 + nw + nw2
            if k + min(n1, nw, nw2) < 8: continue
            if not (n1 % 2 == nw % 2 == nw2 % 2): continue
            direct += factorial(8) // (factorial(8 - k) * factorial(n1) * factorial(nw) * factorial(nw2)) * 5**k
assert direct % 15 == 0
lhs1 = sum(Fr(gamma(8), g * f) for (n, j, g, f, nz) in m1.values())
print("level 1: classes", len(m1), " mass", lhs1, " direct", direct // 15, " OK" if lhs1 == direct // 15 else " MISMATCH")
c2 = load_children('children_l1.txt')
rhs2 = sum(Fr(gamma(8), g * f) * c2[i] for i, (n, j, g, f, nz) in m1.items())
lhs2 = sum(Fr(gamma(9), g * f) * Fr(nz, 9) for (n, j, g, f, nz) in m2.values())
print("level 2: classes", len(m2), " mass(last column nonzero)", lhs2, " from level 1", rhs2, " OK" if lhs2 == rhs2 else " MISMATCH")
if len(sys.argv) > 1:
    c3 = load_children(sys.argv[1])
    assert len(c3) == len(m2), (len(c3), len(m2))
    rhs3 = sum(Fr(gamma(9), g * f) * c3[i] for i, (n, j, g, f, nz) in m2.items())
    m3 = load_mass(sorted(glob.glob('mass_level3_[0-9]*.txt')) or ['mass_level3.txt'])
    assert all(nz == 10 for (n, j, g, f, nz) in m3.values())
    lhs3 = sum(Fr(gamma(10), g * f) for (n, j, g, f, nz) in m3.values())
    print("level 3: classes", len(m3), " mass", lhs3, " from level 2", rhs3, " OK" if lhs3 == rhs3 else " MISMATCH",
          " ratio", float(lhs3 / rhs3) if rhs3 else None)
