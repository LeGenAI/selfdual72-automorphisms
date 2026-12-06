"""Exhaustive checks of the finite facts used in the order-5 reduction note.
F_16 = F_2[x]/(Phi_5), Phi_5 = x^4+x^3+x^2+x+1; e(a) = the even-weight lift of a to F_2[x]/(x^5-1) (bits = coefficients
of 1, x, ..., x^4); conj(a) = a^4, N(a) = a^5 in F_4."""
from itertools import product
PHI = 0b11111
def pmul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    return r
def pmod(p, m=PHI):
    dm = m.bit_length() - 1
    while p and p.bit_length() - 1 >= dm: p ^= m << (p.bit_length() - 1 - dm)
    return p
mul = lambda a, b: pmod(pmul(a, b))
def pw(a, e):
    r = 1
    for _ in range(e): r = mul(r, a)
    return r
conj = lambda a: pw(a, 4)
N = lambda a: pw(a, 5)
lift = lambda a: a if bin(a).count('1') % 2 == 0 else a ^ PHI
def tr(a):                      # trace F_16 -> F_2
    s, t = 0, a
    for _ in range(4): s ^= t; t = mul(t, t)
    assert s in (0, 1); return s
F = range(16)
# (1) x is a primitive fifth root of unity; the five monomials are exactly the norm-1 elements; weights of lifts
assert pw(0b10, 5) == 1 and pw(0b10, 1) != 1
norm1 = {a for a in F if a and N(a) == 1}
assert norm1 == {pmod(1 << j) for j in range(5)}, norm1
for a in F:
    if a: assert bin(lift(a)).count('1') == (4 if a in norm1 else 2)
assert len({lift(a) for a in F}) == 16 and all(bin(lift(a)).count('1') % 2 == 0 for a in F)
# (2) binary inner product of lifts = Tr(a conj(b))
for a, b in product(F, F):
    assert bin(lift(a) & lift(b)).count('1') % 2 == tr(mul(a, conj(b)))
# (3) multiplication by x on F_16 = cyclic shift of the 5 binary coordinates of the lift
rot = lambda w: ((w << 1) | (w >> 4)) & 31
for a in F: assert lift(mul(a, 0b10)) == rot(lift(a))
# (4) N maps F_16^* onto F_4^* = {1, w, w^2}, 5 elements each; 1 + w + w^2 = 0
from collections import Counter
cnt = Counter(N(a) for a in F if a); assert sorted(cnt.values()) == [5, 5, 5], cnt
f4 = sorted(cnt); assert f4[0] ^ f4[1] ^ f4[2] == 0
# (5) dual-word lemma.  For a vector u with nonzero entries on a support of size 2 or 3, the binary weight of e(t u)
#     is 2 nu(t u).  Size 2, u = (mu, 1): some t gives weight 4.  Size 3, u = (a, b, 1): some t gives weight 6 iff
#     1, N(a), N(b) are not pairwise distinct.
nu = lambda a: 0 if a == 0 else (2 if a in norm1 else 1)
for mu in F:
    if mu: assert min(nu(mul(t, mu)) + nu(t) for t in F if t) == 2
for a, b in product(F, F):
    if a and b:
        m = min(nu(mul(t, a)) + nu(mul(t, b)) + nu(t) for t in F if t)
        distinct = len({1, N(a), N(b)}) == 3
        assert (m == 3) == (not distinct) and m in (3, 4), (a, b, m)
print("field and dual-word checks: all passed")

# (6) consistency with Feulner--Nebe, Lemma 5.1: the projected fixed code of the parent is
#     C0 = <e7 (+) 0 | 00, 0 (+) e7 | 00, (1_7 | 0 | 10), (0 | 1_7 | 01)>  (length 7 + 7 + 2, weights 5 wt(a) + wt(x)).
#     For every sigma-fixed weight-16 word, the words of C0 vanishing on its support, restricted to the other 12
#     coordinates, form e8 (+) <1111> with the remaining fixed point inside e8.
lines = [(0, 1, 2), (0, 3, 4), (0, 5, 6), (1, 3, 5), (1, 4, 6), (2, 3, 6), (2, 4, 5)]
bits = lambda S: sum(1 << i for i in S)
e7 = [bits(set(range(7)) - set(l)) for l in lines]           # weight-4 words (complements of lines) span e7
def span(gens):
    out = {0}
    for g in gens: out |= {o ^ g for o in out}
    return out
assert len(span(e7)) == 8
gens = e7 + [w << 7 for w in e7] + [bits(range(7)) | (1 << 14), (bits(range(7)) << 7) | (1 << 15)]
C0 = span(gens); assert len(C0) == 256
w5 = lambda v: 5 * bin(v & ((1 << 14) - 1)).count('1') + bin(v >> 14).count('1')
assert all(w5(v) % 4 == 0 for v in C0)
assert all(bin(u & v).count('1') % 2 == 0 for u in C0 for v in C0)       # self-orthogonal in the 16 projected coordinates (5 = 1 mod 2)
fixed16 = [v for v in C0 if w5(v) == 16]
assert len(fixed16) == 14, len(fixed16)
for c in fixed16:
    rest = [i for i in range(16) if not (c >> i) & 1]
    sub = [v for v in C0 if v & c == 0]
    proj = {sum(((v >> i) & 1) << k for k, i in enumerate(rest)) for v in sub}
    assert len(proj) == 32
    point = [k for k, i in enumerate(rest) if i >= 14][0]
    w4 = [v for v in proj if bin(v).count('1') == 4]
    through = sum((v >> point) & 1 for v in w4)
    per = sorted(sum((v >> k) & 1 for v in w4) for k in range(12))
    assert through == 7 and per == [1] * 4 + [7] * 8, (through, per)
print(f"Feulner-Nebe consistency: all {len(fixed16)} sigma-fixed weight-16 words give e8 + <1111> with the point in e8")
