#!/usr/bin/env python3
"""Direct check of a condition file against the definition (2026-11-10).

For random forms beta (random points x of the variable space, and points of the affine space of the given equations)
the code C = {(s, s+f)} of length 2n is built from the side file alone: lambda(f_i) is read off the form, nothing from
the constraint part of c22_prep.py is used.  Then, for every word v of F of weight < d (one per tbar-orbit),
    m(v) = min over s in lambda(v)+F of wt(s, s+v)
is computed by listing the 2^K words of the coset, and compared with the verdict of the corresponding constraint line
of the condition file:  constraint satisfied  <=>  m(v) >= d.   Also checked:
  * the list of constraint words is exactly the set of words of F of weight d/2 .. d-2 up to tbar;
  * words of weight d-2 never give a word of weight < d when the code is doubly even;
  * the linear equations hold  <=>  the generators have weights divisible by 4  (C is self-orthogonal in any case);
  * C is invariant under sigma (exchange of the halves) and tau (tbar on both halves).

Usage: direct_check.py PREP.txt NPOINTS SEED
"""
import json, sys, random
import numpy as np

prep, NP, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
side = json.load(open(prep + ".json"))
n, K, F, Bs, tb = side["n"], side["K"], side["F"], side["B"], side["tbar"]
nv = len(Bs); low = (1 << K) - 1
popc = lambda x: bin(x).count("1")
T8 = np.array([popc(i) for i in range(1 << 16)], dtype=np.uint8)
def wt_arr(a):
    a = a.astype(np.uint64)
    return (T8[(a & np.uint64(0xffff)).astype(np.int64)].astype(np.int32) + T8[((a >> np.uint64(16)) & np.uint64(0xffff)).astype(np.int64)]
            + T8[((a >> np.uint64(32)) & np.uint64(0xffff)).astype(np.int64)] + T8[((a >> np.uint64(48)) & np.uint64(0xffff)).astype(np.int64)])
# all words of F with their coefficient vectors (systematic: coefficients = first K coordinates)
Wl = [0]
for r in F: Wl += [x ^ r for x in Wl]
W = np.array(Wl, dtype=np.uint64)
def img(w):
    o = 0; t = 0
    while w:
        if w & 1: o |= 1 << tb[t]
        w >>= 1; t += 1
    return o
# condition file
Lrows, cons = [], []
for l in open(prep):
    if l.startswith("L "):
        _, h, r = l.split(); Lrows.append((int(h, 16), int(r)))
    elif l.startswith("C "):
        p = l.split(); w, mm = int(p[1]), int(p[2])
        cons.append((w, [int(h, 16) for h in p[3:3 + mm]], int(p[3 + mm], 16)))
wcons = [c for c in cons if c[0] > 1]
d = max(c[0] for c in wcons) + 2
# words of weight d/2 .. d-2, one per tbar-orbit, in the order of the file (the order in which F is listed)
words = [v for v in Wl if d // 2 <= popc(v) <= d - 2 and img(v) >= v]
assert len(words) == len(wcons), (len(words), len(wcons))
assert all(popc(v) == c[0] for v, c in zip(words, wcons)), "weights of the constraint lines do not follow the list of words"
cnt = {}
for v in Wl:
    if 0 < popc(v) < d: cnt[popc(v)] = cnt.get(popc(v), 0) + 1
assert min(cnt) >= d // 2, "F has a word of weight below d/2"
print(f"{prep}: n={n} K={K} d={d}; words of F below weight {d}: {dict(sorted(cnt.items()))}; constraint words (one per tbar-orbit): {len(words)}")
par = lambda f, x: popc(f & x) & 1
def lam_rows(x):                                    # beta_ij = sum_t x_t B_t[i][j];  lambda(f_i) = sum_j beta_ij e_j
    beta = [0] * K
    for t in range(nv):
        if x >> t & 1:
            B = Bs[t]
            for i in range(K): beta[i] ^= B[i]
    return beta
def lam_of(v, beta):
    s = 0; c = v & low; i = 0
    while c:
        if c & 1: s ^= beta[i]
        c >>= 1; i += 1
    return s
def solve_affine(rows):
    piv = []
    for mk, r in rows:
        for p, b, br in piv:
            if mk >> p & 1: mk ^= b; r ^= br
        if mk:
            p = mk.bit_length() - 1
            piv = [(q, c ^ mk if c >> p & 1 else c, cr ^ r if c >> p & 1 else cr) for q, c, cr in piv] + [(p, mk, r)]
    pivs = {p for p, _, _ in piv}
    x0 = sum(1 << p for p, b, r in piv if r)
    null = []
    for fcol in range(nv):
        if fcol in pivs: continue
        v = 1 << fcol
        for p, b, r in piv:
            if b >> fcol & 1: v |= 1 << p
        null.append(v)
    return x0, null
x0, null = solve_affine(Lrows)
rnd = random.Random(seed)
full = (1 << n) - 1
tot_sat = tot_viol = 0
for it in range(NP):
    on_affine = it % 4 != 3                         # every fourth point is an arbitrary point of the variable space
    if on_affine:
        x = x0
        for v in null:
            if rnd.getrandbits(1): x ^= v
    else:
        x = rnd.getrandbits(nv)
    beta = lam_rows(x)
    assert all(((beta[i] >> j) & 1) == ((beta[j] >> i) & 1) for i in range(K) for j in range(K)), "beta not symmetric"
    gens = [(beta[i], beta[i] ^ F[i]) for i in range(K)] + [(F[i], F[i]) for i in range(K)]
    # self-orthogonality, weights, invariance
    assert all((popc(a1 & b1) + popc(a2 & b2)) % 2 == 0 for a1, a2 in gens for b1, b2 in gens), "C not self-orthogonal"
    de = all((popc(a1) + popc(a2)) % 4 == 0 for a1, a2 in gens)
    eqs = all(par(mk, x) == r for mk, r in Lrows)
    assert de == eqs, "linear equations and double evenness disagree"
    basis = []
    def red(v):
        for p, b in basis:
            if v >> p & 1: v ^= b
        return v
    for a1, a2 in gens:
        v = red(a1 | (a2 << n))
        if v: basis.append((v.bit_length() - 1, v))
    assert len(basis) == 2 * K
    for a1, a2 in gens:
        assert red(a2 | (a1 << n)) == 0, "C not invariant under sigma"
        assert red(img(a1) | (img(a2) << n)) == 0, "C not invariant under tau"
    # constraints against direct minimum weights
    sat = viol = 0
    for v, (w, funcs, good) in zip(words, wcons):
        s = lam_of(v, beta)
        m = int(w + 2 * wt_arr((W ^ np.uint64(s)) & np.uint64(full ^ v)).min())
        lab = sum(par(f, x) << i for i, f in enumerate(funcs))
        ok_file = bool(good >> lab & 1)
        if w == d - 2 and de: assert m >= d, "a word of weight d-2 gives a word of weight below d in a doubly-even code"
        assert ok_file == (m >= d), f"constraint and direct minimum weight disagree (wt v = {w}, direct minimum {m}, file says {'ok' if ok_file else 'violated'})"
        sat += ok_file; viol += not ok_file
    tot_sat += sat; tot_viol += viol
    print(f"  point {it} ({'equations hold' if eqs else 'arbitrary'}): C self-orthogonal, doubly even: {de}; "
          f"{len(words)} constraints agree with the direct minimum weights ({viol} violated)", flush=True)
print(f"all {NP} points agree: {tot_sat} satisfied and {tot_viol} violated constraint evaluations")
