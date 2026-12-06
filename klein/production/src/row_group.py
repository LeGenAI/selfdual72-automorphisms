#!/usr/bin/env python3
"""Symmetries of the first stage of a C2 x C2 instance, in the coordinates y of rowlib (2026-11-10).

  * Z = centraliser of tbar in Aut(F): beta -> beta(g ., g .), a linear map A_g on the variables x;
  * the exchange of tau and sigma*tau: beta -> beta + sum_{k < tbar k} u_k u_k^T, a translation b on x.
Both preserve the equations (double evenness and the consequences of the first-stage constraints) and the set of
constraints, and they act on the first-stage assignments.  Output: the affine maps y -> c_g + M_g y for c22_row
(ROW_GROUP), and the maps on x (json) to expand solutions.  Everything used is checked numerically.

Usage: row_group.py PREP.txt OUT.grp [--noswap] [--expect ORDER] [--wmax W] [--tests T]
"""
import argparse, json, random, re, subprocess, time
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from rowlib import load, popc, par  # path line: allows python3 -I

ap = argparse.ArgumentParser()
ap.add_argument("prep"); ap.add_argument("out")
ap.add_argument("--noswap", action="store_true")
ap.add_argument("--expect", type=int, default=0)
ap.add_argument("--wmax", type=int, default=10)
ap.add_argument("--tests", type=int, default=5)
a = ap.parse_args()
t0 = time.time()
I = load(a.prep, verbose=False)
side = I["side"]; n, K, F, Bs, tb = side["n"], side["K"], side["F"], side["B"], side["tbar"]
nv = len(Bs); low = (1 << K) - 1; r1, n2, qn = I["r1"], I["n2"], I["qn"]
W = [0]
for r in F: W += [x ^ r for x in W]
Wset = set(W)
def perm_word(p, w):
    o = 0; t = 0
    while w:
        if w & 1: o |= 1 << p[t]
        w >>= 1; t += 1
    return o
# ---- centraliser of tbar in Aut(F): nauty on coordinates | low-weight words | tbar-pairs
words = [w for w in W if 0 < popc(w) <= a.wmax]
def rank(vs):
    piv = []
    for v in vs:
        for b in piv: v = min(v, v ^ b)
        if v: piv.append(v)
    return len(piv)
assert rank(words) == K, "low-weight words do not span F; raise --wmax"
pairs = [(k, tb[k]) for k in range(n) if k < tb[k]]
nw, npair = len(words), len(pairs); Vn = n + nw + npair
lines = ["l=0", f"n={Vn} g"]
for j, w in enumerate(words): lines.append(f"{n + j}: " + " ".join(str(i) for i in range(n) if w >> i & 1) + ";")
for j, (k1, k2) in enumerate(pairs): lines.append(f"{n + nw + j}: {k1} {k2};")
txt = "\n".join(lines) + ".\n" + f"f=[0:{n-1}|{n}:{n+nw-1}|{n+nw}:{Vn-1}]\nx\nq\n"
out = subprocess.run(["dreadnaut"], input=txt, capture_output=True, text=True).stdout
gens = []
for line in out.splitlines():
    if line.startswith("("):
        im = list(range(Vn))
        for cyc in re.findall(r"\(([^)]*)\)", line):
            pts = list(map(int, cyc.split()))
            for u, v in zip(pts, pts[1:] + pts[:1]): im[u] = v
        gens.append(tuple(im[:n]))
grpsize = int(float(re.search(r"grpsize=([0-9.e+]+)", out).group(1)))
for g in gens:
    assert all(perm_word(g, r) in Wset for r in F), "generator is not an automorphism of F"
    assert all(g[tb[t]] == tb[g[t]] for t in range(n)), "generator does not commute with tbar"
ident = tuple(range(n)); group = {ident}; frontier = [ident]
while frontier:
    nxt = []
    for h in frontier:
        for g in gens:
            c = tuple(g[h[t]] for t in range(n))
            if c not in group: group.add(c); nxt.append(c)
    frontier = nxt
group = sorted(group)
assert len(group) == grpsize, (len(group), grpsize)
if a.expect: assert len(group) == a.expect, (len(group), a.expect)
# ---- action on the variables
def flat(M): return sum(M[i] << (K * i) for i in range(K))
U = [sum(((F[i] >> k) & 1) << i for i in range(K)) for k in range(n)]
def outer(k):
    M = [0] * K
    for i in range(K):
        if U[k] >> i & 1: M[i] ^= U[k]
    return M
ech = []
def ech_add(v, tag):
    for p, b, tg in ech:
        if v >> p & 1: v ^= b; tag ^= tg
    if v: ech.append((v.bit_length() - 1, v, tag)); return True
    return False
for k, _ in pairs: ech_add(flat([x ^ y for x, y in zip(outer(k), outer(tb[k]))]), 0)
for t, B in enumerate(Bs): assert ech_add(flat(B), 1 << t), "B_t dependent modulo N"
def coords(v):
    tag = 0
    for p, b, tg in ech:
        if v >> p & 1: v ^= b; tag ^= tg
    assert v == 0, "form outside span(N, B)"
    return tag
def conj(G, B):
    GB = []
    for r in G:
        row = 0; i = 0
        while r:
            if r & 1: row ^= B[i]
            r >>= 1; i += 1
        GB.append(row)
    return [sum((popc(GB[x] & G[y]) & 1) << y for y in range(K)) for x in range(K)]
def xmap(g):
    G = [perm_word(g, F[i]) & low for i in range(K)]
    return [coords(flat(conj(G, B))) for B in Bs]
def apply_cols(cols, x):
    o = 0; t = 0
    while x:
        if x & 1: o ^= cols[t]
        x >>= 1; t += 1
    return o
A = [xmap(g) for g in group]
sm = [0] * K
for k, _ in pairs: sm = [x ^ y for x, y in zip(sm, outer(k))]
bvec = coords(flat(sm))
elements = [(cols, 0) for cols in A]
if not a.noswap: elements += [(cols, bvec) for cols in A]
# ---- induced action on y, with checks
Lrows, piv_y, x0, ey, du = I["Lrows"], I["piv_y"], I["x0"], I["ey"], I["du"]
Pv = lambda x: sum(par(f, x) << i for i, f in enumerate(piv_y[:qn]))      # natural coordinates of the first stage
Mg, cg = [], []
for cols, tr in elements:
    y0 = apply_cols(cols, x0) ^ tr
    assert all(par(mk, y0) == r for mk, r in Lrows), "equations not preserved (base point)"
    for v in ey + du:
        assert all(par(mk, apply_cols(cols, v)) == 0 for mk, _ in Lrows), "equations not preserved (direction)"
    for v in ey[qn:] + du:
        assert Pv(apply_cols(cols, v)) == 0, "action not well defined on the natural part of the first stage"
    Mg.append([Pv(apply_cols(cols, e)) for e in ey[:qn]]); cg.append(Pv(y0))
# ---- constraint-invariance test (all constraints of the prep file that the engine uses)
raw = []
for l in open(a.prep):
    if l.startswith("C "):
        p = l.split(); w, mm = int(p[1]), int(p[2])
        if w <= I["dtar"] - 4: raw.append((w, [int(h, 16) for h in p[3:3 + mm]], int(p[3 + mm], 16)))
def signature(x):
    viol = {}
    for w, funcs, good in raw:
        lab = 0
        for t, f in enumerate(funcs): lab |= par(f, x) << t
        if not good >> lab & 1: viol[w] = viol.get(w, 0) + 1
    return tuple(sorted(viol.items()))
rnd = random.Random(20261110); ntest = 0
for _ in range(a.tests):
    x = x0
    for v in ey + du:
        if rnd.random() < 0.5: x ^= v
    s0 = signature(x)
    for ei in rnd.sample(range(len(elements)), min(4, len(elements))):
        cols, tr = elements[ei]
        assert signature(apply_cols(cols, x) ^ tr) == s0, "constraint violations not invariant"; ntest += 1
    if not a.noswap: assert signature(x ^ bvec) == s0; ntest += 1
# closure under composition (spot check) and identity
def act(i, y):
    o = cg[i]; k = 0
    while y:
        if y & 1: o ^= Mg[i][k]
        y >>= 1; k += 1
    return o
maps = {(cg[i], tuple(Mg[i])) for i in range(len(elements))}
for _ in range(20):
    i, j = rnd.randrange(len(elements)), rnd.randrange(len(elements))
    c = act(i, cg[j]); M = tuple(act(i, cg[j] ^ Mg[j][k]) ^ c for k in range(qn))
    assert (c, M) in maps, "maps on y are not closed under composition"
assert (0, tuple(1 << k for k in range(qn))) in maps
with open(a.out, "w") as f:
    f.write(f"GRP {qn} {len(elements)}\n")
    for M, c in zip(Mg, cg): f.write(f"G {c:x} " + " ".join(f"{m:x}" for m in M) + "\n")
json.dump({"nv": nv, "elements": [[[f"{c:x}" for c in cols], f"{tr:x}"] for cols, tr in elements]}, open(a.out + ".json", "w"))
print(f"centraliser order {len(group)}; {len(elements)} affine maps ({len(maps)} distinct on the natural part, dimension {qn} of {r1}); "
      f"checks passed ({ntest} constraint-invariance images); wrote {a.out} ({time.time()-t0:.1f} s)")
