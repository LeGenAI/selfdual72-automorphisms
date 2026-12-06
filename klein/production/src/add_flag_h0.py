#!/usr/bin/env python3
"""Decision order with an H0 stage (2026-10-13): first the functionals beta(v, f_j) for v in F^tbar (the tbar-fixed
subcode; this determines beta on F^tbar x F, hence the subcode J C and the codes F_tau, F_{sigma tau}), then a dense
weight-8 flag for the rest.  Writes D lines and a line 'S1 k' (number of D lines of the first stage)."""
import json, sys
src = sys.argv[1]
side = json.load(open(src + ".json"))
n, K, F, Bs, tb = side["n"], side["K"], side["F"], side["B"], side["tbar"]
popc = lambda x: bin(x).count("1")
low = (1 << K) - 1
W = [0]
for r in F: W += [x ^ r for x in W]
def img(w):
    o = 0
    for t in range(n):
        if w >> t & 1: o |= 1 << tb[t]
    return o
fixed = [w for w in W if img(w) == w]
lowset = {x for x in W if 8 <= popc(x) <= 14}
def functional(a, b):
    m = 0
    for t, B in enumerate(Bs):
        s = 0
        for i in range(K):
            if a >> i & 1: s ^= popc(B[i] & b) & 1
        if s: m |= 1 << t
    return m
# stage 1: basis of the fixed subcode, preferring low weight words (greedy dense)
fl1, span = [], {0}
cands = sorted([w for w in fixed if w], key=popc)
while True:
    best, bs = None, -1
    for c in cands:
        if c in span: continue
        ns = span | {x ^ c for x in span}
        sc = sum(1 for x in ns if x in lowset)
        if sc > bs or (sc == bs and popc(c) < popc(best)): best, bs = c, sc
    if best is None: break
    fl1.append(best); span = span | {x ^ best for x in span}
# stage 2: dense weight-8 flag (tbar-closed) completing to F
w8 = [x for x in W if popc(x) == 8]
fl2 = []
while len(span) < (1 << K):
    best, bs = None, -1
    for c in w8 + list(F):
        if c in span: continue
        ns = span | {x ^ c for x in span}
        c2 = img(c)
        if c2 not in ns: ns = ns | {x ^ c2 for x in ns}
        sc = sum(4 if popc(x) == 8 else 1 for x in ns if x in lowset)
        if sc > bs: best, bs = c, sc
    for c in (best, img(best)):
        if c not in span:
            fl2.append(c); span = span | {x ^ c for x in span}
lines = [l for l in open(src).read().rstrip("\n").split("\n") if not l.startswith("D ") and not l.startswith("S1 ")]
d1 = []
for v in fl1:
    for j in range(K):
        fm = functional(v & low, 1 << j)
        if fm: d1.append(f"D {fm:x}")
d2 = []
for v in fl2:
    for j in range(K):
        fm = functional(v & low, 1 << j)
        if fm: d2.append(f"D {fm:x}")
lines += [f"S1 {len(d1)}"] + d1 + d2
dst = sys.argv[2]
open(dst, "w").write("\n".join(lines) + "\n")
print(f"{src}: fixed subcode dim {len(fixed).bit_length() - 1}, stage-1 vectors {len(fl1)}, stage-2 vectors {len(fl2)}")
