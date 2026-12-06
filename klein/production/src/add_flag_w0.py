#!/usr/bin/env python3
"""Decision order variant for non-free tbar (2026-10-13): stage 1 = basis of wF = (1 + tbar)F (greedy dense), then the
rest of the tbar-fixed subcode, then a tbar-closed weight-8 flag.  'S1' marks the end of the fixed-subcode stage
(stage 1 + rest of the fixed subcode), so the cross-view test still runs when beta is known on F^tbar x F."""
import json, sys
src, dst = sys.argv[1], sys.argv[2]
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
wF = sorted({w ^ img(w) for w in W})
lowset = {x for x in W if 8 <= popc(x) <= 14}
def greedy(cands, span):
    fl = []
    while True:
        best, bs = None, -1
        for c in cands:
            if c in span: continue
            ns = span | {x ^ c for x in span}
            sc = sum(1 for x in ns if x in lowset)
            if sc > bs or (sc == bs and popc(c) < popc(best)): best, bs = c, sc
        if best is None: return fl, span
        fl.append(best); span = span | {x ^ best for x in span}
flw, span = greedy([w for w in wF if w], {0})
flt, span = greedy([w for w in fixed if w], span)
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
def functional(a, b):
    m = 0
    for t, B in enumerate(Bs):
        s = 0
        for i in range(K):
            if a >> i & 1: s ^= popc(B[i] & b) & 1
        if s: m |= 1 << t
    return m
def dl(vs):
    out = []
    for v in vs:
        for j in range(K):
            fm = functional(v & low, 1 << j)
            if fm: out.append(f"D {fm:x}")
    return out
d1 = dl(flw); d2 = dl(flt + fl2)
lines = [l for l in open(src).read().rstrip("\n").split("\n") if not l.startswith("D ") and not l.startswith("S1 ")]
open(dst, "w").write("\n".join(lines + [f"S1 {len(d1)}"] + d1 + d2) + "\n")
print(f"{src}: wF dim {len(flw)}, extra fixed {len(flt)}, flag {len(fl2)}")
