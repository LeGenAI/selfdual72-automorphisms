#!/usr/bin/env python3
"""Nebe freeness constraints for non-free tbar (2026-10-13).  An extremal [72,36,16] code is a free module over every
involution, so dim C(tau) = dim C(sigma tau) = 18.  With W = F^tbar (dim fd) and wF = (1 + tbar)F:
  (A) for every v in W \\ wF:  (1 + tbar) lambda(v)  is not in wF        (equivalently: dim C(tau) = 18),
  (B) for every v in W \\ wF:  (v & first) + lambda(v) is not in F + Fix(tbar)   (dim C(sigma tau) = 18),
both constant on cosets of wF (one constraint per nonzero class of W / wF).  Labels: coordinates in the quotients
Fix/wF and F_2^n/(F + Fix); lambda(v) = sum_j beta(v, f_j) e_j.  Output: extra 'C 1 m funcs good' lines (good = all
labels except the forbidden one, shifted by the constant part)."""
import json, sys, itertools
src, dst = sys.argv[1], sys.argv[2]
side = json.load(open(src + ".json"))
n, K, F, Bs, tb = side["n"], side["K"], side["F"], side["B"], side["tbar"]
popc = lambda x: bin(x).count("1")
low = (1 << K) - 1
def img(w):
    o = 0
    for t in range(n):
        if w >> t & 1: o |= 1 << tb[t]
    return o
P = lambda x: x ^ img(x)
def ech(vs):
    B = []
    for v in vs:
        for p_, b in B:
            if v >> p_ & 1: v ^= b
        if v:
            p_ = v.bit_length() - 1
            B = [(q, c ^ v if c >> p_ & 1 else c) for q, c in B] + [(p_, v)]
    return B
def red(B, v):
    for p_, b in B:
        if v >> p_ & 1: v ^= b
    return v
W = [0]
for r in F: W += [x ^ r for x in W]
fixedF = [w for w in W if img(w) == w]
wF = ech([P(r) for r in F])
Wfix = ech(fixedF)
# complement T of wF inside W
T = []
cur = list(wF)
for p_, v in Wfix:
    if red(cur, v):
        T.append(v); cur = ech([b for _, b in cur] + [v])
fd = len(Wfix); t = len(T)
first = sum(1 << k for k in range(n) if k < tb[k])
fixbasis = [(1 << k) | (1 << tb[k]) for k in range(n) if k < tb[k]]
# quotient A: Fix / wF  -> choose basis of complement for coordinates
QA = ech([b for _, b in wF]); compA = []
for x in fixbasis:
    if red(QA, x): compA.append(x); QA = ech([b for _, b in QA] + [x])
QB = ech(list(F) + fixbasis); dimB = n - len(QB)
def coords(vec, base_ech, comp):
    # coordinates of vec modulo span(base) in terms of the complement vectors comp (greedy elimination)
    E = ech([b for _, b in base_ech])
    tagged = []                                   # echelon with tags over comp
    rows = [(b, 0) for _, b in E] + [(c, 1 << i) for i, c in enumerate(comp)]
    piv = []
    for v, tg in rows:
        for p_, b, g in piv:
            if v >> p_ & 1: v ^= b; tg ^= g
        if v: piv.append((v.bit_length() - 1, v, tg))
    tg = 0
    for p_, b, g in piv:
        if vec >> p_ & 1: vec ^= b; tg ^= g
    assert vec == 0
    return tg
compB = []
QBe = ech(list(F) + fixbasis)
for k in range(n):
    x = 1 << k
    if red(QBe, x): compB.append(x); QBe = ech([b for _, b in QBe] + [x])
assert len(compA) == fd and len(compB) == dimB, (len(compA), fd, len(compB), dimB)
def functional(a, b):
    m = 0
    for tt, Bm in enumerate(Bs):
        s = 0
        for i in range(K):
            if a >> i & 1: s ^= popc(Bm[i] & b) & 1
        if s: m |= 1 << tt
    return m
lines = []
for mask in range(1, 1 << t):
    v = 0
    for i in range(t):
        if mask >> i & 1: v ^= T[i]
    fj = [functional(v & low, 1 << j) for j in range(K)]
    # (A): label = coords of P(lambda(v)) = sum_j val_j P(e_j) in Fix/wF
    cA = [coords(P(1 << j), wF, compA) for j in range(K)]
    funcsA = []
    for k in range(fd):
        m = 0
        for j in range(K):
            if cA[j] >> k & 1: m ^= fj[j]
        funcsA.append(m)
    good = ((1 << (1 << fd)) - 1) ^ 1           # all labels except 0
    lines.append(f"C 1 {fd} " + " ".join(f"{x:x}" for x in funcsA) + f" {good:x}")
    # (B): label = coords of (v & first) + sum_j val_j e_j in F_2^n / (F + Fix), constant part from v & first
    cB = [coords(1 << j, QB, compB) for j in range(K)]
    c0 = coords(v & first, QB, compB)
    funcsB = []
    for k in range(dimB):
        m = 0
        for j in range(K):
            if cB[j] >> k & 1: m ^= fj[j]
        funcsB.append(m)
    # constraint: c0 + L x != 0  <=>  L x != c0
    goodB = ((1 << (1 << dimB)) - 1) ^ (1 << c0)
    lines.append(f"C 1 {dimB} " + " ".join(f"{x:x}" for x in funcsB) + f" {goodB:x}")
src_lines = open(src).read().rstrip("\n").split("\n")
# insert before the D lines (anywhere is fine for the parser)
open(dst, "w").write("\n".join(src_lines + lines) + "\n")
print(f"{src}: fd {fd}, |W/wF| = 2^{t}, quotient dims A {fd} B {dimB}; added {len(lines)} constraints")
