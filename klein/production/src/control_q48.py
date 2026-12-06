"""Positive control for c22_prep + c2_solver: q48 with a Klein four-group <sigma, tau> in PSL(2,47) (all involutions
fixed-point-free).  Builds F, tbar, the true beta of q48, checks it against every constraint, locates it in the
variable basis, and writes the prep file for an exhaustive solve (target d = 12)."""
import json, sys
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from c22_prep import prep, popc  # path line: allows python3 -I
p = 47
Q = {(x * x) % p for x in range(1, p)}
Nn = [x for x in range(1, p) if x not in Q]
def rank2(rows):
    piv = []
    for r in rows:
        for pb, b in piv:
            if r >> pb & 1: r ^= b
        if r: piv.append((r.bit_length() - 1, r))
    return len(piv), [b for _, b in piv]
for S, one in ((sorted(Q), 0), (Nn, 0), (sorted(Q), 1), (Nn, 1)):
    base = one
    for e in S: base |= 1 << e
    rows = [((base << s) | (base >> (p - s))) & ((1 << p) - 1) for s in range(p)]
    r, B = rank2(rows)
    if r == 24: break
ext = [b | ((popc(b) & 1) << p) for b in B]          # coordinate 47 = infinity
INF = p
def mob(M, x):
    a, b, c, d = M
    if x == INF:
        return INF if c % p == 0 else (a * pow(c, p - 2, p)) % p
    num, den = (a * x + b) % p, (c * x + d) % p
    return INF if den == 0 else (num * pow(den, p - 2, p)) % p
sig = (0, p - 1, 1, 0)
ab = next((a, b) for a in range(p) for b in range(p) if (a * a + b * b + 1) % p == 0)
tau = (ab[0], ab[1], ab[1], (-ab[0]) % p)
sp = [mob(sig, x) for x in range(p + 1)]; tp = [mob(tau, x) for x in range(p + 1)]
stp = [sp[tp[x]] for x in range(p + 1)]
for g in (sp, tp, stp):
    assert all(g[g[x]] == x and g[x] != x for x in range(p + 1))
assert all(sp[tp[x]] == tp[sp[x]] for x in range(p + 1))
def apply(perm, w):
    o = 0
    for x in range(p + 1):
        if w >> x & 1: o |= 1 << perm[x]
    return o
W = [0]
for g in ext: W += [x ^ g for x in W]
Wset = set(W)
assert all(apply(sp, g) in Wset and apply(tp, g) in Wset for g in ext)
print("q48 min weight", min(popc(w) for w in W if w))
# first / second coordinates
first, second, seen = [], [], set()
for x in range(p + 1):
    if x in seen: continue
    orb = {x, sp[x], tp[x], stp[x]}; seen |= orb
    first += [x, tp[x]]; second += [sp[x], stp[x]]
n = 24
fpos = {x: k for k, x in enumerate(first)}
# pair k = (first[k], sp[first[k]]) ; tbar on pairs
tb = [fpos[tp[first[k]]] for k in range(n)]
assert all(second[k] == sp[first[k]] for k in range(n))
def split(w):
    c1 = sum(((w >> first[k]) & 1) << k for k in range(n))
    c2 = sum(((w >> second[k]) & 1) << k for k in range(n))
    return c1, c2
pairs = [split(w) for w in W]
Fset = {c1 for c1, c2 in pairs if c1 == c2}
Rset = {c1 ^ c2 for c1, c2 in pairs}
print("fixed code size 2^%d, residue size 2^%d, equal: %s" % (len(Fset).bit_length() - 1, len(Rset).bit_length() - 1, Fset == Rset))
Frows = rank2(list(Fset))[1]
info = prep(Frows, n, tb, 12, "preps/control_q48.txt")
print("control prep:", info)
side = json.load(open("preps/control_q48.txt.json"))
order, Fs, Bs, K = side["order"], side["F"], side["B"], side["K"]
# true lambda: for each systematic basis vector f_i (new coordinates), find s with (s, s+f_i) in C
def to_new(v):
    return sum(((v >> order[t]) & 1) << t for t in range(n))
lam = {}
for c1, c2 in pairs:
    f = to_new(c1 ^ c2)
    lam.setdefault(f, to_new(c1))
beta = [[popc(lam[Fs[i]] & Fs[j]) & 1 for j in range(K)] for i in range(K)]
sym = all(beta[i][j] == beta[j][i] for i in range(K) for j in range(K))
print("true beta symmetric:", sym)
# express beta in basis: beta = N-part + sum x_t B_t  -> solve over F2 with N generators too
tbn = side["tbar"]
U = [sum(((Fs[i] >> k) & 1) << i for i in range(K)) for k in range(n)]
gens = []
seen = set()
for k in range(n):
    if k in seen: continue
    seen |= {k, tbn[k]}
    M = [0] * K
    for kk in (k, tbn[k]):
        for i in range(K):
            if U[kk] >> i & 1: M[i] ^= U[kk]
    gens.append(("N", M))
for t, B in enumerate(Bs):
    gens.append((t, B))
flat = lambda M: sum(M[i] << (K * i) for i in range(K))
target = flat([sum(beta[i][j] << j for j in range(K)) for i in range(K)])
# gaussian elimination with combination tracking
ech = []
for idx, (lab, M) in enumerate(gens):
    v, comb = flat(M), 1 << idx
    for pb, b, c in ech:
        if v >> pb & 1: v ^= b; comb ^= c
    if v: ech.append((v.bit_length() - 1, v, comb))
v, comb = target, 0
for pb, b, c in ech:
    if v >> pb & 1: v ^= b; comb ^= c
print("beta in span(N, B):", v == 0)
x = [(comb >> (len([g for g in gens if g[0] == 'N']) + t)) & 1 for t in range(len(Bs))]
json.dump({"x_true": x}, open("preps/control_q48_truth.json", "w"))
print("true x:", "".join(map(str, x)))
