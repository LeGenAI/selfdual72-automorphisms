#!/usr/bin/env python3
"""Choice of the row order for the row engine (2026-11-10).  For sample first-stage assignments y the allowed row sets
R_t(y) are tabulated; a greedy rule then picks the next basis vector t of T' minimising
    2^(new unknowns of the row of t) * prod over s in span(chosen) of density(R_{t+s}),
and the static row search is run on the samples for the default and the chosen order.
Usage: row_order.py PREP.txt OUT.json [NSAMPLES] [SEED]"""
import sys, random, time, json
import numpy as np
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from rowlib import load, popc, par  # path line: allows python3 -I

prep, outp = sys.argv[1], sys.argv[2]
NS = int(sys.argv[3]) if len(sys.argv) > 3 else 3; seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
t0 = time.time(); rnd = random.Random(seed)

def tables(I):
    kp = I["kp"]; NT = 1 << kp
    PAR = np.array([popc(x) & 1 for x in range(NT)], dtype=np.uint16); RHO = np.arange(NT, dtype=np.uint32)
    for c in I["cons"]:
        lab = np.zeros(NT, dtype=np.uint16)
        for i, g in enumerate(c["G"]): lab |= PAR[RHO & g] << i
        c["lab"] = lab; c["goodarr"] = np.array([(c["good"] >> x) & 1 for x in range(1 << c["m"])], dtype=bool)
def allowed(I, y):
    NT = 1 << I["kp"]; R = np.ones((NT, NT), dtype=bool); ok0 = True
    for c in I["cons"]:
        sh = c["l0"]
        for i, ym in enumerate(c["Y"]): sh ^= par(ym, y) << i
        if c["t"] == 0: ok0 &= bool(c["goodarr"][sh])
        else: R[c["t"]] &= c["goodarr"][c["lab"] ^ sh]
    return R, ok0
def reach(I, t):
    kp, n2 = I["kp"], I["n2"]; masks = I["rowU"](t); img = {0}
    for k in range(n2):
        v = sum(((masks[j] >> k) & 1) << j for j in range(kp))
        if v and v not in img: img |= {x ^ v for x in img}
    a = np.zeros(1 << kp, dtype=bool); a[list(img)] = True
    return a
def static_search(I, R, cap_n=3000, budget=100000):
    kp, EC, piv_pos = I["kp"], I["EC"], I["piv_pos"]
    lev = [[k for k, (i, j) in enumerate(piv_pos) if i == r] for r in range(kp)]
    row_of = lambda i, u: sum(par(EC[i][j][2], u) << j for j in range(kp))
    frontier = [0]; sizes = []; mult = 1.0; tot_nodes = tot_tests = 0
    for i in range(kp):
        cap = frontier if len(frontier) <= cap_n else rnd.sample(frontier, cap_n)
        scale = len(frontier) / len(cap); new = []; tests = 0
        span = list(range(1 << i))
        deltas = [row_of(i, 0)] * 1
        tabs = []
        for bits in range(1 << len(lev[i])):
            ub = 0
            for b, k in enumerate(lev[i]):
                if bits >> b & 1: ub |= 1 << k
            tabs.append(ub)
        for u in cap:
            prev = [0] * (1 << i)
            for a in range(i):
                ra = row_of(a, u)
                for sset in range(1 << a): prev[sset | (1 << a)] = prev[sset] ^ ra
            for ub in tabs:
                u2 = u | ub; ri = row_of(i, u2); ok = True
                for sset in span:
                    tests += 1
                    if not R[sset | (1 << i)][ri ^ prev[sset]]: ok = False; break
                if ok: new.append(u2)
        nn = len(new) * scale * mult; nt = tests * scale * mult
        sizes.append((len(lev[i]), int(nn), int(nt))); tot_nodes += nn; tot_tests += nt
        mult *= scale; frontier = new
        if not frontier: break
        if len(frontier) > budget: mult *= len(frontier) / budget; frontier = rnd.sample(frontier, budget)
    return sizes, tot_nodes, tot_tests

I0 = load(prep); kp, n2, r1 = I0["kp"], I0["n2"], I0["r1"]; NT = 1 << kp
tables(I0)
c0 = [c for c in I0["cons"] if c["t"] == 0]
def valid(y):
    for c in c0:
        sh = c["l0"]
        for i, ym in enumerate(c["Y"]): sh ^= par(ym, y) << i
        if not c["good"] >> sh & 1: return False
    return True
ys = []; tries = 0
while len(ys) < NS and tries < 300000:
    y = rnd.getrandbits(r1); tries += 1
    if valid(y): ys.append(y)
nvalid = len(ys)
while len(ys) < NS: ys.append(rnd.getrandbits(r1))      # valid assignments are too rare to sample: use arbitrary ones
print(f"first-stage samples: {nvalid} valid of {tries} random assignments" + ("" if nvalid == NS else f"; {NS - nvalid} arbitrary ones added"))
Rs = [allowed(I0, y)[0] for y in ys]
rm = [None] + [reach(I0, t) for t in range(1, NT)]
logd = np.zeros(NT)
for t in range(1, NT):
    logd[t] = np.mean([np.log2(max((R[t] & rm[t]).sum(), 0.5) / rm[t].sum()) for R in Rs])
print(f"{NS} samples; mean log2 density per coset: min {logd[1:].min():.2f} median {np.median(logd[1:]):.2f}; total {logd[1:].sum():.1f} bits ({time.time()-t0:.1f} s)", flush=True)
# greedy order
rowU = I0["rowU"]
chosen, span, ech_b = [], [0], []
def gain(t):
    b = list(ech_b); k = 0
    for mk in rowU(t):
        v = mk
        for x in b: v = min(v, v ^ x)
        if v: b.append(v); k += 1
    return k
plan = []
for step in range(kp):
    best = None
    inspan = set(span)
    for t in range(1, NT):
        if t in inspan: continue
        k = gain(t); cost = k + sum(logd[t ^ s] for s in span)
        if best is None or (cost, k) < best[:2]: best = (cost, k, t)
    cost, k, t = best
    chosen.append(t); plan.append((t, k, round(cost, 2)))
    for mk in rowU(t):
        v = mk
        for x in ech_b: v = min(v, v ^ x)
        if v: ech_b.append(v)
    span = span + [s ^ t for s in span]
print("greedy order (coset, new unknowns, log2 branching):", plan, flush=True)
for name, I, Rl in (("default", I0, Rs),):
    for si, R in enumerate(Rl):
        sz, nn, nt = static_search(I, R)
        print(f"  {name} order, sample {si}: nodes {nn:.3g} tests {nt:.3g} levels {sz}", flush=True)
I1 = load(prep, basis=chosen, verbose=True); tables(I1)
for si, y in enumerate(ys):
    R, ok0 = allowed(I1, y)
    sz, nn, nt = static_search(I1, R)
    print(f"  greedy order, sample {si}: nodes {nn:.3g} tests {nt:.3g} levels {sz}", flush=True)
json.dump({"basis": chosen}, open(outp, "w"))
print(f"done ({time.time()-t0:.1f} s)")
