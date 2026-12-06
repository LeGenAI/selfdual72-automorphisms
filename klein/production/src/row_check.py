#!/usr/bin/env python3
"""Reference check of c22_row (2026-11-10).
  row_check.py levels PREP ORDER.json TRACE.txt   exact level sizes of the row search for the assignments y in a ROW_TRACE
                                                  output, computed in Python from the constraints, compared line by line
  row_check.py points PREP ORDER.json N SEED      for N random points x of the affine space: every coset is violated in
                                                  the x-space evaluation of the prep constraints iff its row is outside R_t
  row_check.py solutions PREP TAB.json OUT.txt OLD.out   solutions of c22_row (y, u) -> x, compared as a set with the
                                                  SOLUTION lines of the old solver"""
import sys, json, random, os
import numpy as np
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from rowlib import load, popc, par  # path line: allows python3 -I
mode = sys.argv[1]
def tables(I):
    NT = 1 << I["kp"]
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
if mode == "levels":
    prep, order, trace = sys.argv[2:5]
    basis = None if order == "-" else json.load(open(order))["basis"]
    I = load(prep, basis=basis, verbose=False); tables(I)
    kp, EC, piv_pos = I["kp"], I["EC"], I["piv_pos"]
    lev = [[k for k, (i, j) in enumerate(piv_pos) if i == r] for r in range(kp)]
    row_of = lambda i, u: sum(par(EC[i][j][2], u) << j for j in range(kp))
    nok = nbad = 0
    for l in open(trace):
        if not l.startswith("JC "): continue
        p = l.split(); y = int(p[1], 16); eng = list(map(int, p[2:]))
        R, ok0 = allowed(I, y)
        ref = [0] * (kp + 1)
        active = [[s for s in range(1 << i) if not R[s | (1 << i)].all()] for i in range(kp)]   # cosets with a condition
        if ok0:
            frontier = [0]; ref[0] = 1
            for i in range(kp):
                new = []
                for u in frontier:
                    prev = [0] * (1 << i)
                    for a in range(i):
                        ra = row_of(a, u)
                        for s in range(1 << a): prev[s | (1 << a)] = prev[s] ^ ra
                    for bits in range(1 << len(lev[i])):
                        u2 = u
                        for b, k in enumerate(lev[i]):
                            if bits >> b & 1: u2 |= 1 << k
                        ri = row_of(i, u2)
                        if all(R[s | (1 << i)][ri ^ prev[s]] for s in active[i]): new.append(u2)
                ref[i + 1] = len(new); frontier = new
                if not new: break
        if ref == eng: nok += 1
        else: nbad += 1; print("MISMATCH y", hex(y), "engine", eng, "reference", ref)
    print(f"level sizes: {nok} assignments agree, {nbad} disagree")
elif mode == "points":
    prep, order, N, seed = sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
    basis = None if order == "-" else json.load(open(order))["basis"]
    I = load(prep, basis=basis, verbose=False); tables(I)
    kp, r1, n2, EC = I["kp"], I["r1"], I["n2"], I["EC"]
    # constraints of the prep file with their words, evaluated directly on x
    raw = []
    for l in open(prep):
        if l.startswith("C "):
            p = l.split(); w, mm = int(p[1]), int(p[2])
            raw.append((w, [int(h, 16) for h in p[3:3 + mm]], int(p[3 + mm], 16)))
    used = [r for r in raw if r[0] <= I["dtar"] - 4]
    assert len(used) == len(I["cons"])
    rnd = random.Random(seed); agree = 0; viol_tot = 0
    for _ in range(N):
        y = rnd.getrandbits(r1); u = rnd.getrandbits(n2)
        x = I["x0"]
        for i in range(r1):
            if y >> i & 1: x ^= I["ey"][i]
        for k in range(n2):
            if u >> k & 1: x ^= I["du"][k]
        rows = [sum(par(EC[i][j][2], u) << j for j in range(kp)) for i in range(kp)]
        direct = set()
        for (w, funcs, good), c in zip(used, I["cons"]):
            lab = sum(par(f, x) << i for i, f in enumerate(funcs))
            if not good >> lab & 1: direct.add(c["t"])
            # the label itself: constant + Y y + G . (row of the coset)
            rt = 0
            for i in range(kp):
                if c["t"] >> i & 1: rt ^= rows[i]
            lab2 = c["l0"]
            for i, ym in enumerate(c["Y"]): lab2 ^= par(ym, y) << i
            for i, g in enumerate(c["G"]): lab2 ^= par(g, rt) << i
            assert lab2 == lab, "label of a constraint differs between the two evaluations"
        R, ok0 = allowed(I, y)
        viaR = set() if ok0 else {0}
        for t in range(1, 1 << kp):
            r = 0
            for i in range(kp):
                if t >> i & 1: r ^= rows[i]
            if not R[t][r]: viaR.add(t)
        assert direct == viaR, (sorted(direct)[:5], sorted(viaR)[:5])
        agree += 1; viol_tot += len(direct)
    print(f"points: {agree} random points, all {len(used)} labels and the violated cosets agree in every case (mean {viol_tot / N:.1f} violated cosets per point)")
elif mode == "solutions":
    prep, tabj, outp, old = sys.argv[2:6]
    J = json.load(open(tabj)); nv = J["nv"]
    x0 = int(J["x0"], 16); ey = [int(h, 16) for h in J["ey"]]; du = [int(h, 16) for h in J["du"]]
    mine = set()
    for l in open(outp):
        if l.startswith("SOLUTION"):
            p = l.split(); y, u = int(p[2], 16), int(p[4], 16); x = x0
            for i in range(J["r1"]):
                if y >> i & 1: x ^= ey[i]
            for k in range(J["n2"]):
                if u >> k & 1: x ^= du[k]
            mine.add(x)
    ref = set()
    for l in open(old):
        if l.startswith("SOLUTION"):
            bits = l.split()[1:]; ref.add(sum(int(b) << i for i, b in enumerate(bits)))
    print(f"row engine: {len(mine)} solutions; old solver: {len(ref)}; equal as sets: {mine == ref}")
if mode == "expand":
    # row_check.py expand TAB.json GRP.json OUT.txt OLD.out : solutions of a ROW_GROUP run, expanded by the group, vs old solver
    tabj, grpj, outp, old = sys.argv[2:6]
    J = json.load(open(tabj)); G = json.load(open(grpj))
    x0 = int(J["x0"], 16); ey = [int(h, 16) for h in J["ey"]]; du = [int(h, 16) for h in J["du"]]
    els = [([int(c, 16) for c in cols], int(tr, 16)) for cols, tr in G["elements"]]
    def app(cols, x):
        o = 0; t = 0
        while x:
            if x & 1: o ^= cols[t]
            x >>= 1; t += 1
        return o
    reps = set()
    for l in open(outp):
        if l.startswith("SOLUTION"):
            p = l.split(); y, u = int(p[2], 16), int(p[4], 16); x = x0
            for i in range(J["r1"]):
                if y >> i & 1: x ^= ey[i]
            for k in range(J["n2"]):
                if u >> k & 1: x ^= du[k]
            reps.add(x)
    full = {app(cols, x) ^ tr for x in reps for cols, tr in els}
    ref = set()
    for l in open(old):
        if l.startswith("SOLUTION"):
            bits = l.split()[1:]; ref.add(sum(int(b) << i for i, b in enumerate(bits)))
    print(f"solutions of the reduced run: {len(reps)}; expanded by the group: {len(full)}; old solver: {len(ref)}; equal as sets: {full == ref}")
if mode == "closure":
    # row_check.py closure PREP N SEED : random points of the affine space of the given equations only; those satisfying the
    # first-stage constraints must satisfy the derived equations (consequences of the first-stage constraints)
    prep, N, seed = sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    from rowlib import solve
    I = load(prep, verbose=False)
    L0 = I["Lrows"][:I["nL0"]]; extra = I["Lrows"][I["nL0"]:]
    xb, null = solve(L0, I["nv"])
    c0 = []
    k = 0
    raw = []
    for l in open(prep):
        if l.startswith("C "):
            p = l.split(); w, mm = int(p[1]), int(p[2])
            if w <= I["dtar"] - 4: raw.append(([int(h, 16) for h in p[3:3 + mm]], int(p[3 + mm], 16)))
    c0 = [r for r, c in zip(raw, I["cons"]) if c["t"] == 0 and c["v"] is not None] if not os.environ.get("ROW_KEEP") else []
    rnd = random.Random(seed); nval = 0
    for _ in range(N):
        x = xb
        for v in null:
            if rnd.getrandbits(1): x ^= v
        if all(good >> sum(par(f, x) << i for i, f in enumerate(funcs)) & 1 for funcs, good in c0):
            nval += 1
            assert all(par(mk, x) == r for mk, r in extra), "a derived equation fails on a valid point"
    print(f"closure: {len(extra)} derived equations, {len(c0)} first-stage constraints; {nval} of {N} random points valid, all satisfy the derived equations")
if mode == "xsol":
    # row_check.py xsol PREP TAB.json OUT.txt : solutions (y, u) -> x; every x is checked directly against the equations and
    # the (kept) constraints of the prep file; prints the number of solutions and a hash of the sorted set
    import hashlib
    prep, tabj, outp = sys.argv[2:5]
    J = json.load(open(tabj)); I = load(prep, verbose=False)
    x0 = int(J["x0"], 16); ey = [int(h, 16) for h in J["ey"]]; du = [int(h, 16) for h in J["du"]]
    raw = []; L0 = []
    for l in open(prep):
        if l.startswith("C "):
            p = l.split(); w, mm = int(p[1]), int(p[2])
            if w <= I["dtar"] - 4: raw.append(([int(h, 16) for h in p[3:3 + mm]], int(p[3 + mm], 16)))
        elif l.startswith("L "):
            _, h, r = l.split(); L0.append((int(h, 16), int(r)))
    kept = [raw[c["idx"]] for c in I["cons"]]
    xs = set(); okall = True
    for l in open(outp):
        if l.startswith("SOLUTION"):
            p = l.split(); y, u = int(p[2], 16), int(p[4], 16); x = x0
            for i in range(J["r1"]):
                if y >> i & 1: x ^= ey[i]
            for k in range(J["n2"]):
                if u >> k & 1: x ^= du[k]
            ok = all(par(mk, x) == r for mk, r in L0) and all(good >> sum(par(f, x) << i for i, f in enumerate(funcs)) & 1 for funcs, good in kept)
            okall &= ok; xs.add(x)
    h = hashlib.sha1(",".join(f"{x:x}" for x in sorted(xs)).encode()).hexdigest()[:16]
    print(f"xsol: {len(xs)} solutions, each satisfies the {len(L0)} equations and {len(kept)} constraints directly: {okall}; set hash {h}")
if mode == "validcount":
    # row_check.py validcount PREP LO HI : number of natural parts in [LO, HI) satisfying all first-stage constraints
    # (numpy, in blocks; constraints with the smallest good sets first, survivors compacted after each constraint)
    prep, lo, hi = sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    I = load(prep, verbose=False); qn = I["qn"]
    if hi <= 0: hi = 1 << qn
    PAR16 = np.array([popc(v) & 1 for v in range(1 << 16)], dtype=np.uint16)
    def parity(a):
        a = a ^ (a >> np.uint64(32)); a = a ^ (a >> np.uint64(16))
        return PAR16[(a & np.uint64(0xffff)).astype(np.int64)]
    c0 = [c for c in I["cons"] if c["t"] == 0]
    for c in c0:
        assert all((ym >> qn) == 0 for ym in c["Y"])
        c["goodarr"] = np.array([(c["good"] >> v) & 1 for v in range(1 << c["m"])], dtype=bool)
    c0.sort(key=lambda c: c["goodarr"].mean())
    total = 0; B = 1 << 23
    for b in range(lo, hi, B):
        y = np.arange(b, min(b + B, hi), dtype=np.uint64)
        for c in c0:
            lab = np.full(len(y), c["l0"], dtype=np.uint16)
            for i, ym in enumerate(c["Y"]): lab ^= parity(y & np.uint64(ym)) << np.uint16(i)
            y = y[c["goodarr"][lab]]
            if len(y) == 0: break
        total += len(y)
    print(f"validcount: {total} valid natural parts in [{lo}, {hi}) of 2^{qn}; {len(c0)} first-stage constraints; fiber 2^{I['r1'] - qn}")
