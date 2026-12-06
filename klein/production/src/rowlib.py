#!/usr/bin/env python3
"""Row structure of a C2 x C2 instance below the first stage (2026-11-10).

Notation as in c22_prep.py.  wF = (1 + tbar)F, T' = F / wF with basis t_1..t_k' (first a basis A of F^tbar / wF, then a
basis E of F / F^tbar).  First stage: beta on wF x F (coordinates y).  Below it the unknown is the symmetric form
M = (beta(t_i, t_j)) on T', an affine family of dimension n2 with coordinates u = values of chosen 'pivot' entries
(row-major order).  For a word v of F in the coset t of wF every label of its constraint is
    s_c(y) + G_c . M t          (G_c: m x k' matrix, M t = the u-part of the row of t),
so the whole problem below the first stage is: find M in the family with  M t in R_t(y)  for every nonzero t in T',
where R_t(y) is the intersection over the constraints of the coset.

This module computes that description from a prep file and checks every identity it uses numerically.
"""
import json, os, random

popc = lambda x: bin(x).count("1")
par = lambda f, x: popc(f & x) & 1


def solve(rows, nv):
    """rows: (mask, rhs) over F_2^nv.  Returns (particular solution with free variables 0, nullspace basis) or None."""
    piv = []
    for mk, r in rows:
        for p, b, br in piv:
            if mk >> p & 1: mk ^= b; r ^= br
        if mk:
            p = mk.bit_length() - 1
            piv = [(q, c ^ mk if c >> p & 1 else c, cr ^ r if c >> p & 1 else cr) for q, c, cr in piv] + [(p, mk, r)]
        elif r: return None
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


class Ech:
    """Echelon basis with tags (tag = combination of the inserted generators)."""
    def __init__(self): self.rows = []
    def add(self, v, tag):
        for p, b, tg in self.rows:
            if v >> p & 1: v ^= b; tag ^= tg
        if v:
            self.rows.append((v.bit_length() - 1, v, tag)); return True
        return False
    def coords(self, v):
        tag = 0
        for p, b, tg in self.rows:
            if v >> p & 1: v ^= b; tag ^= tg
        return (tag if v == 0 else None)


def load(prep_path, maxw=None, verbose=True, basis=None):
    side = json.load(open(prep_path + ".json"))
    n, K, F, Bs, tb = side["n"], side["K"], side["F"], side["B"], side["tbar"]
    nv = len(Bs); low = (1 << K) - 1
    W = [0]
    for r in F: W += [x ^ r for x in W]
    def img(w):
        o = 0; t = 0
        while w:
            if w & 1: o |= 1 << tb[t]
            w >>= 1; t += 1
        return o
    # entry masks: ent[i][j] = mask over the variables of B_t[i][j]
    ent = [[0] * K for _ in range(K)]
    for t, B in enumerate(Bs):
        for i in range(K):
            r = B[i]; j = 0
            while r:
                if r & 1: ent[i][j] |= 1 << t
                r >>= 1; j += 1
    def rowmask(av):
        out = [0] * K; i = 0
        while av:
            if av & 1:
                for j in range(K): out[j] ^= ent[i][j]
            av >>= 1; i += 1
        return out
    def functional(av, bv):
        rm = rowmask(av); m = 0; j = 0
        while bv:
            if bv & 1: m ^= rm[j]
            bv >>= 1; j += 1
        return m
    # prep file
    Lrows, cons_file, target = [], [], None
    for l in open(prep_path):
        if l.startswith("L "):
            _, h, r = l.split(); Lrows.append((int(h, 16), int(r)))
        elif l.startswith("C "):
            p = l.split(); w, mm = int(p[1]), int(p[2])
            cons_file.append((w, [int(h, 16) for h in p[3:3 + mm]], int(p[3 + mm], 16)))
    wts = sorted({w for w, _, _ in cons_file if w > 1})
    dtar = wts[-1] + 2                               # constraints exist for d/2 <= w <= d - 2
    if maxw is None: maxw = dtar - 4                 # words of weight d - 2 never give a condition (parity)
    # subspaces (as words)
    fixed = [w for w in W if img(w) == w]
    eW = Ech(); wFb = []
    for r in F:
        v = r ^ img(r)
        if eW.add(v, 0): wFb.append(v)
    eT = Ech()
    for v in wFb: eT.add(v, 0)
    Ab = []
    for v in fixed:
        if eT.add(v, 1 << len(Ab)): Ab.append(v)
    nA = len(Ab); Eb = []
    for r in F:
        if eT.add(r, 1 << (nA + len(Eb))): Eb.append(r)
    Tb = Ab + Eb; kp = len(Tb)
    assert len(wFb) + kp == K
    if basis is not None:                            # basis of F / wF given as combinations (masks) of the default basis
        Tb0 = Tb; Tb = []
        for bm in basis:
            v = 0
            for i in range(kp):
                if bm >> i & 1: v ^= Tb0[i]
            Tb.append(v)
        eT = Ech()
        for v in wFb: eT.add(v, 0)
        for i, v in enumerate(Tb): assert eT.add(v, 1 << i), "given vectors are not a basis of F / wF"
    cls = lambda v: eT.coords(v)                     # coordinates of v modulo wF in the basis Tb
    # words of the weight constraints, in the order of c22_prep.py
    wcons = []
    it = iter(cons_file)
    cur = next(it)
    order_ok = True
    for v in W:
        w = popc(v)
        if not dtar // 2 <= w <= dtar - 2: continue
        if img(v) < v: continue
        assert cur[0] == w, "constraint order differs from c22_prep.py"
        if w <= maxw:
            piv = []; kern = []
            for f in F:
                x, full = f & v, f
                for (pb, px, pf) in piv:
                    if x >> pb & 1: x ^= px; full ^= pf
                if x:
                    pb = x.bit_length() - 1
                    piv = [(q, (c ^ x) if c >> pb & 1 else c, (cf ^ full) if c >> pb & 1 else cf) for q, c, cf in piv]
                    piv.append((pb, x, full))
                else:
                    kern.append(full)
            rm = rowmask(v & low)
            funcs = []
            for g in kern:
                m = 0; bv = g & low; j = 0
                while bv:
                    if bv & 1: m ^= rm[j]
                    bv >>= 1; j += 1
                funcs.append(m)
            assert funcs == cur[1], "regenerated functionals differ from the prep file"
            wcons.append({"w": w, "v": v, "funcs": funcs, "good": cur[2], "m": len(funcs), "kern": kern})
        cur = next(it, None)
    extra = []
    while cur is not None:
        assert cur[0] == 1, "unexpected trailing constraint"
        extra.append({"w": 1, "v": None, "funcs": cur[1], "good": cur[2], "m": len(cur[1])}); cur = next(it, None)
    # consequences of the first-stage constraints (words of wF): affine hulls, iterated to a fixed point
    c0 = [c for c in wcons if cls(c["v"]) == 0]
    eqs = list(Lrows)
    while True:
        s_ = solve(eqs, nv); assert s_ is not None, "equations inconsistent"
        xb, null = s_; added = False
        for c in c0:
            funcs, good, m = c["funcs"], c["good"], c["m"]
            base = sum(par(f, xb) << i for i, f in enumerate(funcs)); dirs = []
            for dv in null:
                v = sum(par(f, dv) << i for i, f in enumerate(funcs))
                for b in dirs: v = min(v, v ^ b)
                if v: dirs.append(v)
            reach = [base]
            for b in dirs: reach += [x ^ b for x in reach]
            allowed = [l for l in reach if good >> l & 1]
            assert allowed, "first stage infeasible"
            c["exact"] = len(allowed) == len(reach)
            if c["exact"]: continue
            a0 = allowed[0]; hb = []
            for l in allowed[1:]:
                v = l ^ a0
                for b in hb: v = min(v, v ^ b)
                if v: hb.append(v)
            if len(hb) == len(dirs): continue
            _, ann = solve([(b, 0) for b in hb], m)
            for phi in ann:
                if all(par(phi, b) == 0 for b in dirs): continue
                mask = 0
                for i in range(m):
                    if phi >> i & 1: mask ^= funcs[i]
                eqs.append((mask, par(phi, a0))); added = True
        if not added: break
    first_exact = all(c.get("exact", True) for c in c0)
    nL0 = len(Lrows); Lrows = eqs
    # first-stage functionals and pivots
    jcf = [functional(w & low, 1 << j) for w in wFb for j in range(K)]
    cur_b = []
    for mk, r in Lrows:
        for b in cur_b: mk = min(mk, mk ^ b)
        if mk: cur_b.append(mk)
    rankL = len(cur_b); piv_y = []
    # Coordinates of the first stage.  The variables are coordinates of beta modulo the normalisation span N, and N does
    # not vanish on wF x F: N_k(w, f) = w_k (f_k + f_{tbar k}).  The first qn coordinates are the combinations of the
    # entries beta(w_i, f_j) that vanish on N ('natural' coordinates: they are the ones on which the symmetries of the
    # instance act); the remaining ones complete them to all entries on wF x F.
    ents = [(w, j) for w in wFb for j in range(K)]
    nu = []
    for k in range(n):
        k2 = tb[k]
        if k > k2: continue
        v = 0
        for idx, (w, j) in enumerate(ents):
            if (w >> k & 1) and ((F[j] >> k & 1) ^ (F[j] >> k2 & 1)): v |= 1 << idx
        nu.append(v)
    _, ann = solve([(v, 0) for v in nu], len(ents))
    for cmask in ann:
        f = 0; idx = 0; cm = cmask
        while cm:
            if cm & 1: f ^= jcf[idx]
            cm >>= 1; idx += 1
        v = f
        for b in cur_b: v = min(v, v ^ b)
        if v: cur_b.append(v); piv_y.append(f)
    qn = len(piv_y)
    for f in jcf:
        v = f
        for b in cur_b: v = min(v, v ^ b)
        if v: cur_b.append(v); piv_y.append(f)
    r1 = len(piv_y)
    # entries of M and pivot entries (row-major, i <= j)
    entT = [[functional(Tb[i] & low, Tb[j] & low) for j in range(kp)] for i in range(kp)]
    assert all(entT[i][j] == entT[j][i] for i in range(kp) for j in range(kp)), "entries not symmetric"
    piv_u, piv_pos = [], []
    for i in range(kp):
        for j in range(i, kp):
            v = entT[i][j]
            for b in cur_b: v = min(v, v ^ b)
            if v: cur_b.append(v); piv_u.append(entT[i][j]); piv_pos.append((i, j))
    n2 = len(piv_u)
    assert rankL + r1 + n2 == nv, f"rows of T' do not determine the form: {rankL}+{r1}+{n2} != {nv}"
    allf = [(mk, 0) for mk, _ in Lrows] + [(f, 0) for f in piv_y] + [(f, 0) for f in piv_u]
    def section(rhs_L, iy, iu):
        rows = [(mk, r if rhs_L else 0) for mk, r in Lrows]
        rows += [(f, int(i == iy)) for i, f in enumerate(piv_y)] + [(f, int(i == iu)) for i, f in enumerate(piv_u)]
        s = solve(rows, nv); assert s is not None and not s[1]
        return s[0]
    x0 = section(True, -1, -1)
    ey = [section(False, i, -1) for i in range(r1)]
    du = [section(False, -1, k) for k in range(n2)]
    def decomp(f):                                    # functional -> (constant, y-mask, u-mask)
        return par(f, x0), sum(par(f, e) << i for i, e in enumerate(ey)), sum(par(f, d_) << k for k, d_ in enumerate(du))
    EC = [[decomp(entT[i][j]) for j in range(kp)] for i in range(kp)]
    # u-part of the row of a coset t (k' masks over u)
    def rowU(t):
        out = [0] * kp
        for i in range(kp):
            if t >> i & 1:
                for j in range(kp): out[j] ^= EC[i][j][2]
        return out
    # constraints: coset, shift (constant, y-masks) and G_c
    def solve_G(umasks, t):
        ru = rowU(t); e = Ech()
        for j in range(kp): e.add(ru[j], 1 << j)
        G = []
        for um in umasks:
            c = e.coords(um)
            if c is None: return None
            G.append(c)
        return G
    cons = []
    for c in wcons:
        dec = [decomp(f) for f in c["funcs"]]
        t = cls(c["v"])
        G = [cls(g) for g in c["kern"]]                # T'-coordinates of the kernel basis vectors
        ru = rowU(t)
        for (c0, ym, um), g in zip(dec, G):
            chk = 0
            for j in range(kp):
                if g >> j & 1: chk ^= ru[j]
            assert chk == um, "label does not factor through the row of the coset"
        cons.append({"w": c["w"], "t": t, "m": c["m"], "good": c["good"], "l0": sum(d_[0] << i for i, d_ in enumerate(dec)),
                     "Y": [d_[1] for d_ in dec], "G": G, "v": c["v"]})
    # freeness constraints (add_nebe.py): two per nonzero class of F^tbar / wF, in the order of the masks over its basis T
    def ech_n(vs):
        B = []
        for v in vs:
            for p_, b in B:
                if v >> p_ & 1: v ^= b
            if v:
                p_ = v.bit_length() - 1
                B = [(q, c ^ v if c >> p_ & 1 else c) for q, c in B] + [(p_, v)]
        return B
    def red_n(B, v):
        for p_, b in B:
            if v >> p_ & 1: v ^= b
        return v
    if extra:
        wF_n = ech_n([r ^ img(r) for r in F]); Wfix_n = ech_n(fixed)
        Tn = []; cur_n = list(wF_n)
        for p_, v in Wfix_n:
            if red_n(cur_n, v):
                Tn.append(v); cur_n = ech_n([b for _, b in cur_n] + [v])
        assert len(extra) == 2 * ((1 << len(Tn)) - 1), "unexpected number of freeness constraints"
    for idx, c in enumerate(extra):
        mask = idx // 2 + 1; v = 0
        for i in range(len(Tn)):
            if mask >> i & 1: v ^= Tn[i]
        t = cls(v)
        dec = [decomp(f) for f in c["funcs"]]
        G = solve_G([d_[2] for d_ in dec], t)
        assert G is not None, "freeness constraint does not factor through the row of its coset"
        cons.append({"w": 1, "t": t, "m": c["m"], "good": c["good"], "l0": sum(d_[0] << i for i, d_ in enumerate(dec)),
                     "Y": [d_[1] for d_ in dec], "G": G, "v": v})
    for i_, c in enumerate(cons): c["idx"] = i_       # position among the constraints of the prep file that are used
    # ROW_KEEP="p,seed": keep each constraint below the first stage with probability p (relaxed systems with solutions,
    # used only to test the engine on deep levels)
    if os.environ.get("ROW_KEEP"):
        pk, sk = os.environ["ROW_KEEP"].split(","); rk = random.Random(int(sk))
        cons = [c for c in cons if c["t"] == 0 or rk.random() < float(pk)]
    info = dict(n=n, K=K, nv=nv, kp=kp, nA=nA, nE=kp - nA, r1=r1, qn=qn, n2=n2, rankL=rankL, first_exact=first_exact, dtar=dtar, piv_pos=piv_pos, EC=EC, cons=cons,
                Lrows=Lrows, nL0=nL0, piv_y=piv_y, piv_u=piv_u, x0=x0, ey=ey, du=du, Tb=Tb, wFb=wFb, F=F, tb=tb, side=side, rowU=rowU)
    if verbose:
        lev = [sum(1 for (i, j) in piv_pos if i == r) for r in range(kp)]
        print(f"n={n} K={K} variables {nv}, equations rank {rankL} ({nL0} given + first-stage consequences), first stage {r1} (natural part {qn}), below {n2}; "
              f"wF {len(wFb)}, A {nA}, E {kp-nA}; first-stage constraints leave an affine space: {first_exact}")
        print("new unknowns per row of T':", lev)
        print("constraints used:", len(cons), "by weight", {w: sum(1 for c in cons if c['w'] == w) for w in sorted({c['w'] for c in cons})},
              "| first-stage only (coset 0):", sum(1 for c in cons if c["t"] == 0))
    return info
