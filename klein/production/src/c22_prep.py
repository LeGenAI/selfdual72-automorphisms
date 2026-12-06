#!/usr/bin/env python3
"""Preprocessing for the C2 x C2 branch (2026-10-13): tau-equivariant version of c2_prep.py.

Setting: C self-dual doubly even of length 2n, G = <sigma, tau> = C2 x C2 acting fixed-point-freely.
Coordinates: for every G-orbit {i, si, ti, sti} the 'first' coordinates are i and ti and the 'second' ones si and sti, so
C = {(s, s + f) : f in F, s in lambda(f) + F} with F = pi(C(sigma)) self-dual of length n, and tau acts as
(c1, c2) -> (tbar c1, tbar c2) with tbar a fixed-point-free involution in Aut(F).
Unknown: beta(f, g) = lambda(f).g, a symmetric bilinear form on F; C is tau-invariant iff beta is tbar-invariant.
Normalisation: swapping first/second inside a G-orbit (both of its sigma-pairs k and tbar k) adds
u_k u_k^T + u_{tbar k} u_{tbar k}^T (u_k = coordinate-k functional on F); variables = coordinates of beta in a
complement of the span N of these matrices inside the space V of tbar-invariant symmetric forms.
Constraints (as c2_prep.py, target distance d): double evenness beta(f_i, 1) + beta(f_i, f_i) = wt(f_i)/2 (mod 2), and for
every v in F with d/2 <= wt(v) <= d - 2 (one per tbar-orbit) the label (beta(v, g_t))_t over a basis of
S_v = {g in F : g & v = 0} avoids the patterns (e.g_t)_t of all e supported off v with wt(e) < (d - wt v)/2.
Output: the c2_solver.cpp text format.  A json side file records the basis matrices B_t (to rebuild solutions).
"""
import argparse, itertools, json


def popc(x):
    return bin(x).count("1")


def systematic(rows, n):
    """RREF with pivots; returns (perm of coordinates putting pivots first, systematic rows in new coordinates)."""
    R = list(rows); piv = []
    out = []
    for r in R:
        for (p, b) in out:
            if r >> p & 1:
                r ^= b
        if r:
            p = (r & -r).bit_length() - 1
            out = [(q, c ^ r if c >> p & 1 else c) for q, c in out] + [(p, r)]
    k = len(out)
    pivs = sorted(p for p, _ in out)
    others = [j for j in range(n) if j not in pivs]
    order = pivs + others                       # new coordinate t = old coordinate order[t]
    newrows = []
    for p in pivs:
        r = dict(out)[p]
        newrows.append(sum(((r >> order[t]) & 1) << t for t in range(n)))
    return order, newrows


def prep(rows, n, tperm, d, out_path, flag=12):
    K = n // 2
    order, F = systematic(rows, n)
    assert len(F) == K
    inv = {o: t for t, o in enumerate(order)}
    tb = [inv[tperm[order[t]]] for t in range(n)]          # tbar in new coordinates
    assert all(tb[tb[t]] == t and tb[t] != t for t in range(n))
    W = [0]
    for r in F:
        W += [x ^ r for x in W]
    Wset = set(W)
    def img(w):
        o = 0
        for t in range(n):
            if w >> t & 1:
                o |= 1 << tb[t]
        return o
    assert all(img(r) in Wset for r in F), "tbar is not an automorphism of F"
    low = (1 << K) - 1
    coef = lambda w: w & low                    # systematic: coefficients = first K coordinates
    T = [coef(img(r)) for r in F]               # tbar(f_i) = sum_j T[i]_j f_j
    # symmetric forms as 18x18 bit-matrices: encode as tuple of K row ints
    sym_basis = []
    for i in range(K):
        for j in range(i, K):
            M = [0] * K
            M[i] |= 1 << j; M[j] |= 1 << i
            sym_basis.append(M)
    def tr(M):                                  # T M T^T
        # (T M T^T)_{ab} = sum_{i,j} T_ai M_ij T_bj
        TM = []
        for a in range(K):
            row = 0
            for i in range(K):
                if T[a] >> i & 1:
                    row ^= M[i]
            TM.append(row)                      # (T M)_a as row over j
        out = [0] * K
        for a in range(K):
            for b in range(K):
                if popc(TM[a] & T[b]) & 1:
                    out[a] |= 1 << b
        return out
    def flat(M):
        v = 0
        for i in range(K):
            v |= M[i] << (K * i)
        return v
    def unflat(v):
        return [(v >> (K * i)) & low for i in range(K)]
    # V = kernel of (M -> M + T M T^T) on symmetric matrices
    imgs = [(flat(M), flat(tr(M)) ^ flat(M)) for M in sym_basis]
    # kernel via elimination on the image part tracking combinations
    ech = []                                    # (pivot, image, combo)
    kern = []
    for src, im in imgs:
        comb = src
        for p, b, c in ech:
            if im >> p & 1:
                im ^= b; comb ^= c
        if im:
            p = im.bit_length() - 1
            ech.append((p, im, comb))
        else:
            kern.append(comb)
    V = kern
    # normalisation span N
    U = [sum(((F[i] >> k) & 1) << i for i in range(K)) for k in range(n)]
    Nmat = []
    seen = set()
    for k in range(n):
        if k in seen:
            continue
        seen |= {k, tb[k]}
        M = [0] * K
        for kk in (k, tb[k]):
            u = U[kk]
            for i in range(K):
                if u >> i & 1:
                    M[i] ^= u
        Nmat.append(flat(M))
    def reduce_into(basis, v):
        for p, b in basis:
            if v >> p & 1:
                v ^= b
        return v
    eb = []
    for v in Nmat:
        v = reduce_into(eb, v)
        if v:
            p = v.bit_length() - 1
            eb = [(q, c ^ v if c >> p & 1 else c) for q, c in eb] + [(p, v)]
    rankN = len(eb)
    # check N inside V
    vb = []
    for v in V:
        v2 = reduce_into(vb, v)
        if v2:
            p = v2.bit_length() - 1
            vb = [(q, c ^ v2 if c >> p & 1 else c) for q, c in vb] + [(p, v2)]
    assert all(reduce_into(vb, x) == 0 for x in Nmat), "normaliser not inside invariant space"
    comp = []
    for v in V:
        v2 = reduce_into(eb, v)
        if v2:
            p = v2.bit_length() - 1
            eb = [(q, c ^ v2 if c >> p & 1 else c) for q, c in eb] + [(p, v2)]
            comp.append(v)
    nv = len(comp)
    Bs = [unflat(v) for v in comp]
    def functional(a, b):
        m = 0
        for t, B in enumerate(Bs):
            s = 0
            for i in range(K):
                if a >> i & 1:
                    s ^= popc(B[i] & b) & 1
            if s:
                m |= 1 << t
        return m
    lines = [f"n {nv} dimV {len(V)} rankN {rankN}"]
    one = (1 << n) - 1
    assert one in Wset
    for i in range(K):
        fm = functional(1 << i, coef(one)) ^ functional(1 << i, 1 << i)
        lines.append(f"L {fm:x} {(popc(F[i]) // 2) & 1}")
    nrec = 0
    for v in W:
        w = popc(v)
        if not d // 2 <= w <= d - 2:
            continue
        if img(v) < v:
            continue                            # one constraint per tbar-orbit
        r = (d - w) // 2
        piv = []; kern = []
        for f in F:
            x, full = f & v, f
            for (pb, px, pf) in piv:
                if x >> pb & 1:
                    x ^= px; full ^= pf
            if x:
                pb = x.bit_length() - 1
                piv = [(q, (c ^ x) if c >> pb & 1 else c, (cf ^ full) if c >> pb & 1 else cf) for q, c, cf in piv]
                piv.append((pb, x, full))
            else:
                kern.append(full)
        m = len(kern)
        comp_c = [j for j in range(n) if not v >> j & 1]
        bad = set()
        for kk in range(r):
            for S in itertools.combinations(comp_c, kk):
                e = 0
                for j in S:
                    e |= 1 << j
                pat = 0
                for t, g in enumerate(kern):
                    if popc(e & g) & 1:
                        pat |= 1 << t
                bad.add(pat)
        good = 0
        for pat in range(1 << m):
            if pat not in bad:
                good |= 1 << pat
        funcs = [functional(coef(v), coef(g)) for g in kern]
        lines.append(f"C {w} {m} " + " ".join(f"{fm:x}" for fm in funcs) + f" {good:x}")
        nrec += 1
    open(out_path, "w").write("\n".join(lines) + "\n")
    json.dump({"n": n, "K": K, "order": order, "tbar": tb, "F": F, "B": Bs}, open(out_path + ".json", "w"))
    return {"vars": nv, "dimV": len(V), "rankN": rankN, "constraints": nrec}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--index", type=int, required=True)
    ap.add_argument("--cls", type=int, required=True, help="index into the fpf involution classes of aut41.json")
    ap.add_argument("--out", required=True)
    ap.add_argument("--codes", default="../../codes/F36_all41.json")
    ap.add_argument("--aut", default="../data/aut41.json")
    a = ap.parse_args()
    codes = {c["index"]: c for c in json.load(open(a.codes))}
    aut = {r["index"]: r for r in json.load(open(a.aut))}
    tp = aut[a.index]["fpf_involution_classes"][a.cls]["perm"]
    info = prep(codes[a.index]["rows_systematic"], 36, tp, 16, a.out)
    print(f"code {a.index} class {a.cls}: {info}")
