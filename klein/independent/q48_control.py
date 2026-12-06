"""Length-48 control: q48 and a Klein four subgroup of PSL(2,47).

Usage: python3 -I q48_control.py OUTDIR

Builds the extended binary QR code of length 48 on PG(1,47) = {0..46, inf=47},
checks it is doubly-even self-dual [48,24,12] and invariant under PSL(2,47),
lists the Klein four subgroups <sigma, tau> with sigma: x -> -1/x, splits them
into classes of pairs (D, tau-bar) (dreadnaut canonical form), and for each class
writes: the class file for klein_search (target weight 12), the form of q48
itself in the search's coordinates, and data for the checks.
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf2 import rank, dot, wt, perm_apply, Echelon, span_list, solve  # noqa: E402
from nauty_tools import run_dreadnaut  # noqa: E402
from klein_prep import CodeData, KleinClass, write_class_file  # noqa: E402
from aut_classes import closure, compose  # noqa: E402

P = 47
INF = 47
N48 = 48


def qr_code():
    Q = sorted({(i * i) % P for i in range(1, P)})
    Nn = sorted(set(range(1, P)) - set(Q))
    cands = []
    for S in (Q, Nn):
        for with_one in (0, 1):
            base = sum(1 << i for i in S) | (with_one << 0)
            shifts = []
            for s in range(P):
                v = 0
                for i in range(P):
                    if (base >> i) & 1:
                        v |= 1 << ((i + s) % P)
                shifts.append(v)
            if rank(shifts) == 24:
                cands.append(shifts)
    for shifts in cands:
        ext = []
        for v in shifts:
            par = wt(v) & 1
            ext.append(v | (par << INF))
        basis = []
        e = Echelon()
        for v in ext:
            if e.add(v):
                basis.append(v)
        if len(basis) != 24:
            continue
        ok = all(dot(a, b) == 0 for a in basis for b in basis) and all(wt(b) % 4 == 0 for b in basis)
        if ok:
            return basis
    raise RuntimeError("no doubly-even extended QR code found")


def mobius(a, b, c, d):
    """permutation of PG(1,47) for x -> (ax+b)/(cx+d)"""
    perm = [0] * N48
    for x in range(N48):
        if x == INF:
            num, den = a, c
        else:
            num, den = (a * x + b) % P, (c * x + d) % P
        if den == 0:
            perm[x] = INF
        else:
            perm[x] = (num * pow(den, P - 2, P)) % P
    return perm


def min_weight(basis):
    words = span_list(basis)
    return min(wt(w) for w in words if w)


def main():
    outdir = sys.argv[1]
    os.makedirs(outdir, exist_ok=True)
    B = qr_code()
    ech = Echelon()
    for b in B:
        ech.add(b)
    dmin = min_weight(B)
    print("q48: rank", rank(B), "doubly even, self-dual, minimum weight", dmin)
    assert dmin == 12
    gens = [mobius(1, 1, 0, 1), mobius(4, 0, 0, 1), mobius(0, P - 1, 1, 0)]  # x+1, 4x (4 = 2^2), -1/x
    for g in gens:
        for b in B:
            assert ech.contains(perm_apply(g, b))
    print("q48 invariant under x+1, 4x, -1/x (generators of PSL(2,47))")
    sigma = mobius(0, P - 1, 1, 0)
    # all involutions of PSL(2,47): x -> (ax+b)/(cx-a), a^2+bc = -1
    invols = set()
    for a_ in range(P):
        for b_ in range(P):
            for c_ in range(P):
                if (a_ * a_ + b_ * c_ + 1) % P == 0:
                    invols.add(tuple(mobius(a_, b_, c_, (-a_) % P)))
    print("involutions in PSL(2,47):", len(invols))
    sig = tuple(sigma)
    taus = [t for t in invols if t != sig and compose(sig, t) == compose(t, sig)]
    print("involutions commuting with sigma (other than sigma):", len(taus))
    # each Klein four group {1, sigma, tau, sigma tau} appears twice
    groups = {}
    for t in taus:
        st = compose(sig, t)
        key = tuple(sorted([t, st]))
        groups[key] = t
    print("Klein four groups containing sigma:", len(groups))
    results = []
    seen = {}
    for key, tau in sorted(groups.items()):
        # coordinates: orbits {i, i sigma, i tau, i sigma tau}
        done = set()
        first = []
        for i in range(N48):
            if i in done:
                continue
            orb = {i, sigma[i], tau[i], sigma[tau[i]]}
            assert len(orb) == 4
            done |= orb
            first += [i, tau[i]]
        second = [sigma[i] for i in first]
        # new coordinate k (0..23) = first[k], 24+k = second[k]
        pos = first + second

        def recoord(v):
            out = 0
            for k, old in enumerate(pos):
                if (v >> old) & 1:
                    out |= 1 << k
            return out
        Bn = [recoord(b) for b in B]
        lo = (1 << 24) - 1
        Dgen = [(b & lo) ^ (b >> 24) for b in Bn]
        Dbasis = []
        e = Echelon()
        for v in Dgen:
            if e.add(v):
                Dbasis.append(v)
        assert len(Dbasis) == 12
        taubar = [first.index(tau[first[k]]) for k in range(24)]
        cdD = CodeData(Dbasis, 24, 12)
        # Aut(D) and centraliser of taubar
        words = [w for w in span_list(Dbasis) if 0 < wt(w) < 24]
        wsel = [w for w in words if wt(w) in (6, 8)]
        if rank(wsel) < 12:
            wsel = words
        agens, order, hashv, _ = run_dreadnaut(24, wsel)
        G = closure([tuple(g) for g in agens], 24)
        assert len(G) == int(float(order))
        tb = tuple(taubar)
        Z = [g for g in G if compose(g, tb) == compose(tb, g)]
        # class of (D, taubar) up to equivalence: canonical hash of the graph
        # coordinates + words + an extra vertex per tau-orbit
        orbit_words = []
        for k in range(24):
            if k < taubar[k]:
                orbit_words.append((1 << k) | (1 << taubar[k]))
        _, _, hash2, _ = run_dreadnaut(24, wsel + orbit_words)
        print("V4 with tau=%s...: |Aut(D)|=%d d(D)=%d dim D^tau=%s |Z|=%d hash(D,tau)=%s" % (
            str(tau[:6]), len(G), cdD.dmin, None, len(Z), hash2))
        if hash2 in seen:
            continue
        seen[hash2] = True
        kc = KleinClass(cdD, taubar)
        tag = "q48_V4_%d" % len(results)
        path = os.path.join(outdir, tag + ".cls")
        nw = write_class_file(kc, path, Z)
        # the form of q48 in the search coordinates
        # lambda(f) = {s : (s | s+f) in C'}; beta(f,g) = s . g
        Cech = Echelon()
        for b in Bn:
            Cech.add(b)

        def lam(f):
            # solve for s: (s | s+f) in C'  <=> s . g = ... use the code directly:
            # find codeword c with c1 + c2 = f by linear algebra over the basis
            eqs = []
            for j in range(24):
                m = 0
                for i, b in enumerate(Bn):
                    if (((b >> j) ^ (b >> (24 + j))) & 1):
                        m |= 1 << i
                eqs.append((m, (f >> j) & 1))
            sol = solve(eqs, 24)
            assert sol is not None
            cmask = sol[0]
            c = 0
            for i in range(24):
                if (cmask >> i) & 1:
                    c ^= Bn[i]
            return c & lo
        # Gram matrix entries needed: S_{kl} = beta(a_k, u_l), M_{ij} = beta(t'_i, t'_j)
        Svec = 0
        for idx, (k_, l_) in enumerate(kc.Spairs):
            if dot(lam(kc.a[k_]), kc.u[l_]):
                Svec |= 1 << idx
        M = [0] * kc.r
        for i in range(kc.r):
            for j in range(kc.r):
                if dot(lam(kc.t[i]), kc.t[j]):
                    M[i] |= 1 << j
        # reduce S modulo pi_1(N); adjust M by the same element of N
        red, combo = kc.N_ech.reduce(Svec)
        x = kc.x_from_S(Svec)
        orbits = kc.orbits
        for gi, (o1, o2) in enumerate(orbits):
            if (combo >> gi) & 1:
                for i in range(kc.r):
                    for j in range(kc.r):
                        ti, tj = kc.t[i], kc.t[j]
                        val = (((ti >> o1) & (tj >> o1)) ^ ((ti >> o2) & (tj >> o2))) & 1
                        if val:
                            M[i] ^= 1 << j
        # sanity: the reduced S equals S_from_x(x)
        assert red == kc.S_from_x(x)
        cols = ",".join("%x" % M[i] for i in range(kc.r))
        info = {"tag": tag, "class_file": path, "r": kc.r, "a": kc.a_dim, "one_pos": kc.one_pos,
                "Z_order": len(Z), "aut_D_order": len(G), "d_D": cdD.dmin, "words": nw,
                "q48_form": {"x": "%x" % x, "M": cols},
                "D_basis": Dbasis, "taubar": taubar, "Z": [list(z) for z in Z]}
        results.append(info)
        print("  class %s: r=%d a=%d one_pos=%d words=%d; q48 form x=%x M=%s" % (
            tag, kc.r, kc.a_dim, kc.one_pos, nw, x, cols))
    json.dump(results, open(os.path.join(outdir, "q48_classes.json"), "w"))
    print("classes of (D, tau-bar) from Klein four groups of PSL(2,47) containing sigma:", len(results))


if __name__ == "__main__":
    main()
