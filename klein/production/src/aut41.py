#!/usr/bin/env python3
"""Automorphism groups of the 41 self-dual [36,18,8] codes (nauty on coordinates + spanning low-weight words) and their
fixed-point-free involutions up to conjugacy, with the module data needed for the C2 x C2 branch (2026-10-13)."""
import json, subprocess, sys, re
from sympy.combinatorics import Permutation, PermutationGroup

N, K = 36, 18
CODES = sys.argv[1] if len(sys.argv) > 1 else "../../codes/F36_all41.json"   # usage: aut41.py CODES.json OUT.json
OUT = sys.argv[2] if len(sys.argv) > 2 else "aut41.json"
codes = json.load(open(CODES))


def span_words(rows):
    W = [0]
    for r in rows:
        W += [x ^ r for x in W]
    return W


def rank(vs):
    piv = []
    for v in vs:
        for b in piv:
            v = min(v, v ^ b)
        if v:
            piv.append(v)
    return len(piv)


def nauty_gens(words):
    V = N + len(words)
    lines = [f"n={V} g"]
    for j, w in enumerate(words):
        nb = [i for i in range(N) if w >> i & 1]
        lines.append(f"{N + j}: " + " ".join(map(str, nb)) + ";")
    txt = "\n".join(lines) + ".\n" + f"f=[0:{N-1}]\nx\nq\n"
    out = subprocess.run(["dreadnaut"], input=txt, capture_output=True, text=True).stdout
    gens = []
    cur = ""
    for line in out.splitlines():
        if line.startswith("("):
            if cur:
                gens.append(cur)
            cur = line
        elif line.startswith(" ") and cur:
            cur += " " + line.strip()
        elif cur:
            gens.append(cur); cur = ""
    if cur:
        gens.append(cur)
    perms = []
    for g in gens:
        img = list(range(V))
        for cyc in re.findall(r"\(([^)]*)\)", g):
            pts = list(map(int, cyc.split()))
            for a, b in zip(pts, pts[1:] + pts[:1]):
                img[a] = b
        perms.append(img[:N])
    m = re.search(r"grpsize=([0-9.e+]+)", out)
    return perms, (m.group(1) if m else "?")


def is_aut(perm, rows, Wset):
    for r in rows:
        im = 0
        for i in range(N):
            if r >> i & 1:
                im |= 1 << perm[i]
        if im not in Wset:
            return False
    return True


res = []
for c in codes:
    rows = c["rows_systematic"]
    W = span_words(rows)
    Wset = set(W)
    for wmax in (8, 10, 12):
        words = [w for w in W if 0 < bin(w).count("1") <= wmax]
        if rank(words) == K:
            break
    gens, gs = nauty_gens(words)
    assert all(is_aut(g, rows, Wset) for g in gens)
    G = PermutationGroup([Permutation(g) for g in gens]) if gens else PermutationGroup([Permutation(list(range(N)))])
    order = G.order()
    # fixed-point-free involutions up to conjugacy
    invs = []
    if order <= 2_000_000:
        classes = G.conjugacy_classes()
        for cl in classes:
            g = next(iter(cl))
            if g.order() == 2 and all(g(i) != i for i in range(N)):
                p = [g(i) for i in range(N)]
                # module data: fixed subcode dimension and projected fixed code
                fixed = [w for w in W if all(((w >> i) & 1) == ((w >> p[i]) & 1) for i in range(N))]
                fdim = len(fixed).bit_length() - 1
                orbits = sorted({tuple(sorted((i, p[i]))) for i in range(N)})
                proj = set()
                for w in fixed:
                    proj.add(sum(((w >> a) & 1) << t for t, (a, b) in enumerate(orbits)))
                dproj = min((bin(x).count("1") for x in proj if x), default=0)
                invs.append({"perm": p, "class_size": len(cl), "fixed_dim": fdim, "proj_min_dist": dproj})
    else:
        invs = None
    rec = {"index": c["index"], "A8": c["A8"], "aut_order": int(order), "nauty_grpsize": gs, "span_wmax": wmax,
           "fpf_involution_classes": invs}
    res.append(rec)
    free = [i for i in (invs or []) if i["fixed_dim"] == 9]
    print(f"code {c['index']:2d} A8={c['A8']} |Aut|={order:>9} fpf-inv classes={len(invs) if invs is not None else '?'}"
          f" free={len(free)} d(proj)={[i['proj_min_dist'] for i in free]}", flush=True)
json.dump(res, open(OUT, "w"))
