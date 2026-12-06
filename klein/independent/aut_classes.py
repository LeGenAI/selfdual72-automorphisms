"""Automorphism groups of the 41 self-dual [36,18,8] codes and the conjugacy
classes of fixed-point-free involutions in them.

Usage: python3 -I aut_classes.py data/codes36.json data/classes36.json

For every code: Aut(D) from dreadnaut (graph on coordinates + all words of
weight 8 and 10, which span D), every generator checked to preserve D, the
group listed by closure, its order compared with nauty's, the fixed-point-free
involutions split into conjugacy classes, and for a representative tau of each
class: r = dim D^tau, dim (1+tau)D, and the centraliser Z of tau.
Inequivalence of the 41 codes: canonical-graph hash codes are pairwise
distinct within each weight enumerator.
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf2 import rank, span_list, wt, perm_apply, Echelon  # noqa: E402
from nauty_tools import run_dreadnaut  # noqa: E402


def compose(p, q):
    """first p then q: i -> q[p[i]]"""
    return tuple(q[i] for i in p)


def inverse(p):
    inv = [0] * len(p)
    for i, j in enumerate(p):
        inv[j] = i
    return tuple(inv)


def closure(gens, n):
    ident = tuple(range(n))
    seen = {ident}
    frontier = [ident]
    while frontier:
        new = []
        for g in frontier:
            for s in gens:
                h = compose(g, s)
                if h not in seen:
                    seen.add(h)
                    new.append(h)
        frontier = new
    return seen


def fixed_dim(basis, tau):
    """dim of {x in D: tau x = x} and of (1+tau)D."""
    imgs = [b ^ perm_apply(tau, b) for b in basis]
    r_w = rank(imgs)
    return len(basis) - r_w, r_w


def main():
    src, out = sys.argv[1], sys.argv[2]
    codes = json.load(open(src))
    n = 36
    result = []
    hashes = {}
    total_classes = 0
    by_r = {}
    for code in codes:
        idx = code["index"]
        basis = code["rows"]
        words = [w for w in span_list(basis) if wt(w) in (8, 10)]
        assert rank(words) == 18
        gens, order_str, hashv, _ = run_dreadnaut(n, words)
        ech = Echelon()
        for b in basis:
            ech.add(b)
        for g in gens:
            assert sorted(g) == list(range(n))
            for b in basis:
                assert ech.contains(perm_apply(g, b)), "generator does not preserve D"
        gens_t = [tuple(g) for g in gens]
        G = closure(gens_t, n)
        order = len(G)
        assert float(order_str) == float(order), (order_str, order)
        ident = tuple(range(n))
        fpf_inv = [g for g in G if g != ident and compose(g, g) == ident
                   and all(g[i] != i for i in range(n))]
        remaining = set(fpf_inv)
        classes = []
        Glist = list(G)
        while remaining:
            t = min(remaining)
            cls = set()
            for g in Glist:
                gi = inverse(g)
                c = compose(compose(gi, t), g)
                cls.add(c)
            assert cls <= remaining
            remaining -= cls
            Z = [g for g in Glist if compose(g, t) == compose(t, g)]
            assert len(Z) * len(cls) == order
            r, dw = fixed_dim(basis, t)
            classes.append({"tau": list(t), "class_size": len(cls), "centraliser_order": len(Z),
                            "r": r, "dim_wD": dw,
                            "Z": [list(z) for z in Z] if len(Z) <= 20000 else None})
        # deterministic order of the classes: by (r, class size, tau)
        classes.sort(key=lambda c: (c["r"], c["class_size"], c["tau"]))
        for k, c in enumerate(classes):
            c["class_index"] = k
            by_r[c["r"]] = by_r.get(c["r"], 0) + 1
        total_classes += len(classes)
        hashes.setdefault(tuple(code["weight_distribution"]), []).append(hashv)
        print("code %2d |Aut|=%7d gens=%d fpf-involution classes=%d  r=%s  |Z|=%s" % (
            idx, order, len(gens), len(classes), [c["r"] for c in classes],
            [c["centraliser_order"] for c in classes]))
        result.append({"index": idx, "rows": basis, "aut_order": order,
                       "aut_gens": [list(g) for g in gens], "hash": hashv,
                       "classes": classes})
    for k, v in hashes.items():
        assert len(set(v)) == len(v), "two codes with the same canonical hash"
    print("codes pairwise inequivalent (distinct canonical hashes within each enumerator)")
    print("total classes (D, tau):", total_classes)
    print("by r = dim D^tau:", dict(sorted(by_r.items())))
    json.dump(result, open(out, "w"))


if __name__ == "__main__":
    main()
