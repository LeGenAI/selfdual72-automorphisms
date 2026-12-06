"""Second computation of Aut(D) for the 41 codes, from the words of weight 10 and 12
(instead of the words of weight 8 and 10), with nauty on a different graph;
the two groups must be equal as sets of permutations.  Also recounts the classes
of fixed-point-free involutions with a different method (orbit of a
representative under conjugation by the generators only).

Usage: python3 -I aut_check2.py data/classes36.json
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf2 import rank, span_list, wt, perm_apply, Echelon  # noqa: E402
from nauty_tools import run_dreadnaut  # noqa: E402
from aut_classes import closure, compose, inverse  # noqa: E402


def main():
    data = json.load(open(sys.argv[1]))
    total = 0
    by_r = {}
    for code in data:
        basis = code["rows"]
        words = [w for w in span_list(basis) if wt(w) in (10, 12)]
        assert rank(words) == 18
        gens, order, _, _ = run_dreadnaut(36, words, want_canon_hash=False)
        G2 = closure([tuple(g) for g in gens], 36)
        G1 = closure([tuple(g) for g in code["aut_gens"]], 36)
        assert G1 == G2, "groups differ for code %d" % code["index"]
        # classes of fpf involutions: orbits under conjugation by generators
        ident = tuple(range(36))
        inv = {g for g in G2 if g != ident and compose(g, g) == ident and all(g[i] != i for i in range(36))}
        gl = [tuple(g) for g in gens]
        classes = []
        while inv:
            t = min(inv)
            orb = {t}
            fr = [t]
            while fr:
                nxt = []
                for u in fr:
                    for g in gl:
                        c = compose(compose(inverse(g), u), g)
                        if c not in orb:
                            orb.add(c)
                            nxt.append(c)
                fr = nxt
            inv -= orb
            # r = dim D^tau
            imgs = [b ^ perm_apply(t, b) for b in basis]
            r = 18 - rank(imgs)
            classes.append((r, len(orb)))
        first = sorted((c["r"], c["class_size"]) for c in code["classes"])
        assert sorted(classes) == first, ("class lists differ", code["index"])
        for (r, _) in classes:
            by_r[r] = by_r.get(r, 0) + 1
        total += len(classes)
    print("Aut(D) from weight-10/12 words equals Aut(D) from weight-8/10 words for all 41 codes")
    print("classes of fixed-point-free involutions recounted:", total, dict(sorted(by_r.items())))


if __name__ == "__main__":
    main()
