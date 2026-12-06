"""Checks of the length-48 control (run after klein_search on data/q48/*.cls).

Usage: python3 -I verify_q48.py data/q48
For each class: every solution of the run without symmetry (-nosym) is turned
into a form beta, the code C(beta) is built from D and beta alone, checked to be
doubly even and self-dual, and all 2^24 codewords are listed (codecheck) to get
the weight distribution.  q48's own form must be among the solutions.  The
images under Z of the solutions found at the orbit representative (run with
symmetry) must be exactly the solutions of the run without symmetry.
"""
import json
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf2 import rank, dot, wt, perm_apply  # noqa: E402
from klein_prep import (CodeData, KleinClass, parse_solution_line, check_M,  # noqa: E402
                        rep_from_beta)

HERE = os.path.dirname(os.path.abspath(__file__))


def weight_distribution(gens, N):
    inp = "".join("%x %x\n" % (g >> 64, g & ((1 << 64) - 1)) for g in gens)
    out = subprocess.run([os.path.join(HERE, "codecheck"), "weights", str(N), str(len(gens))],
                         input=inp, capture_output=True, text=True, check=True).stdout
    return {int(a): int(b) for a, b in (l.split() for l in out.split("\n") if l.strip())}


def read_sols(path):
    sols = []
    for line in open(path):
        if line.startswith("SOL"):
            sols.append(parse_solution_line(line))
    return sols


def main():
    d = sys.argv[1]
    info = json.load(open(os.path.join(d, "q48_classes.json")))
    for cl in info:
        tag = cl["tag"]
        cd = CodeData(cl["D_basis"], 24, 12)
        kc = KleinClass(cd, cl["taubar"])
        nos = read_sols(os.path.join(d, tag + "_nosym.sols"))
        sym = read_sols(os.path.join(d, tag + "_sym.sols"))
        nos_set = {(x, tuple(M)) for x, M in nos}
        assert len(nos_set) == len(nos)
        qx = int(cl["q48_form"]["x"], 16)
        qM = tuple(int(t, 16) for t in cl["q48_form"]["M"].split(","))
        print("%s: r=%d, solutions without symmetry %d, at the orbit representative %d" % (
            tag, kc.r, len(nos), len(sym)))
        print("  q48's own form among the solutions:", (qx, qM) in nos_set)
        dists = {}
        for (x, M) in nos:
            check_M(kc, x, M)
            G = kc.gram(x, M)
            gens = kc.code_generators(G)
            assert rank(gens) == 24
            assert all(wt(g) % 4 == 0 for g in gens)
            assert all(dot(g, h) == 0 for g in gens for h in gens)
            dist = weight_distribution(gens, 48)
            key = tuple(sorted(dist.items()))
            dists[key] = dists.get(key, 0) + 1
        for key, cnt in dists.items():
            dd = dict(key)
            dmin = min(w for w in dd if w > 0)
            print("  %d forms: doubly-even self-dual [48,24,%d], A12=%d" % (cnt, dmin, dd.get(12, 0)))
        # images under Z of the solutions at the representative
        Z = cl["Z"]
        imgs = set()
        for (x, M) in sym:
            G = kc.gram(x, M)
            for z in Z:
                beta = (lambda f, g, G=G, z=z: kc.beta_vec(G, perm_apply(z, f), perm_apply(z, g)))
                x2, M2 = rep_from_beta(kc, beta)
                imgs.add((x2, tuple(M2)))
        print("  images under Z of the %d representative solutions: %d forms, equal to the full set: %s"
              % (len(sym), len(imgs), imgs == nos_set))


if __name__ == "__main__":
    main()
