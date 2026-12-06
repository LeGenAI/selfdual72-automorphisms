"""Every planted test found exactly two solutions.  Check that they are
beta0 and beta0 + eps_T (modulo N), eps_T the symmetry of transversal_check.py:
the permutation g behind eps_T maps the words of C(beta) over v to words of
C(beta + eps_T) over the same v of the same weight, so both forms violate the
same condition words and both solve the planted problem.

Usage: python3 -I planted_pairs.py   (reads data/planted/*_fast.sols)
"""
import glob
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from klein_prep import CodeData, KleinClass, rep_from_beta, parse_solution_line  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    for path in sorted(glob.glob(os.path.join(HERE, "data", "planted", "*_fast.sols"))):
        name = os.path.basename(path)[:-len("_fast.sols")]
        tag = name.rsplit("_s", 1)[0]
        sols = [parse_solution_line(l) for l in open(path) if l.startswith("SOL")]
        orddir = "cls_ord" if os.path.exists(os.path.join(HERE, "data", "cls_ord", tag + ".cls")) else "cls"
        side = json.load(open(os.path.join(HERE, "data", orddir, tag + ".json")))
        cd = CodeData(side["D_basis"], 36, 16)
        kc = KleinClass(cd, side["tau"], tprime=side["tprime"])
        T = 0
        for j in range(36):
            if j < side["tau"][j]:
                T |= 1 << j
        if len(sols) != 2:
            print("%s: %d solutions" % (name, len(sols)))
            continue
        (x1, M1), (x2, M2) = sols
        G1, G2 = kc.gram(x1, M1), kc.gram(x2, M2)
        diff = lambda f, g: kc.beta_vec(G1, f, g) ^ kc.beta_vec(G2, f, g) ^ ((f & g & T).bit_count() & 1)
        xd, Md = rep_from_beta(kc, diff)
        ok = xd == 0 and all(m == 0 for m in Md)
        print("%s: 2 solutions, x = %x and %x; second = first + eps_T modulo N: %s" % (name, x1, x2, ok))


if __name__ == "__main__":
    main()
