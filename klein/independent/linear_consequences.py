"""Linear consequences of the first-stage conditions (comparison with the
paper's '7 of them by linear consequences alone', Table 3).

For a class, X = affine space of first-stage assignments x (initially F_2^a).
Repeat until nothing changes: for every word v of wD, the image of X under
x -> R_v x is an affine space I_v; the allowed values I_v minus Bad_v span an
affine hull H_v; replace X by {x in X : R_v x in H_v}.  If some I_v has no
allowed value, X is empty.  Reports dim X at the end (or 'empty').

Usage: python3 -I linear_consequences.py CLSDIR > logs/linear_consequences.log
Reads the class files (first-stage words: coset 0).
"""
import glob
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf2 import Echelon, solve  # noqa: E402


def read_first_stage(path):
    with open(path) as fh:
        assert fh.readline().strip() == "KLEIN2"
        n, r, p, a, one_pos, nwords, nZ, dimN = map(int, fh.readline().split())
        fh.readline()
        fh.readline()
        for _ in range(nZ):
            fh.readline()
        words = []
        for _ in range(nwords):
            parts = fh.readline().split()
            c, s = int(parts[0], 16), int(parts[1])
            if c != 0:
                continue
            R = [int(t, 16) for t in parts[4:4 + a]]
            bad = int(parts[4 + a + r], 16)
            words.append((s, R, bad))
    return a, words


def affine_image(x0, basis, R):
    def app(x):
        y = 0
        for j, col in enumerate(R):
            if (x >> j) & 1:
                y ^= col
        return y
    y0 = app(x0)
    imgs = [app(b) for b in basis]
    e = Echelon()
    ib = [v for v in imgs if e.add(v)]
    return y0, ib, app


def run(path):
    a, words = read_first_stage(path)
    x0, basis = 0, [1 << j for j in range(a)]    # X = x0 + span(basis)
    changed = True
    rounds = 0
    while changed:
        changed = False
        rounds += 1
        for (s, R, bad) in words:
            y0, ib, app = affine_image(x0, basis, R)
            # elements of the image
            vals = [y0]
            for b in ib:
                vals += [v ^ b for v in vals]
            allowed = [v for v in vals if not (bad >> v) & 1]
            if not allowed:
                return "empty", rounds
            h0 = allowed[0]
            e = Echelon()
            hb = [v ^ h0 for v in allowed[1:] if e.add(v ^ h0)]
            if len(hb) == len(ib):
                continue
            # equations: phi(R x - h0) = 0 for phi in the annihilator of span(hb)
            # within F_2^s;  annihilator via solving phi . hb_i = 0
            sol = solve([(h, 0) for h in hb], s)
            phis = sol[1]
            # parametrise x = x0 + sum t_i basis_i ; condition phi(R x0 + sum t_i R b_i - h0) = 0
            eqs = []
            Rb = [app(b) for b in basis]
            base = app(x0) ^ h0
            for phi in phis:
                m = 0
                for i, v in enumerate(Rb):
                    if bin(phi & v).count("1") & 1:
                        m |= 1 << i
                eqs.append((m, bin(phi & base).count("1") & 1))
            res = solve(eqs, len(basis))
            if res is None:
                return "empty", rounds
            t0, ker = res
            nx0 = x0
            for i in range(len(basis)):
                if (t0 >> i) & 1:
                    nx0 ^= basis[i]
            nb = []
            for kvec in ker:
                v = 0
                for i in range(len(basis)):
                    if (kvec >> i) & 1:
                        v ^= basis[i]
                nb.append(v)
            if len(nb) < len(basis):
                changed = True
            x0, basis = nx0, nb
    return len(basis), rounds


def main():
    clsdir = sys.argv[1]
    nempty = 0
    for path in sorted(glob.glob(os.path.join(clsdir, "c*_k*.cls"))):
        tag = os.path.basename(path)[:-4]
        res, rounds = run(path)
        if res == "empty":
            nempty += 1
        print(tag, "empty" if res == "empty" else "dim %d" % res, "rounds %d" % rounds, flush=True)
    print("classes whose first stage is empty by linear consequences alone:", nempty)


if __name__ == "__main__":
    main()
