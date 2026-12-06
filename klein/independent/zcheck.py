"""Semantic check of the action of the centraliser Z on the first stage.

Usage: python3 -I zcheck.py TAG [TAG ...]   (reads data/cls/TAG.json)

For each class, for random forms beta = (x, M) and every z in Z (at most 60
elements, chosen at random):
  * the code C(beta^z), beta^z(f, g) = beta(z f, z g), built from D and beta^z
    alone, equals the image of C(beta) under the permutation z^{-1} applied to
    both halves (so beta and beta^z give equivalent codes, by a permutation
    commuting with sigma and tau);
  * the first-stage coordinates of beta^z, obtained from its values on
    (1+tau)D x D by reduction modulo N (rep_from_beta), equal the image of x
    under the matrix of z written into the class file (z_matrix), which is what
    klein_search uses to form orbits.
Finally the orbits of Z on the first-stage assignments that satisfy their
conditions (dumped by klein_search -stage1only -dumpfs) are recomputed in
Python from the semantic action (beta -> beta^z -> rep_from_beta), and their
number is compared with the number of representatives in logs/stage1_all.log.
"""
import json
import os
import random
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf2 import Echelon, rank, perm_apply  # noqa: E402
from klein_prep import CodeData, KleinClass, rep_from_beta  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def span_equal(A, B):
    ea = Echelon()
    for a in A:
        ea.add(a)
    return rank(A) == rank(B) and all(ea.contains(b) for b in B)


def gram_of(kc, beta):
    k = len(kc.B)
    G = [0] * k
    for i in range(k):
        for j in range(k):
            if beta(kc.B[i], kc.B[j]):
                G[i] |= 1 << j
    return G


def apply_cols(cols, x):
    y = 0
    for j, c in enumerate(cols):
        if (x >> j) & 1:
            y ^= c
    return y


def main():
    rng = random.Random(20261206)
    for tag in sys.argv[1:]:
        side = json.load(open(os.path.join(HERE, "data", "cls", tag + ".json")))
        classes = json.load(open(os.path.join(HERE, "data", "classes36.json")))
        m = re.match(r"c(\d+)_k(\d+)$", tag)
        code = [c for c in classes if c["index"] == int(m.group(1))][0]
        cl = [c for c in code["classes"] if c["class_index"] == int(m.group(2))][0]
        Z = [tuple(z) for z in cl["Z"]]
        cd = CodeData(side["D_basis"], 36, 16, cond_weights=(8, 10, 12))
        kc = KleinClass(cd, side["tau"], tprime=side["tprime"])
        n = kc.n
        lo = (1 << n) - 1
        inv = {z: tuple(sorted(range(n), key=lambda i: z[i])) for z in Z}
        # sanity: z centralises tau and preserves D
        ech = Echelon()
        for b in cd.basis:
            ech.add(b)
        for z in Z:
            assert all(z[side["tau"][i]] == side["tau"][z[i]] for i in range(n))
            assert all(ech.contains(perm_apply(z, b)) for b in cd.basis)
        sample = Z if len(Z) <= 60 else rng.sample(Z, 60)
        ncode = nx = 0
        for trial in range(2):
            x = rng.getrandbits(kc.a_dim)
            M = kc.M_from_free(x, lambda i, j: rng.getrandbits(1))
            G = kc.gram(x, M)
            gens = kc.code_generators(G)
            for z in sample:
                bz = lambda f, g, z=z: kc.beta_vec(G, perm_apply(z, f), perm_apply(z, g))
                Gz = gram_of(kc, bz)
                gz = kc.code_generators(Gz)
                zi = inv[z]
                img = [perm_apply(zi, w & lo) | (perm_apply(zi, w >> n) << n) for w in gens]
                assert span_equal(img, gz), "C(beta^z) is not the image of C(beta)"
                ncode += 1
                xz, _ = rep_from_beta(kc, bz)
                assert xz == apply_cols(kc.z_matrix(z), x), "z_matrix disagrees with beta^z"
                nx += 1
        print("%s: |Z|=%d; %d code images and %d first-stage images checked" % (tag, len(Z), ncode, nx), flush=True)
        # orbits on the satisfying first-stage assignments, from the semantic action
        os.makedirs(os.path.join(HERE, "data", "zcheck"), exist_ok=True)
        dump = os.path.join(HERE, "data", "zcheck", tag + "_stage1.txt")
        subprocess.run([os.path.join(HERE, "klein_search_v2"), os.path.join(HERE, "data", "cls", tag + ".cls"),
                        "-stage1only", "-nosym", "-dumpfs", dump], check=True, capture_output=True)
        xs = set()
        for line in open(dump):
            t = line.split()
            if t:
                xs.add(int(t[0], 16))
        if not xs:
            print("%s: empty first stage" % tag)
            continue
        # images of a basis under every z, by the semantic action
        zmaps = []
        for z in Z:
            cols = []
            for j in range(kc.a_dim):
                Mz = kc.M_from_free(1 << j, lambda i, k: 0)
                Gj = kc.gram(1 << j, Mz)
                cols.append(rep_from_beta(kc, lambda f, g, z=z, Gj=Gj: kc.beta_vec(Gj, perm_apply(z, f),
                                                                                  perm_apply(z, g)))[0])
            zmaps.append(cols)
        seen, orbits = set(), 0
        for x in sorted(xs):
            if x in seen:
                continue
            orbits += 1
            orb = {apply_cols(c, x) for c in zmaps}
            assert orb <= xs, "orbit leaves the satisfying set"
            seen |= orb
        logline = [l for l in open(os.path.join(HERE, "logs", "stage1_all.log")) if l.startswith(tag + " ")][0]
        reps = int(re.search(r"representatives=(\d+)", logline).group(1))
        print("%s: %d satisfying first-stage assignments, %d orbits of Z (semantic action); "
              "klein_search representatives: %d -> %s" % (tag, len(xs), orbits, reps,
                                                          "agree" if reps == orbits else "DISAGREE"), flush=True)


if __name__ == "__main__":
    main()
