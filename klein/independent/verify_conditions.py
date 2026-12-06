"""Condition checker against the definition (length 72).

Usage: python3 -I verify_conditions.py CLSDIR TAG NFORMS SEED [--all14]

For NFORMS random forms (x uniform in F_2^a, M uniform among the matrices
satisfying (de)) of the class TAG:
  * the verdict of every condition word as computed by klein_search -eval
    from the class file (the exact path of the search);
  * the code C(beta) built from D and beta alone (generators (s|s+f), (g|g)),
    checked doubly even, self-dual, invariant under sigma and tau;
  * for every word v of D of weight 8, 10, 12 (both v and tau v) and of weight 14
    (all of them with --all14, else a random 2000), the minimum weight of the
    words of C(beta) over v, by listing the 2^18 words (s | s+v), s in s0 + D
    (codecheck over).
Checks: verdict 'violated' <=> minimum over v < 16, for every word; the minimum
over v equals the minimum over tau v; weight-14 words always give >= 16.
"""
import json
import os
import random
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf2 import rank, dot, wt, perm_apply, Echelon  # noqa: E402
from klein_prep import CodeData, KleinClass, lam_vector  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    clsdir, tag, nforms, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    all14 = "--all14" in sys.argv
    side = json.load(open(os.path.join(clsdir, tag + ".json")))
    cd = CodeData(side["D_basis"], 36, 16, cond_weights=(8, 10, 12))
    kc = KleinClass(cd, side["tau"], tprime=side["tprime"])
    rng = random.Random(seed)
    words14 = [w for w in cd.words if wt(w) == 14]
    cond_all = [w for w in cd.words if wt(w) in (8, 10, 12)]
    tot = {"verdicts": 0, "violations": 0, "agree": 0, "w14": 0, "w14_ok": 0}
    for fi in range(nforms):
        x = rng.getrandbits(kc.a_dim)
        M = kc.M_from_free(x, lambda i, j: rng.getrandbits(1))
        G = kc.gram(x, M)
        # the code from D and beta alone
        gens = kc.code_generators(G)
        assert rank(gens) == 72 // 2
        assert all(wt(g) % 4 == 0 for g in gens)
        assert all(dot(g, h) == 0 for g in gens for h in gens)
        ech = Echelon()
        for g in gens:
            ech.add(g)
        lo = (1 << 36) - 1
        for g in gens:
            assert ech.contains((g >> 36) | ((g & lo) << 36))
            assert ech.contains(perm_apply(kc.tau, g & lo) | (perm_apply(kc.tau, g >> 36) << 36))
        # verdicts of the search (C program, class file)
        mstr = ",".join("%x" % m for m in M)
        out = subprocess.run([os.path.join(HERE, "klein_search_v2"), os.path.join(clsdir, tag + ".cls"),
                              "-eval", "%x" % x, mstr], capture_output=True, text=True, check=True).stdout
        verdict = {}
        for line in out.splitlines():
            if line.startswith("V "):
                _, vh, b = line.split()
                verdict[int(vh, 16)] = int(b)
        # lambda on the basis B, then s0(v) by linearity
        s0B = [lam_vector(kc, G, b) for b in kc.B]

        def s0(v):
            c, e = kc.coords(v)
            vec = c | (e << kc.r)
            s = 0
            for i in range(len(kc.B)):
                if (vec >> i) & 1:
                    s ^= s0B[i]
            return s
        test14 = words14 if all14 else rng.sample(words14, 2000)
        allw = cond_all + test14
        inp = "".join("%x\n" % b for b in cd.basis)
        inp += "%d\n" % len(allw)
        inp += "".join("%x %x\n" % (v, s0(v)) for v in allw)
        res = subprocess.run([os.path.join(HERE, "codecheck"), "over", "36", "18"], input=inp,
                             capture_output=True, text=True, check=True).stdout.split()
        mw = dict(zip(allw, (int(t) for t in res)))
        nviol = 0
        for v in cond_all:
            tv = perm_apply(kc.tau, v)
            assert mw[v] == mw[tv], "min weight over v and tau v differ"
            rep = min(v, tv)
            bad = verdict[rep]
            assert bad == (1 if mw[v] < 16 else 0), ("verdict disagrees", hex(v), mw[v], bad)
            tot["verdicts"] += 1
            tot["agree"] += 1
            nviol += bad
        tot["violations"] += nviol
        for v in test14:
            tot["w14"] += 1
            if mw[v] >= 16:
                tot["w14_ok"] += 1
        dmin = min(min(mw.values()), 2 * cd.dmin)
        print("%s form %d: x=%x  words 8-12: %d, violated %d; min weight of C(beta) over the "
              "tested words %d; weight-14 words tested %d" % (tag, fi, x, len(cond_all), nviol,
                                                              dmin, len(test14)), flush=True)
    print("SUMMARY %s: %d verdicts (both v and tau v), all agree with the direct minimum weight; "
          "%d violations; weight-14 words: %d tested, %d with minimum >= 16" % (
              tag, tot["verdicts"], tot["violations"], tot["w14"], tot["w14_ok"]))
    assert tot["w14"] == tot["w14_ok"]


if __name__ == "__main__":
    main()
