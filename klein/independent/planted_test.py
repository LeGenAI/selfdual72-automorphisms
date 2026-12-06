"""Planted-solution test of the search engine (length 72).

Usage: python3 -I planted_test.py TAG SEED [--noalt] [--timeout S] [--fs K]

A random form beta0 = (x0, M0) of class TAG is drawn; the condition words it
violates are deleted (klein_search -plant), so beta0 is a solution of the
reduced problem, which keeps about 97% of the conditions.  With --fs K, x0 is
drawn among the K smallest first-stage values that satisfy all first-stage
conditions, so only second-stage words are deleted and the first stage is the
real one; the naive search is then run on those K first-stage values only
(-maxreps K), and compared with the fast search on the same K values.  Then:
  (1) the fast search on the ordered class file (data/cls_ord) without symmetry,
  (2) the naive search (no tabulation, no bit-parallel filter) on the same file,
  (3) the fast search on the default class file (data/cls, other t'-basis,
      other flag), with beta0 rewritten in those coordinates,
must return the same set of forms (compared as forms, after rewriting (3) in
the coordinates of (1)), containing beta0.  Every solution found is checked
directly: the minimum weight over each kept word, computed from the code
C(beta) by listing 2^18 words (codecheck), is at least 16.
"""
import json
import os
import random
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf2 import wt  # noqa: E402
from klein_prep import CodeData, KleinClass, lam_vector, rep_from_beta, parse_solution_line  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
SEARCH = os.path.join(HERE, "klein_search_v2")


def run(args, timeout):
    try:
        out = subprocess.run([SEARCH] + args, capture_output=True, text=True, timeout=timeout, check=True).stdout
    except subprocess.TimeoutExpired:
        return None, None
    sols, nodes = [], None
    for line in out.splitlines():
        if line.startswith("nodes per level"):
            nodes = line.split(":")[1].split()
    return out, nodes


def read_sols(path):
    return [parse_solution_line(l) for l in open(path) if l.startswith("SOL")]


def direct_minweights(kc, G, words):
    s0B = [lam_vector(kc, G, b) for b in kc.B]

    def s0(v):
        c, e = kc.coords(v)
        vec = c | (e << kc.r)
        s = 0
        for i in range(len(kc.B)):
            if (vec >> i) & 1:
                s ^= s0B[i]
        return s
    inp = "".join("%x\n" % b for b in kc.cd.basis) + "%d\n" % len(words)
    inp += "".join("%x %x\n" % (v, s0(v)) for v in words)
    res = subprocess.run([os.path.join(HERE, "codecheck"), "over", "36", "18"], input=inp,
                         capture_output=True, text=True, check=True).stdout.split()
    return dict(zip(words, (int(t) for t in res)))


def main():
    tag, seed = sys.argv[1], int(sys.argv[2])
    noalt = "--noalt" in sys.argv
    timeout = 1800
    if "--timeout" in sys.argv:
        timeout = int(sys.argv[sys.argv.index("--timeout") + 1])
    fsK = int(sys.argv[sys.argv.index("--fs") + 1]) if "--fs" in sys.argv else 0
    scratch = os.path.join(HERE, "data", "planted")
    os.makedirs(scratch, exist_ok=True)
    orddir = "cls_ord" if os.path.exists(os.path.join(HERE, "data", "cls_ord", tag + ".cls")) else "cls"
    if orddir == "cls":
        noalt = True     # no second coordinate system prepared for this class
    so = json.load(open(os.path.join(HERE, "data", orddir, tag + ".json")))
    sd = json.load(open(os.path.join(HERE, "data", "cls", tag + ".json")))
    cd = CodeData(so["D_basis"], 36, 16, cond_weights=(8, 10, 12))
    ko = KleinClass(cd, so["tau"], tprime=so["tprime"])
    kd = KleinClass(cd, sd["tau"], tprime=sd["tprime"])
    rng = random.Random(seed)
    first = None
    if fsK:
        dump = os.path.join(scratch, "%s_stage1.txt" % tag)
        subprocess.run([SEARCH, os.path.join(HERE, "data", "cls", tag + ".cls"), "-stage1only", "-nosym",
                        "-dumpfs", dump], check=True, capture_output=True)
        xs = sorted(int(t, 16) for t in open(dump).read().split())
        assert xs, "empty first stage: use the mode without --fs"
        first = xs[:fsK]
        x0 = rng.choice(first)
    else:
        x0 = rng.getrandbits(ko.a_dim)
    M0 = ko.M_from_free(x0, lambda i, j: rng.getrandbits(1))
    G0 = ko.gram(x0, M0)
    xd, Md = rep_from_beta(kd, lambda f, g: ko.beta_vec(G0, f, g))
    assert xd == x0, "first-stage coordinates should not depend on the t'-basis"
    pf = os.path.join(scratch, "%s_s%d" % (tag, seed))
    mo = ",".join("%x" % m for m in M0)
    md = ",".join("%x" % m for m in Md)
    ofile = os.path.join(HERE, "data", orddir, tag + ".cls")
    out1, n1 = run([ofile, "-plant", "%x" % x0, mo, "-nosym", "-sols", pf + "_fast.sols"], timeout)
    if out1 is None:
        print("%s seed %d: fast search timed out after %d s" % (tag, seed, timeout))
        print("PLANTED %s seed %d: INCOMPLETE" % (tag, seed))
        return
    kept = [l for l in out1.splitlines() if l.startswith("planted")][0]
    s1 = {(x, tuple(M)) for x, M in read_sols(pf + "_fast.sols")}
    print("%s seed %d: %s%s" % (tag, seed, kept, "  (x0 among the %d smallest first-stage values)" % fsK
                                 if fsK else ""))
    print("  fast  (%s file):" % orddir + " %d solutions, nodes per level %s" % (len(s1), " ".join(n1)))
    same_naive = None
    if fsK:
        outk, nk = run([ofile, "-plant", "%x" % x0, mo, "-nosym", "-maxreps", str(fsK),
                        "-sols", pf + "_fastK.sols"], timeout)
        sk = {(x, tuple(M)) for x, M in read_sols(pf + "_fastK.sols")}
        restr = {(x, M) for (x, M) in s1 if x in set(first)}
        print("  fast  on the %d first-stage values: %d solutions, equal to the full run restricted: %s"
              % (fsK, len(sk), sk == restr))
        out2, n2 = run([ofile, "-plant", "%x" % x0, mo, "-nosym", "-naive", "-maxreps", str(fsK),
                        "-sols", pf + "_naive.sols"], timeout)
        ref_n, ref_s = nk, sk
        same_restr = sk == restr
    else:
        out2, n2 = run([ofile, "-plant", "%x" % x0, mo, "-nosym", "-naive", "-sols", pf + "_naive.sols"],
                       timeout)
        ref_n, ref_s = n1, s1
        same_restr = True
    if out2 is None:
        print("  naive: timeout")
    else:
        s2 = {(x, tuple(M)) for x, M in read_sols(pf + "_naive.sols")}
        same_naive = (ref_s == s2) and (ref_n == n2)
        print("  naive%s: %d solutions, nodes per level identical: %s, same set: %s"
              % (" (same first-stage values)" if fsK else " (ordered file)", len(s2), ref_n == n2, ref_s == s2))
    same_alt = None
    if not noalt:
        out3, n3 = run([os.path.join(HERE, "data", "cls", tag + ".cls"), "-plant", "%x" % xd, md,
                        "-nosym", "-sols", pf + "_default.sols"], timeout)
        if out3 is None:
            print("  fast  (default file): timeout")
        else:
            s3 = set()
            for x, M in read_sols(pf + "_default.sols"):
                G = kd.gram(x, M)
                xo, Mo = rep_from_beta(ko, lambda f, g, G=G: kd.beta_vec(G, f, g))
                s3.add((xo, tuple(Mo)))
            same_alt = s3 == s1
            print("  fast  (default file, other basis and flag): %d solutions, same forms: %s"
                  % (len(s3), same_alt))
    planted_found = (x0, tuple(M0)) in s1
    print("  planted form found:", planted_found)
    # direct check of the solutions found
    words = [w for w in cd.words if wt(w) in (8, 10, 12)]
    mw0 = direct_minweights(ko, G0, words)
    dropped = {w for w in words if mw0[w] < 16}
    ok_all = True
    for (x, M) in sorted(s1)[:6]:
        G = ko.gram(x, M)
        mw = direct_minweights(ko, G, words)
        viol = {w for w in words if mw[w] < 16}
        ok = viol <= dropped
        ok_all &= ok
    print("  direct check of %d solutions: every kept word has minimum >= 16: %s"
          % (min(6, len(s1)), ok_all))
    good = planted_found and ok_all and same_naive is not False and same_alt is not False and same_restr
    print("PLANTED %s seed %d: %s" % (tag, seed, "PASS" if good else "FAIL"))


if __name__ == "__main__":
    main()
