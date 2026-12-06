#!/usr/bin/env python3
"""Independent checks of the GF(4) [24,12,8] class file (records key[16] aut(u32 LE) d(u8) G[12x24] packed 2 bits).

1. Whole file (numpy, exact integers): keys pairwise distinct; every |Aut| divides g_24 = 3^24 24!; the orbit
   sum sum g_24/|Aut| equals the target 6 sum_P g_22 N(P)/|Aut P| recomputed from the parent census.
2. Parent census: every one of the 377,737 parents had N(P) recomputed by the search workers (log lines
   "N id N(P) words"), and every recomputed value equals the census value.
3. Sample (pure Python GF(4) arithmetic, no engine code): rank 12, Hermitian self-duality, and minimum distance
   exactly 8, using two complementary information sets (a word of weight <= 7 has weight <= 3 on one of them).
"""

import argparse
import glob
import json
import math
import random
import sqlite3
from fractions import Fraction
from pathlib import Path

import numpy as np

# GF(4) = {0, 1, w, w^2} encoded 0,1,2,3 with w^2 = w + 1
ADD = [[a ^ b for b in range(4)] for a in range(4)]
LOG = {1: 0, 2: 1, 3: 2}
EXP = [1, 2, 3]


def mul(a, b):
    return 0 if a == 0 or b == 0 else EXP[(LOG[a] + LOG[b]) % 3]


def conj(a):
    return mul(a, a)


def inv(a):
    return EXP[(-LOG[a]) % 3]


def herm(x, y):
    s = 0
    for a, b in zip(x, y):
        s ^= mul(a, conj(b))
    return s


def rref_on(rows, cols):
    M = [list(r) for r in rows]
    for r, c in enumerate(cols):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None:
            return None
        M[r], M[p] = M[p], M[r]
        iv = inv(M[r][c])
        M[r] = [mul(x, iv) for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [x ^ mul(f, y) for x, y in zip(M[i], M[r])]
    return M


def pivots(rows, n):
    M = [list(r) for r in rows]
    piv, r = [], 0
    for c in range(n):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        iv = inv(M[r][c])
        M[r] = [mul(x, iv) for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [x ^ mul(f, y) for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    return piv


def min_weight_upto(rows, n, wmax):
    """least weight <= wmax of a nonzero codeword (or None), via two complementary information sets"""
    k = len(rows)
    I1 = pivots(rows, n)
    if len(I1) != k:
        return "rank"
    I2 = [c for c in range(n) if c not in I1]
    best = None
    t = wmax // 2
    for cols in (I1, I2):
        M = rref_on(rows, cols)
        if M is None:
            return "infoset"
        def rec(start, left, acc):
            nonlocal best
            for i in range(start, k):
                for c in (1, 2, 3):
                    v = [a ^ mul(c, b) for a, b in zip(acc, M[i])]
                    w = sum(1 for x in v if x)
                    if w <= wmax and (best is None or w < best):
                        best = w
                    if left > 1:
                        rec(i + 1, left - 1, v)
        rec(0, t, [0] * n)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--classes", required=True)
    ap.add_argument("--input", required=True, help="directory with parents.sqlite, census.sqlite, certificate.json")
    ap.add_argument("--logs", required=True, help="glob of worker logs with 'N id N(P)' lines")
    ap.add_argument("--sample", type=int, default=2000)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    inp = Path(args.input)
    C = sqlite3.connect(f"file:{inp / 'census.sqlite'}?mode=ro&immutable=1", uri=True)
    census = {r[0]: (int(r[1]), int(r[2])) for r in C.execute("select parent,aut_order,admissible from counts")}
    cert = json.loads((inp / "certificate.json").read_text())
    last = max(census)
    for j, it in enumerate(cert["additions"]):
        census[last + 1 + j] = (int(it["aut_order"]), int(it["admissible"]))
    assert len(census) == 377737
    g22, g24 = 3 ** 22 * math.factorial(22), 3 ** 24 * math.factorial(24)
    target = 6 * sum(Fraction(g22, a) * N for a, N in census.values())
    assert target.denominator == 1 and str(target.numerator) == cert["target_mass"]
    target = target.numerator
    seen = {}
    bad_N = 0
    for f in glob.glob(args.logs):
        for line in open(f):
            if line.startswith("N "):
                t = line.split()
                pid, N = int(t[1]), int(t[2])
                if census[pid][1] != N:
                    bad_N += 1
                seen[pid] = N
    R = 93
    mm = np.memmap(args.classes, dtype=np.uint8, mode="r")
    cnt = len(mm) // R
    assert cnt * R == len(mm)
    a = mm.reshape(cnt, R)
    keys = np.ascontiguousarray(a[:, :16]).view([("x", ">u8"), ("y", ">u8")]).ravel()
    ks = np.sort(keys, order=["x", "y"])
    dup = int(np.count_nonzero((ks[1:]["x"] == ks[:-1]["x"]) & (ks[1:]["y"] == ks[:-1]["y"])))
    del ks
    aut = a[:, 16:20].copy().view("<u4").ravel()
    ua, ca = np.unique(aut, return_counts=True)
    for u in ua.tolist():
        assert g24 % u == 0
    mass = sum(int(c) * (g24 // int(u)) for u, c in zip(ua.tolist(), ca.tolist()))
    rng = random.Random(20261010)
    idx = rng.sample(range(cnt), min(args.sample, cnt))
    bad_sd = bad_d = 0
    for i in idx:
        packed = a[i, 21:].tolist()
        G = [[(packed[(r * 24 + c) // 4] >> (2 * ((r * 24 + c) % 4))) & 3 for c in range(24)] for r in range(12)]
        if len(pivots(G, 24)) != 12 or any(herm(x, y) for x in G for y in G):
            bad_sd += 1
        if min_weight_upto(G, 24, 8) != 8:
            bad_d += 1
    rec = {"classes": int(cnt), "duplicate_keys": dup, "orbit_sum": str(mass), "target": str(target),
           "certified": dup == 0 and mass == target,
           "parents_with_recomputed_N": len(seen), "parents_total": 377737, "recomputed_N_mismatches": bad_N,
           "all_parents_recomputed": len(seen) == 377737,
           "sample_size": len(idx), "sample_not_self_dual": bad_sd, "sample_distance_not_8": bad_d,
           "aut_distribution": {str(int(u)): int(c) for u, c in zip(ua, ca)}}
    Path(args.out).write_text(json.dumps(rec, indent=1))
    print(json.dumps({k: v for k, v in rec.items() if k != "aut_distribution"}))


if __name__ == "__main__":
    main()
