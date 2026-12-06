#!/usr/bin/env python3
"""Independent classification run for Hermitian self-dual [24,12,8] codes over GF(4).

Parents are the 377,737 classes of Hermitian self-dual [22,11,>=6] codes (723 with d = 8, 377,014 with d = 6).
For a parent P with N(P) admissible projective parameters, every admissible parameter gives two labelled
children up to the three scalars, and the labelled distance-eight mass is

    M_{24,8} = sum_C g_24/|Aut C| = 6 sum_P g_22/|Aut P| N(P),     g_n = 3^n n!.

Each round draws Poisson(S w_P / W) uniform admissible parameters from parent P, w_P = N(P)/|Aut P|, so that the
children are uniform among labelled codes and a class C is drawn with probability proportional to 1/|Aut C|.
Workers (cpp/hermitian_universal_census.cpp, mode h24) recompute N(P) and stop on any disagreement with the
census; the collector (cpp/random_collector.cpp) deduplicates canonical keys and tracks the mass against M.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sqlite3
import subprocess
from fractions import Fraction
from pathlib import Path

import numpy as np


def g(n):
    return 3 ** n * math.factorial(n)


def load(inp: Path):
    P = sqlite3.connect(f"file:{inp / 'parents.sqlite'}?mode=ro&immutable=1", uri=True)
    C = sqlite3.connect(f"file:{inp / 'census.sqlite'}?mode=ro&immutable=1", uri=True)
    counts = {r[0]: (r[1], int(r[2]), r[3]) for r in C.execute("select parent,d,aut_order,admissible from counts")}
    parents = []
    for pid, d, aut, mat in P.execute("select id,d,aut_order,matrix from parents order by id"):
        cd, caut, N = counts[pid]
        assert cd == d and caut == int(aut)
        M = json.loads(mat)
        parents.append((pid, d, int(aut), N, [x for r in M for x in r]))
    last = parents[-1][0]
    cert = json.loads((inp / "certificate.json").read_text())
    for j, item in enumerate(cert["additions"]):
        M = json.loads(item["matrix"]) if isinstance(item["matrix"], str) else item["matrix"]
        parents.append((last + 1 + j, int(item["d"]), int(item["aut_order"]), int(item["admissible"]), [x for r in M for x in r]))
    return parents, cert


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", required=True)
    ap.add_argument("--collector", required=True)
    ap.add_argument("--input", type=Path, required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--round-samples", type=float, default=2e8)
    ap.add_argument("--rounds", type=int, default=1)
    ap.add_argument("--first-round", type=int, default=0)
    ap.add_argument("--seed-base", type=int, default=24000)
    ap.add_argument("--log2cap", type=int, default=26)
    args = ap.parse_args()
    work = args.work
    work.mkdir(parents=True, exist_ok=True)
    parents, cert = load(args.input)
    assert len(parents) == 377737
    assert sum(1 for p in parents if p[1] == 8) == 723 and sum(1 for p in parents if p[1] == 6) == 377014
    target = 6 * sum(Fraction(g(22), p[2]) * p[3] for p in parents)
    assert target.denominator == 1 and str(target.numerator) == cert["target_mass"], "target mass disagrees with census"
    target = target.numerator
    w = np.array([p[3] / p[2] for p in parents], dtype=float)
    W = w.sum()
    (work / "run_parameters.json").write_text(json.dumps({
        "parents": len(parents), "target_mass": str(target), "g24": str(g(24)), "workers": args.workers,
        "round_samples": args.round_samples, "seed_base": args.seed_base,
        "record": "key[16] aut(u32 LE) d(u8) G[12x24] packed 2 bits per entry, row major"}, indent=1))
    for r in range(args.first_round, args.first_round + args.rounds):
        rng = np.random.default_rng(args.seed_base + r)
        quota = rng.poisson(args.round_samples * w / W)
        sel = np.nonzero(quota)[0]
        cost = 0.03 + 0.0001 * quota[sel]
        order = sel[np.argsort(-cost)]
        loads = [0.0] * args.workers
        shards = [[] for _ in range(args.workers)]
        for i in order:
            j = min(range(args.workers), key=lambda t: loads[t])
            loads[j] += 0.03 + 0.0001 * quota[i]
            shards[j].append(i)
        rd = work / f"round_{r:03d}"
        rd.mkdir(exist_ok=True)
        for j, sh in enumerate(shards):
            with open(rd / f"shard_{j:02d}.txt", "w") as f:
                for i in sh:
                    pid, d, aut, N, M = parents[i]
                    f.write(" ".join(["H", str(pid), str(aut), str(int(quota[i])), str(N)] + [str(x) for x in M]) + "\n")
        (rd / "round.json").write_text(json.dumps({"round": r, "seed": args.seed_base + r, "parents_with_quota": int(len(sel)),
                                                   "samples": int(quota.sum()), "estimated_cpu_seconds": float(cost.sum())}, indent=1))
        print(json.dumps({"round": r, "parents_with_quota": int(len(sel)), "samples": int(quota.sum())}), flush=True)
        rfd, wfd = os.pipe()
        coll = subprocess.Popen([args.collector, "--reclen", "93", "--mon", str(g(24)), "--target", str(target),
                                 "--out", str(work), "--stop", "1.0", "--log2cap", str(args.log2cap)], stdin=rfd)
        os.close(rfd)
        procs = [subprocess.Popen([args.engine, "h24", "--q", "2", "--fastkey", "--in", str(rd / f"shard_{j:02d}.txt"),
                                   "--seed", str((args.seed_base + r) * 1000 + j)],
                                  stdout=wfd, stderr=open(rd / f"worker_{j:02d}.log", "w")) for j in range(args.workers)]
        os.close(wfd)
        codes = [p.wait() for p in procs]
        rc = coll.wait()
        print(json.dumps({"round": r, "worker_exit_codes": codes, "collector_exit": rc}), flush=True)
        if any(codes) or rc:
            raise SystemExit("worker or collector failure")
        summ = json.loads((work / "summary.json").read_text())
        print(json.dumps({"round": r, "classes": summ["classes_found_ge3"], "coverage": summ["coverage"]}), flush=True)
        if summ["residual_mass"] == "0":
            print(json.dumps({"certified": True}), flush=True)
            break


if __name__ == "__main__":
    main()
