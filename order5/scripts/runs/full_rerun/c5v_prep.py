#!/usr/bin/env python3
"""Split the hit lines of the original order-5 run by level-3 class modulo N (2026-11-10).
Usage: c5v_prep.py ORIG_HITS.jsonl N OUTDIR"""
import sys, json, os
src, N, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
os.makedirs(out, exist_ok=True)
buckets = [[] for _ in range(N)]; n = 0
for l in open(src):
    l = l.strip()
    if not l: continue
    buckets[json.loads(l)["class"] % N].append(l); n += 1
for i, b in enumerate(buckets):
    open(f"{out}/{i:04d}.jsonl", "w").write("\n".join(b) + ("\n" if b else ""))
print("original hit lines:", n)
