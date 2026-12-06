#!/usr/bin/env python3
"""Aggregate the full re-run of the last level (2026-11-10).  Usage: c5v_aggregate.py [NCENSUS]"""
import json, glob, gzip, sys, collections
NC = int(sys.argv[1]) if len(sys.argv) > 1 else 607604
tot = collections.Counter(); found = set(); new = 0; origm = 0; orig = 0; aut = collections.Counter(); n = 0
for f in sorted(glob.glob("out/*.summary.json")):
    s = json.load(open(f)); n += 1
    for k, v in s["stats"].items(): tot[k] += v
    new += s["new_keys"]; origm += s["original_missing"]; orig += s["original_hits"]
    for k, v in s["aut"].items(): aut[k] += v
    found.update(int(x) for x in gzip.open(f.replace(".summary.json", ".found.gz"), "rt").read().split())
print(f"shards with a summary: {n} of 4000")
print("totals:", dict(tot))
print(f"census classes met: {len(found)} of {NC}; keys not in the census (summed over shards): {new}")
print(f"original hit lines: {orig}; missing from the re-run: {origm}")
print("pairs by |Aut(D)|:", dict(aut))
