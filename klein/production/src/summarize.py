#!/usr/bin/env python3
"""Summary of the C2 x C2 runs from the logs in results/ (2026-11-10).  Usage: summarize.py > results/summary.txt"""
import re, glob, os
def parse(path):
    rows, inf, other = {}, [], []
    if not os.path.exists(path): return rows, inf, other
    for l in open(path):
        p = l.split()
        if "DONE" in l:
            g = lambda k: int(re.search(k + r" (\d+)", l).group(1))
            rows[p[2]] = dict(nat=int(re.search(r"natural 2\^(\d+)", l).group(1)), valid=g("valid"), searched=g("searched"), orbit=g("orbit_sum"),
                              group=g("group"), tests=g("tests"), sol=g("solutions"), secs=float(re.search(r"seconds ([\d.]+)", l).group(1)),
                              agree=int(re.search(r"(\d+) assignments agree", l).group(1)) if "assignments agree" in l else None,
                              dis=int(re.search(r"(\d+) disagree", l).group(1)) if "disagree" in l else None)
        elif "equations inconsistent" in l: inf.append(p[2])
        elif "FAILED" in l: other.append(p[2])
    return rows, sorted(set(inf)), sorted(set(other))
inst = [l.split() for l in open("data/instances_all.txt")]
print(f"instances: {len(inst)} (free {sum(1 for i in inst if i[2] == '9')}, fixed dimension 10: {sum(1 for i in inst if i[2] == '10')}, 11: {sum(1 for i in inst if i[2] == '11')})\n")
for title, path in (("symmetric pass (freeness constraints included for the non-free instances)", "results/stratum_symmetric.log"),
                    ("symmetric pass without freeness constraints (non-free instances)", "results/stratum_plain.log")):
    rows, inf, other = parse(path)
    if not rows and not inf: continue
    print(title)
    print(f"  finished: {len(rows)}; derived equations inconsistent (no first-stage assignment): {len(inf)} {inf}; not finished here: {other}")
    print(f"  solutions: {sum(r['sol'] for r in rows.values())}")
    print(f"  orbit sizes add up to the number of valid assignments in every run: {all(r['valid'] == r['orbit'] for r in rows.values())}")
    print(f"  level checks: {sum(r['agree'] or 0 for r in rows.values())} assignments agree, {sum(r['dis'] or 0 for r in rows.values())} disagree")
    print(f"  valid first-stage assignments: {sum(r['valid'] for r in rows.values())}; searched: {sum(r['searched'] for r in rows.values())}; "
          f"tests: {sum(r['tests'] for r in rows.values()):.3g}; engine time: {sum(r['secs'] for r in rows.values()) / 3600:.2f} core-hours")
    print(f"  instances without any valid first-stage assignment: {sum(1 for r in rows.values() if r['valid'] == 0)}")
    print("  largest runs:")
    for k, r in sorted(rows.items(), key=lambda kv: -kv[1]["secs"])[:8]:
        print(f"    {k}: natural part 2^{r['nat']}, valid {r['valid']}, searched {r['searched']}, group {r['group']}, {r['secs']:.0f} s")
    print()
print("pass without symmetry (first version of the code, all first-stage assignments)")
for l in open("results/full_runs_master.log"):
    if "finished chunks" in l: print("  " + l.strip()[20:])
tot = {}
for f in glob.glob("results/full_runs/*.out"):
    n = re.match(r"(F\d+_c\d+)_c\d+\.out", os.path.basename(f)).group(1)
    for l in open(f):
        if l.startswith("DONE"):
            a = tot.setdefault(n, [0, 0, 0.0]); a[0] += int(re.search(r"assignments (\d+)", l).group(1)); a[1] += int(re.search(r"solutions (\d+)", l).group(1)); a[2] += float(re.search(r"seconds ([\d.]+)", l).group(1))
for n, a in sorted(tot.items()): print(f"  {n}: {a[0]} first-stage assignments, solutions {a[1]}, {a[2] / 3600:.2f} core-hours")
# comparison with the old solver (small instances finished there)
old = {}
for f in glob.glob("old_solver_runs/*.out"):  # outputs of the earlier solver (not part of this repository)
    k = os.path.basename(f)[:-4]; t = open(f).read()
    d = re.search(r"DONE nodes (\d+) solutions (\d+) .* boundary (\d+)", t)
    if d: old[k] = int(d.group(3))
    elif "UNSAT" in t: old[k] = "UNSAT at root"
rows, inf, _ = parse("results/stratum_symmetric.log")
print("\nold solver, instances finished there:", len(old))
print("  UNSAT at root there:", sorted(k for k, v in old.items() if v == "UNSAT at root"))
print("  stage-boundary nodes there > 0:", sorted(k for k, v in old.items() if v != "UNSAT at root" and v > 0))
print("  of the others, valid first-stage assignments here = 0:", sum(1 for k, v in old.items() if v == 0 and k in rows and rows[k]["valid"] == 0),
      "of", sum(1 for k, v in old.items() if v == 0))
print("  instances with no valid first-stage assignment here that the old solver had not finished:",
      sorted(k for k, r in rows.items() if r["valid"] == 0 and k not in old))
