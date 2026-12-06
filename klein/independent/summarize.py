"""Per-class result table from the logs of run_all.sh and run_nosym.sh.

Usage: python3 -I summarize.py > results_table.md
"""
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))


def parse(path):
    d = {}
    for line in open(path):
        if not line.startswith("c"):
            continue
        tag = line.split()[0]
        m = re.search(r"satisfying=(\d+) representatives=(\d+)", line)
        s = re.search(r"solutions=(\d+) complete=(\w+) time=([\d.]+)", line)
        d[tag] = (int(m.group(1)), int(m.group(2)), int(s.group(1)), s.group(2), float(s.group(3)))
    return d


def nodes(tag, suffix=""):
    p = os.path.join(HERE, "logs", "search_%s%s.log" % (tag, suffix))
    for line in open(p):
        if line.startswith("nodes per level"):
            v = [int(t) for t in line.split(":")[1].split()]
            depth = max([k for k, n in enumerate(v) if n > 0], default=-1)
            return sum(v), depth
    return 0, -1


def main():
    sym = parse(os.path.join(HERE, "logs", "search_all.log"))
    nos = parse(os.path.join(HERE, "logs", "search_all_nosym.log"))
    print("| class | r | 1 in wD | |Z| | x bits | M bits | words | stage 1 | reps | nodes (sym) | deepest column | "
          "solutions (sym / no sym) | s (sym / no sym) |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    tot = {"s1": 0, "reps": 0, "t1": 0.0, "t2": 0.0, "empty": {9: 0, 10: 0, 11: 0}}
    for tag in sorted(sym):
        side = json.load(open(os.path.join(HERE, "data", "cls", tag + ".json")))
        r = side["r"]
        mbits = r * (r - 1) // 2 + (1 if side["one_pos"] >= 0 else 0)
        s1, reps, sol, comp, t = sym[tag]
        s1n, repsn, soln, compn, tn = nos[tag]
        assert s1 == s1n and repsn == s1n and comp == "yes" and compn == "yes"
        nd, depth = nodes(tag)
        tot["s1"] += s1
        tot["reps"] += reps
        tot["t1"] += t
        tot["t2"] += tn
        if s1 == 0:
            tot["empty"][r] += 1
        print("| %s | %d | %s | %d | %d | %d | %d | %d | %d | %d | %s | %d / %d | %.1f / %.1f |" % (
            tag, r, "yes" if side["one_pos"] < 0 else "no", side["Z_order"], side["a"], mbits,
            side["words"], s1, reps, nd, depth if s1 else "-", sol, soln, t, tn))
    print()
    print("Totals: first-stage assignments %d, Z-representatives %d; classes with empty first stage %s "
          "(total %d); time %.0f s (with Z), %.0f s (without Z)." % (
              tot["s1"], tot["reps"], tot["empty"], sum(tot["empty"].values()), tot["t1"], tot["t2"]))


if __name__ == "__main__":
    main()
