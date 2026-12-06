"""Aggregate the order-5 campaign: every shard's `final` summary and `gates` records from one or more directories.
usage: aggregate_c5.py OUT.json DIR [DIR ...]
Checks that every shard 0..399 has exactly one finished `final` summary and a finished `gates` run, that the class
counts add up to the level-3 total, and reports |G14|, Γ14 edges and clique numbers (a parent needs |G14| >= 120,
>= 105 edges and a 15-clique).  Shards run by the first engine (no rotation reduction) carry every hit 5 times."""
import sys, os, re, json, glob, collections

LEVEL3 = 2003738
out_path, dirs = sys.argv[1], sys.argv[2:]
final = {}      # shard -> dict
gates_any = {}  # (shard, dir) -> (summary line, records, dir)
for d in dirs:
    for f in glob.glob(os.path.join(d, "final_*.log")):
        i = int(re.search(r"final_(\d+)\.log$", f).group(1))
        for line in open(f, errors="replace"):
            m = re.match(r"final (\d+)/400: classes (\d+), candidates (\d+), isotropic (\d+), admissible (\d+), "
                         r"non-orderly (\d+), dual_ok (\d+), L with some arrangement (\d+), arrangements passing all "
                         r"inequalities (\d+), d16 (\d+), forced (\d+) \((\d+)s\)", line)
            if m:
                assert int(m.group(1)) == i, f
                rec = dict(zip(["shard", "classes", "candidates", "isotropic", "admissible", "nonorderly", "dual_ok",
                                "plane_ok", "arr_ineq", "d16", "forced", "seconds"], map(int, m.groups())))
                rs = re.search(r"rotation-skipped (\d+)", line)
                rec["rotation_reduced"] = rs is not None
                rec["rotation_skipped"] = int(rs.group(1)) if rs else 0
                rec["dir"] = d
                if i in final and final[i]["dir"] != d:
                    print(f"note: shard {i} finished in two places ({final[i]['dir']}, {d}); keeping the first")
                    continue
                final[i] = rec
    for f in glob.glob(os.path.join(d, "gates_*.log")):
        m = re.search(r"gates_(\d+)\.log$", f)
        if not m:          # e.g. gates_job.log, the driver log of a cloud run
            continue
        i = int(m.group(1))
        summ = [l.strip() for l in open(f, errors="replace") if l.startswith("gates:")]
        if not summ:
            continue
        recs = []
        g = os.path.join(d, f"gates_{i}.jsonl")
        if os.path.exists(g):
            for l in open(g):
                try:
                    recs.append(json.loads(l))
                except Exception:
                    pass
        gates_any[(i, d)] = (summ[-1], recs, d)

# gates count only when they were run in the directory whose `final` summary is used for that shard
gates = {i: gates_any[(i, r["dir"])] for i, r in final.items() if (i, r["dir"]) in gates_any}
missing_final = [i for i in range(400) if i not in final]
missing_gates = [i for i in range(400) if i not in gates]
classes = sum(r["classes"] for r in final.values())
G = collections.Counter(); E = collections.Counter(); W = collections.Counter()
b10_fail = 0; nrec = 0; rep_hits = 0; flagged = []
for i, (summ, recs, d) in sorted(gates.items()):
    mult = 1 if final.get(i, {}).get("rotation_reduced", True) else 5
    m = re.search(r"(\d+) rotation duplicates skipped", summ)
    deduped = m is not None and int(m.group(1)) > 0
    for r in recs:
        nrec += 1
        G[r["G14"]] += 1; E[r["edges"]] += 1
        if "omega" in r: W[r["omega"]] += 1
        b10_fail += (not r["B10_ok"])
        if r["G14"] >= 120 or r["edges"] >= 105 or r.get("omega", 0) >= 15:
            flagged.append(dict(r, shard=i))
    rep_hits += len(recs) if (mult == 1 or deduped) else len(recs) // 5
forced_reps = sum(r["forced"] // (1 if r["rotation_reduced"] else 5) for r in final.values())
res = {
    "shards_with_final": len(final), "missing_final": missing_final,
    "shards_with_gates": len(gates), "missing_gates": missing_gates,
    "classes_scanned": classes, "level3_classes": LEVEL3, "classes_ok": classes == LEVEL3,
    "forced_hits_rotation_reps": forced_reps, "gate_records": nrec, "gate_records_rotation_reps": rep_hits,
    "B10_failures": b10_fail,
    "max_G14": max(G) if G else None, "max_edges": max(E) if E else None, "max_omega": max(W) if W else None,
    "G14_hist": dict(sorted(G.items())), "edges_hist": dict(sorted(E.items())), "omega_hist": dict(sorted(W.items())),
    "flagged_G14_ge_120_or_edges_ge_105_or_omega_ge_15": flagged,
    "per_shard_final": [final[i] for i in sorted(final)],
}
json.dump(res, open(out_path, "w"), indent=1)
for k in ["shards_with_final", "shards_with_gates", "classes_scanned", "classes_ok", "forced_hits_rotation_reps",
          "gate_records", "gate_records_rotation_reps", "B10_failures", "max_G14", "max_edges", "max_omega"]:
    print(f"{k}: {res[k]}")
print("missing final:", missing_final[:20], "..." if len(missing_final) > 20 else "")
print("missing gates:", missing_gates[:20], "..." if len(missing_gates) > 20 else "")
print("|G14| tail:", sorted(G.items())[-6:])
print("edges hist:", sorted(E.items()))
print("omega hist:", sorted(W.items()))
print("flagged:", len(flagged))
