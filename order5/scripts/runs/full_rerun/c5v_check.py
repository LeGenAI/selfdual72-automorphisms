#!/usr/bin/env python3
"""Check one shard of the full re-run of the last level without the orderly test and without the rotation reduction
(2026-11-10).  Usage: c5v_check.py SHARD N
Inputs: out/SSSS.jsonl (forced pairs), out/SSSS.keys (dcanon output, same order), out/SSSS.log (engine log),
src/census_keys.txt.gz (the 607,604 canonical keys of the original run), orig/SSSS.jsonl (original hit lines of the
classes of this shard).  Writes out/SSSS.summary.json and out/SSSS.found.gz (indices of the census classes met)."""
import sys, json, gzip, re, collections
i, N = int(sys.argv[1]), int(sys.argv[2]); b = f"out/{i:04d}"
census = {l.strip(): k for k, l in enumerate(gzip.open("src/census_keys.txt.gz", "rt"))}
log = open(b + ".log").read()
m = re.search(r"final \d+/\d+: classes (\d+), candidates (\d+), isotropic (\d+), admissible (\d+), non-orderly (\d+), dual_ok (\d+), "
              r"L with some arrangement (\d+), arrangements passing all inequalities (\d+), d16 (\d+), forced (\d+)", log)
assert m, "no final summary line in the engine log"
st = dict(zip(("classes", "candidates", "isotropic", "admissible", "non_orderly", "dual_ok", "L_some_arr", "arr_pass", "d16", "forced"), map(int, m.groups())))
assert "rotation-skipped 0" in log and st["non_orderly"] == 0, "the run was not made with --no-orderly --no-rot"
hits = [json.loads(l) for l in open(b + ".jsonl") if l.strip()]
keys = [l.split() for l in open(b + ".keys")] if hits else []
assert len(hits) == len(keys) == st["forced"], (len(hits), len(keys), st["forced"])
found, new, aut = set(), [], collections.Counter()
for h, (tag, key, a, w) in zip(hits, keys):
    assert int(tag) == h["class"] and h["class"] % N == i and w == "5082"
    aut[a] += 1
    if key in census: found.add(census[key])
    else: new.append((h["class"], key))
mine = {(h["class"], tuple(h["L"]), h["F"], h["plane"], h["Q"]) for h in hits}
orig = [json.loads(l) for l in open(f"orig/{i:04d}.jsonl") if l.strip()]
orig_missing = [o for o in orig if (o["class"], tuple(o["L"]), o["F"], o["plane"], o["Q"]) not in mine]
gzip.open(b + ".found.gz", "wt").write("\n".join(map(str, sorted(found))) + "\n")
if new: open(b + ".newkeys.txt", "w").write("\n".join(f"{c} {k}" for c, k in new) + "\n")
if orig_missing: open(b + ".origmissing.jsonl", "w").write("\n".join(json.dumps(o) for o in orig_missing) + "\n")
json.dump(dict(shard=i, stats=st, hits=len(hits), classes_of_D=len(found) + len({k for _, k in new}), new_keys=len({k for _, k in new}),
               original_hits=len(orig), original_missing=len(orig_missing), aut=dict(aut)), open(b + ".summary.json", "w"))
print(f"shard {i}: classes {st['classes']}, forced pairs {len(hits)}, codes D {len(found)}, not in the census {len(new)}, "
      f"original hits {len(orig)}, of these missing here {len(orig_missing)}")
