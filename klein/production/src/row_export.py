#!/usr/bin/env python3
"""Write the table for c22_row (2026-11-10).  Usage: row_export.py PREP.txt ORDER.json OUT.tab
ORDER.json: {"basis": [...]} from row_order.py (masks over the default basis of F / wF), or "-" for the default basis."""
import sys, json
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from rowlib import load  # path line: allows python3 -I
prep, order, out = sys.argv[1], sys.argv[2], sys.argv[3]
basis = None if order == "-" else json.load(open(order))["basis"]
I = load(prep, basis=basis)
kp, r1, n2, cons, EC, piv_pos = I["kp"], I["r1"], I["n2"], I["cons"], I["EC"], I["piv_pos"]
lev = [sum(1 for (i, j) in piv_pos if i == r) for r in range(kp)]
assert [i for i, j in piv_pos] == sorted(i for i, j in piv_pos)
with open(out, "w") as f:
    f.write(f"ROW {kp} {r1} {n2} {len(cons)}\n")
    f.write("LEV " + " ".join(map(str, lev)) + "\n")
    qn = I["qn"]
    if all((ym >> qn) == 0 for c in cons if c["t"] == 0 for ym in c["Y"]): f.write(f"NAT {qn}\n")   # first-stage constraints see the natural part only
    else: print("WARNING: a first-stage constraint depends on the non-natural coordinates; no NAT line written")
    for i in range(kp):
        for j in range(kp): f.write(f"E {i} {j} {EC[i][j][2]:x}\n")
    for c in cons:
        f.write(f"C {c['t']} {c['m']} {c['l0']:x} {c['good']:x} " + " ".join(f"{y:x}" for y in c["Y"]) + " " + " ".join(f"{g:x}" for g in c["G"]) + "\n")
json.dump({"prep": prep, "basis": basis, "nv": I["nv"], "r1": r1, "n2": n2, "x0": f"{I['x0']:x}", "ey": [f"{e:x}" for e in I["ey"]],
           "du": [f"{d:x}" for d in I["du"]], "first_exact": I["first_exact"]}, open(out + ".json", "w"))
print("wrote", out, "levels", lev)
