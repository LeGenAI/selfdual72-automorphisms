"""Checks of the length-48 control of the row engine (paper, Section 4.4, second item).

Usage: python3 -I q48_check.py PREP TAB.json GRP.json RANGE.out NAT.out TRUTH.json

  PREP       condition file written by src/control_q48.py (minimum weight 12 in place of 16), with its .json sidecar
  TAB.json   sidecar of the engine table (src/row_export.py): affine map from the engine coordinates (y, u) to forms
  GRP.json   sidecar of the group file (src/row_group.py): the symmetry group acting on forms
  RANGE.out  engine output over every first-stage assignment, without symmetry   (c22_row TAB range 0 2^r1)
  NAT.out    engine output with the orbit reduction                               (ROW_GROUP=GRP c22_row TAB nat 0 2^q)
  TRUTH.json the form of q48 itself (written by src/control_q48.py)

Prints the numbers of forms of both runs, whether the images of the forms of the reduced run under the group are exactly
the forms of the full run, whether the form of q48 is among them, and, for every form, the parameters of the code
C(beta) of length 48 rebuilt from the code of length 24 and the form alone (all 2^24 codewords listed; src/rebuild.py).
The last line is "q48 control: PASS" or "q48 control: FAIL".
"""
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))
from rebuild import code_from_solution, check  # noqa: E402


def forms(path, J):
    x0 = int(J["x0"], 16)
    ey = [int(h, 16) for h in J["ey"]]
    du = [int(h, 16) for h in J["du"]]
    out = set()
    for line in open(path):
        if line.startswith("SOLUTION"):
            p = line.split()
            y, u = int(p[2], 16), int(p[4], 16)
            x = x0
            for i in range(J["r1"]):
                if y >> i & 1:
                    x ^= ey[i]
            for k in range(J["n2"]):
                if u >> k & 1:
                    x ^= du[k]
            out.add(x)
    return out


def main():
    prep, tabj, grpj, rangeout, natout, truthj = sys.argv[1:7]
    side = json.load(open(prep + ".json"))
    J = json.load(open(tabj))
    G = json.load(open(grpj))
    full = forms(rangeout, J)
    reps = forms(natout, J)
    els = [([int(c, 16) for c in cols], int(tr, 16)) for cols, tr in G["elements"]]

    def app(cols, x):
        o, t = 0, 0
        while x:
            if x & 1:
                o ^= cols[t]
            x >>= 1
            t += 1
        return o

    images = {app(cols, x) ^ tr for x in reps for cols, tr in els}
    xt = json.load(open(truthj))["x_true"]
    truth = sum(b << i for i, b in enumerate(xt))
    print(f"forms without symmetry: {len(full)}; with the orbit reduction: {len(reps)} (group of order {len(els)})")
    print(f"images of the {len(reps)} forms under the group: {len(images)}, equal to the forms without symmetry: {images == full}")
    print(f"the form of q48 is among them: {truth in full}")
    nv = len(side["B"])
    res = {}
    for x in sorted(full):
        r = check(code_from_solution(side, [(x >> t) & 1 for t in range(nv)]), 2 * side["n"], 12)
        res[r] = res.get(r, 0) + 1
    print(f"codes rebuilt from the forms, (dimension, self-orthogonal, doubly even, minimum weight): {res}")
    ok = (len(full) == 192 and len(reps) == 96 and images == full and truth in full
          and res == {(24, True, True, 12): 192})
    print("q48 control:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
