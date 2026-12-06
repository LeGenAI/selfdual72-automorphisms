"""Parse Munemasa's 36-d8.magma (41 self-dual [36,18,8] codes), verify them, and write systematic generators.

Each code: rows as ints with coordinate j at bit j.  If the first 18 columns are not an information set, the columns
are permuted (the permutation is recorded); the code is then rowspace [I | M] in the new coordinates.
"""
import json
import re
import sys
from collections import Counter

src, dst = sys.argv[1], sys.argv[2]
text = open(src).read()
blocks = re.findall(r"LinearCode<GF\(2\),(\d+)\|(.*?)>", text, re.S)
out = []
for bi, (n, body) in enumerate(blocks):
    n = int(n); assert n == 36
    rows = []
    for r in re.findall(r"\[([01,\s]*)\]", body):
        bits = [int(t) for t in r.replace("\n", "").split(",") if t.strip() != ""]
        assert len(bits) == 36
        rows.append(sum(b << j for j, b in enumerate(bits)))
    # verify
    W = [0]
    for r in rows:
        W += [w ^ r for w in W]
    assert len(set(W)) == 1 << 18, "rank"
    assert all(bin(a & b).count("1") % 2 == 0 for a in rows for b in rows), "self-orthogonal"
    wd = Counter(bin(w).count("1") for w in W)
    assert min(k for k in wd if k) == 8
    # systematic form with a column permutation if needed
    R = list(rows); piv = []
    for col in range(36):
        p = next((i for i in range(len(piv), 18) if R[i] >> col & 1), None)
        if p is None:
            continue
        R[len(piv)], R[p] = R[p], R[len(piv)]
        for i in range(18):
            if i != len(piv) and R[i] >> col & 1:
                R[i] ^= R[len(piv)]
        piv.append(col)
        if len(piv) == 18:
            break
    perm = piv + [c for c in range(36) if c not in piv]        # new coordinate t <- old column perm[t]
    sysrows = []
    for i in range(18):
        v = 0
        for t, c in enumerate(perm):
            if R[i] >> c & 1:
                v |= 1 << t
        sysrows.append(v)
    assert all(sysrows[i] & ((1 << 18) - 1) == 1 << i for i in range(18))
    out.append({"index": bi + 1, "rows_systematic": sysrows, "perm": perm,
                "A8": wd[8], "A10": wd[10], "A12": wd[12], "A14": wd[14]})
json.dump(out, open(dst, "w"))
print(len(out), "codes verified; A8 values:", sorted(Counter(o["A8"] for o in out).items()))
