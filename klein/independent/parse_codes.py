"""Parse the Harada-Munemasa file 36-d8.magma as plain text (never executed).

Usage:  python3 -I parse_codes.py <path to 36-d8.magma> <out.json>

Checks for every code: 18 independent rows of length 36, self-orthogonal,
minimum weight 8; records the weight distribution (by listing all 2^18 words).
"""
import json
import re
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf2 import rank, dot, span_list, wt  # noqa: E402


def parse(text):
    blocks = re.findall(r"LinearCode<GF\(2\),\s*36\s*\|(.*?)>", text, flags=re.S)
    codes = []
    for b in blocks:
        rows = re.findall(r"\[([01,\s]*)\]", b)
        mat = []
        for r in rows:
            entries = [int(t) for t in r.replace("\n", "").split(",") if t.strip() != ""]
            if len(entries) != 36:
                raise ValueError("row of wrong length %d" % len(entries))
            mat.append(entries)
        codes.append(mat)
    return codes


def main():
    src, out = sys.argv[1], sys.argv[2]
    with open(src) as fh:
        text = fh.read()
    codes = parse(text)
    print("parsed", len(codes), "codes")
    result = []
    for idx, mat in enumerate(codes):
        vecs = []
        for row in mat:
            v = 0
            for i, b in enumerate(row):
                if b:
                    v |= 1 << i
            vecs.append(v)
        assert len(vecs) == 18, len(vecs)
        assert rank(vecs) == 18
        for a in vecs:
            for b in vecs:
                assert dot(a, b) == 0
        words = span_list(vecs)
        dist = [0] * 37
        for w in words:
            dist[wt(w)] += 1
        dmin = min(i for i in range(1, 37) if dist[i])
        assert dmin == 8, (idx, dmin)
        assert dist[36] == 1
        result.append({"index": idx + 1, "rows": vecs, "weight_distribution": dist})
        print("code %2d: A8=%d A10=%d A12=%d" % (idx + 1, dist[8], dist[10], dist[12]))
    with open(out, "w") as fh:
        json.dump(result, fh)


if __name__ == "__main__":
    main()
