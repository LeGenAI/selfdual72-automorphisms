import json, sys, os
CODES, AUT = sys.argv[1], sys.argv[2]   # usage: aut41_check.py CODES.json AUT41.json
sys.argv = ["x", CODES]
HERE = os.path.dirname(os.path.abspath(__file__))
import importlib.util
spec = importlib.util.spec_from_file_location("a", os.path.join(HERE, "aut41.py"))
src = open(os.path.join(HERE, "aut41.py")).read().split("res = []")[0]
ns = {}
exec(src, ns)
from sympy.combinatorics import Permutation, PermutationGroup
aut = {r["index"]: r for r in json.load(open(AUT))}
bad = 0
for c in ns["codes"]:
    W = ns["span_words"](c["rows_systematic"])
    words = [w for w in W if 0 < bin(w).count("1") <= 10]
    gens, gs = ns["nauty_gens"](words)
    G = PermutationGroup([Permutation(g) for g in gens])
    o2 = G.order()
    nfpf = sum(1 for g in G.generate() if g.order() == 2 and all(g(i) != i for i in range(36)))
    r = aut[c["index"]]
    s = sum(i["class_size"] for i in r["fpf_involution_classes"])
    ok = (o2 == r["aut_order"]) and (nfpf == s)
    bad += not ok
    if not ok:
        print("MISMATCH", c["index"], o2, r["aut_order"], nfpf, s)
print("checked 41 codes, mismatches:", bad)
tot = sum(len(r["fpf_involution_classes"]) for r in aut.values())
free = sum(1 for r in aut.values() for i in r["fpf_involution_classes"] if i["fixed_dim"] == 9)
print("fpf involution classes total", tot, "free", free, "fixed dims", sorted({i['fixed_dim'] for r in aut.values() for i in r['fpf_involution_classes']}))
