"""All doubly-even self-orthogonal [12,5] binary codes containing the all-one word (= maximal totally singular
subspaces of 1^perp/<1>): count, equivalence classes via (weight-4 words per point) profile, and the number of
weight-4 words through each point.  Checks the mass 25245 = prod_{i=2}^{5} (2^i + 1) for O^-(10,2) and
25245 = 12!/|Aut(e8+d4)| + 12!/|Aut(d12)| = 14850 + 10395."""
from itertools import combinations
from collections import Counter
n = 12
ONE = (1 << n) - 1
de = [v for v in range(1, ONE) if bin(v).count('1') % 4 == 0]           # weights 4, 8
def span_add(code, v):
    return code | {c ^ v for c in code}
start = frozenset({0, ONE})
level = {start}
for dim in range(2, 5 + 1):
    nxt = set()
    for code in level:
        for v in de:
            if v in code: continue
            if all(bin(v & c).count('1') % 2 == 0 for c in code):
                nxt.add(frozenset(span_add(set(code), v)))
    print(f"dim {dim}: {len(nxt)} codes"); level = nxt
    if not nxt: break
codes = level
prof = Counter()
for code in codes:
    w4 = [c for c in code if bin(c).count('1') == 4]
    per_point = tuple(sorted(sum((c >> p) & 1 for c in w4) for p in range(n)))
    prof[(len(w4), per_point)] += 1
for k, v in sorted(prof.items()): print("weight-4 words, per-point counts:", k, "codes:", v)
from math import factorial
print("mass check:", len(codes), "=", 5 * 9 * 17 * 33, "=", factorial(12) // (1344 * 24), "+", factorial(12) // (2**6 * factorial(6)))
# no doubly-even self-orthogonal [12,6]
print("dim 6 extensions:", sum(1 for code in codes for v in de if v not in code and all(bin(v & c).count('1') % 2 == 0 for c in code)))
