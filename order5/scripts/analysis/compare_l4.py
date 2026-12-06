"""Compare the independent level-4 run on the sample classes with the engine's hits and with the census of D."""
import json, itertools, glob, sys
from f16 import rref_key
sample = set(json.load(open('l4sample_classes.json')))
level3 = {}
for l in open('level3.txt'):
    t = l.split(); i = int(t[0])
    if i in sample: level3[i] = [int(x, 16) for x in t[1:]]
# engine Fano-plane order (std::next_permutation over 0..6, planes sorted and made unique)
std = [(0, 1, 2), (0, 3, 4), (0, 5, 6), (1, 3, 5), (1, 4, 6), (2, 3, 6), (2, 4, 5)]
planes = sorted({tuple(sorted(tuple(sorted(p[a] for a in ln)) for ln in std)) for p in itertools.permutations(range(7))})
assert len(planes) == 30
def engine_key(h):
    F, plane, Q = h['F'], h['plane'], h['Q']
    blocks = [i for i in range(11) if (F >> i) & 1]
    lines = frozenset(sum(1 << blocks[a] for a in ln) for ln in planes[plane])
    rows = [int(r, 16) for r in h['L']]
    return (h['class'], rref_key(rows, 11), Q, lines)
eng = set()
for k in range(4):
    for line in open(f'hits_part{k}.jsonl'):
        h = json.loads(line)
        if h['class'] in sample: eng.add(engine_key(h))
ind, ind_lines = set(), []
for f in sorted(glob.glob('l4out_[0-5].txt')):
    for line in open(f):
        t = line.split()
        c = int(t[0]); y = int(t[1], 16); J = int(t[2]); lines = frozenset(int(v) for v in t[3:10])
        key = (c, rref_key(level3[c] + [y], 11), J, lines)
        ind.add(key); ind_lines.append(line)
stats = [l.split() for f in sorted(glob.glob('l4log_[0-5].txt')) for l in open(f) if 'isotropic' in l]
tot = {k: sum(int(s[s.index(k) + 1]) for s in stats) for k in ('isotropic', 'admissible', 'dual_ok', 'arrangements_passing', 'forced')}
print("sample classes run:", len(stats), "of", len(sample), tot)
print("engine forced pairs in sample:", len(eng), " independent forced pairs:", len(ind))
print("engine pairs missing from the independent run:", len(eng - ind))
extra = ind - eng
print("independent pairs not output by the engine (rotation duplicates or non-orderly):", len(extra))
# D census membership of every independent pair
with open('l4ind_gens.txt', 'w') as g:
    for line in ind_lines:
        t = line.split(); g.write(t[0] + ' ' + ' '.join(t[-21:]) + '\n')
