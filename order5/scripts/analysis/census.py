"""Census of the forced residual codes D: classes, |Aut(D)|, and consistency of the graph invariants within a class."""
import json, collections, glob, sys
from f16 import rref_key
keys, auts, tags = [], [], []
for k in range(4):
    for line in open(f'dcanon_part{k}.txt'):
        tag, key, aut, W = line.split()
        assert W == '5082'
        keys.append(key); auts.append(int(aut)); tags.append(int(tag))
hits = []
for k in range(4):
    for line in open(f'hits_part{k}.jsonl'):
        h = json.loads(line); hits.append((h['class'], tuple(h['L']), h['F'], h['plane'], h['Q']))
assert len(hits) == len(keys)
cls_aut = {}
for key, a in zip(keys, auts):
    assert cls_aut.setdefault(key, a) == a
print("hit lines:", len(keys), " inequivalent residual codes D:", len(cls_aut))
print("|Aut(D)| over classes:", dict(sorted(collections.Counter(cls_aut.values()).items())))
# graph invariants per class
agg = json.load(open('../scratch_agg.json'))
gate = {}
for r in agg['per_shard_final']:
    for l in open(f"{r['dir']}/gates_{r['shard']}.jsonl"):
        g = json.loads(l); gate[(g['class'], tuple(g['L']), g['F'], g['plane'], g['Q'])] = (g['G14'], g['edges'], g.get('omega'))
inv = collections.defaultdict(set); covered = set()
for h, key in zip(hits, keys):
    if h in gate:
        inv[key].add(gate[h][:2] + ((gate[h][2],) if gate[h][2] is not None else ()))
        covered.add(key)
print("classes with a gate record:", len(covered), "of", len(cls_aut))
incons = [k for k, s in inv.items() if len({x[:2] for x in s}) > 1 or len({x[2] for x in s if len(x) > 2}) > 1]
print("classes whose records disagree on (|G|, edges, omega):", len(incons))
best = collections.Counter()
mx = max((max(x[0] for x in s), k) for k, s in inv.items())
print("max |G| over classes:", mx[0])
json.dump({k: sorted(s) for k, s in inv.items() if max(x[1] for x in s) >= 90 or max(x[0] for x in s) >= 115}, open('census_extremes.json', 'w'), indent=1)
open('census_keys.txt', 'w').write('\n'.join(sorted(cls_aut)) + '\n')
