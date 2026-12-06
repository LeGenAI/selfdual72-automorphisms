#!/usr/bin/env python3
"""Totals of the complete order-3 search.  usage: aggregate.py RUNDIR
Checks that every representative of reps.u32 occurs exactly once and that no search was aborted."""
import sys, glob, json
import numpy as np
d = sys.argv[1]
reps = np.fromfile(d + '/reps.u32', dtype='<u4')
seen = np.zeros(int(reps.max()) + 1, dtype=np.uint8)
tot = dict(classes=0, four_tetrad_nodes=0, quadruple_tests=0, sextets=0, sextets_kept=0, codes_ab=0, codes_abc=0, aborted=0, seconds=0.0)
hits, blocks = [], sorted(glob.glob(d + '/out/*.txt'))
for f in blocks:
    for line in open(f):
        if line.startswith('HIT'): hits.append(line.strip()[:400]); continue
        t = line.split()
        i = int(t[0]); seen[i] += 1
        tot['classes'] += 1; tot['four_tetrad_nodes'] += int(t[3]); tot['quadruple_tests'] += int(t[4]); tot['sextets'] += int(t[5])
        tot['sextets_kept'] += int(t[6]); tot['codes_ab'] += int(t[7]); tot['codes_abc'] += int(t[8]); tot['aborted'] += int(t[9]); tot['seconds'] += float(t[10])
tot['blocks'] = len(blocks); tot['representatives'] = int(reps.size)
tot['missing'] = int((seen[reps] == 0).sum()); tot['twice'] = int((seen > 1).sum()); tot['not_in_list'] = int(seen.sum() - (seen[reps] > 0).sum() - (seen > 1).sum())
tot['core_hours'] = round(tot['seconds'] / 3600, 1); tot['hit_lines'] = len(hits)
print(json.dumps(tot, indent=1))
for h in hits[:20]: print(h)
