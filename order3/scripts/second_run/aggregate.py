#!/usr/bin/env python3
"""Totals and completeness check of the second complete order-3 search.

usage: aggregate.py RUNDIR [RUNDIR ...]      (several run directories = several machines)
Every entry of reps_other.u32 (taken from the first RUNDIR) must occur in exactly one finished block line,
or in several lines that agree; reports missing blocks, disagreements and every class with N_ab != 0.
The list contains the class of the Golay code tensored with F4 (index 26923788, checked on 2026-11-19): its
line must be "26923788 40320 0" (the control result). The decisive fields are "n_abc_all_zero" (no extremal
code) and "unexpected" (lines with N_ab != 0 or N_abc != 0 other than that control line).
"""
import glob
import json
import os
import sys

import numpy as np

BS = int(os.environ.get("BS", "2000"))
GOLAY_CONTROL = [26923788, 40320, 0]
reps = np.fromfile(os.path.join(sys.argv[1], "reps_other.u32"), dtype="<u4")
nb = (reps.size + BS - 1) // BS
done = {}
hits, clash = [], []
for d in sys.argv[1:]:
    for f in sorted(glob.glob(os.path.join(d, "out", "*.txt"))):
        b = int(os.path.basename(f)[:-4])
        rows = np.loadtxt(f, dtype=np.int64, ndmin=2)
        want = reps[b * BS:(b + 1) * BS]
        if rows.shape != (want.size, 3) or not np.array_equal(rows[:, 0], want):
            clash.append(f"{f}: indices do not match the list")
            continue
        for r in rows[(rows[:, 1] != 0) | (rows[:, 2] != 0)]:
            hits.append([int(x) for x in r])
        if b in done and not np.array_equal(done[b], rows):
            clash.append(f"{f}: differs from another copy of block {b}")
        done[b] = rows
missing = [b for b in range(nb) if b not in done]
classes = sum(v.shape[0] for v in done.values())
print(json.dumps({"entries": int(reps.size), "blocks": nb, "blocks_done": len(done),
                  "classes_done": int(classes), "missing_blocks": len(missing),
                  "first_missing": missing[:10], "problems": clash[:20],
                  "classes_with_codes": hits[:50], "complete": not missing and not clash,
                  "all_zero": not hits,
                  "golay_control_seen": GOLAY_CONTROL in hits,
                  "n_abc_all_zero": all(h[2] == 0 for h in hits),
                  "unexpected": [h for h in hits if h != GOLAY_CONTROL][:50]}, indent=1))
