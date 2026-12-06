#!/usr/bin/env python3
"""Class list for the second (independent) complete order-3 search.

The first search runs over reps.u32 = the smaller index of every pair of Frobenius-conjugate classes.
The second search runs over the LARGER index of every pair (self-conjugate classes occur in both lists).
Then every one of the 26,924,931 classes is screened directly by at least one of the two programs, and this
coverage statement does not depend on the pairing being right: it only needs the two index lists to cover
0..N-1, which is checked here.  The pairing is used only for the statement that a class screened by one
program is equivalent, up to conjugation, to a class screened by the other.

usage: other_reps.py partner.u32 reps.u32 reps_other.u32
"""
import json
import sys

import numpy as np

partner = np.fromfile(sys.argv[1], dtype="<u4")
reps = np.fromfile(sys.argv[2], dtype="<u4")
n = partner.size
idx = np.arange(n, dtype=np.uint32)
assert partner.max() < n
assert np.array_equal(partner[partner], idx), "partner map is not an involution"
assert np.array_equal(reps, idx[idx <= partner]), "reps.u32 is not the list of smaller indices"
other = idx[idx >= partner]
seen = np.zeros(n, dtype=np.uint8)
seen[reps] += 1
seen[other] += 1
assert seen.min() == 1, "some class is in neither list"
selfconj = int((seen == 2).sum())
assert selfconj == int((partner == idx).sum())
assert other.size == reps.size
other.astype("<u4").tofile(sys.argv[3])
print(json.dumps({"classes": int(n), "representatives_first": int(reps.size),
                  "representatives_second": int(other.size), "in_both_lists": selfconj,
                  "covered_by_union": int((seen >= 1).sum())}))
