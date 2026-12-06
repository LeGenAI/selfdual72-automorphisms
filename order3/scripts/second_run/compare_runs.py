#!/usr/bin/env python3
"""Compare the two complete order-3 runs class by class over the conjugate pairs.

usage: compare_runs.py FIRST_RUN_DIR PAIRING_DIR SECOND_RUN_DIR [SECOND_RUN_DIR ...]

FIRST_RUN_DIR/out/*.txt : golay_extend --brief lines (field 1 class index, field 8 N_ab, field 9 N_abc; HIT lines skipped)
PAIRING_DIR/partner.u32 : partner (Frobenius conjugate) of every class index; reps.u32, reps_other.u32
SECOND_RUN_DIR/out/*.txt: order3_check lines "index N_ab N_abc" (class indices from reps_other.u32)

A class and its conjugate have the same supports, so (N_ab, N_abc) must agree for every class of the second run and
its partner in the first run. For the self-conjugate classes this compares the two programs on the same class.
"""
import sys, glob
import numpy as np

first, pairing, seconds = sys.argv[1], sys.argv[2], sys.argv[3:]
partner = np.fromfile(pairing + '/partner.u32', '<u4')
reps = np.fromfile(pairing + '/reps.u32', '<u4')
N = len(partner)
ab1 = np.full(N, -1, np.int64); abc1 = np.full(N, -1, np.int64)
for f in sorted(glob.glob(first + '/out/*.txt')):
    d = np.loadtxt(f, usecols=(0, 7, 8), comments='HIT', dtype=np.int64, ndmin=2)
    ab1[d[:, 0]] = d[:, 1]; abc1[d[:, 0]] = d[:, 2]
n1 = int((ab1 >= 0).sum())
rows = []
for sd in seconds:
    for f in sorted(glob.glob(sd + '/out/*.txt')):
        rows.append(np.loadtxt(f, dtype=np.int64, ndmin=2))
d2 = np.concatenate(rows) if rows else np.zeros((0, 3), np.int64)
idx, ab2, abc2 = d2[:, 0], d2[:, 1], d2[:, 2]
p = partner[idx].astype(np.int64)
missing_first = int((ab1[p] < 0).sum())
mism = np.nonzero((ab1[p] != ab2) | (abc1[p] != abc2))[0]
selfc = idx == p
print(f'first run: {n1} classes with results (expected {len(reps)})')
print(f'second run: {len(idx)} lines, {len(np.unique(idx))} distinct classes')
print(f'pairs compared: {len(idx)}, partner without first-run result: {missing_first}')
print(f'self-conjugate classes compared directly: {int(selfc.sum())}')
print(f'mismatches: {len(mism)}')
for j in mism[:20]:
    print('  MISMATCH', int(idx[j]), 'partner', int(p[j]), 'first', int(ab1[p[j]]), int(abc1[p[j]]), 'second', int(ab2[j]), int(abc2[j]))
nz = np.nonzero((ab2 != 0) | (abc2 != 0))[0]
print('nonzero lines in second run:', [(int(idx[j]), int(ab2[j]), int(abc2[j])) for j in nz[:10]])
print('agree =', len(mism) == 0 and missing_first == 0)
