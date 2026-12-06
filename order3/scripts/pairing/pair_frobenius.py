#!/usr/bin/env python3
"""Pair every class of classes.bin with its Frobenius conjugate.

Input: classes.bin (93-byte records, key[16] first) and the files conj_*.bin written by mode h24conj of
hucensus_conj (records: index u32 LE, canonical key[16] of the conjugate code).
A code and its conjugate have the same supports, so the order-3 search needs one of the two.
Output: partner.u32 (index of the conjugate class), reps.u32 (the classes i with i <= partner[i]), summary.json.
Checks: every class occurs once; every conjugate key is the key of a class (all 16 bytes compared);
partner is an involution; partners have the same group order.
"""
import sys, glob, json
import numpy as np

classes, conjdir, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
rec = np.memmap(classes, dtype=np.uint8, mode='r')
N = rec.size // 93
assert rec.size == N * 93
rec = rec.reshape(N, 93)
keys = np.ascontiguousarray(rec[:, :16])
aut = np.ascontiguousarray(rec[:, 16:20]).view('<u4').ravel()
hi = np.ascontiguousarray(keys[:, :8]).view('>u8').ravel()
order = np.argsort(hi, kind='stable')
his = hi[order]
assert (his[1:] != his[:-1]).all(), "first 8 key bytes are not distinct"

dt = np.dtype([('i', '<u4'), ('k', 'u1', (16,))])
conj = np.concatenate([np.fromfile(f, dtype=dt) for f in sorted(glob.glob(conjdir + '/conj_*.bin'))])
assert conj.size == N, (conj.size, N)
ci = conj['i'].astype(np.int64)
assert (np.sort(ci) == np.arange(N)).all(), "not every class occurs exactly once"
ck = np.empty((N, 16), dtype=np.uint8)
ck[ci] = conj['k']
chi = np.ascontiguousarray(ck[:, :8]).view('>u8').ravel()
pos = np.searchsorted(his, chi)
assert (pos < N).all()
partner = order[pos]
assert (keys[partner] == ck).all(), "a conjugate key is not the key of a class"
assert (partner[partner] == np.arange(N)).all(), "partner is not an involution"
assert (aut[partner] == aut).all(), "partners with different group orders"
selfc = int((partner == np.arange(N)).sum())
reps = np.nonzero(np.arange(N) <= partner)[0].astype('<u4')
partner.astype('<u4').tofile(outdir + '/partner.u32')
reps.tofile(outdir + '/reps.u32')
summary = {'classes': int(N), 'self_conjugate': selfc, 'pairs': int((N - selfc) // 2), 'representatives': int(reps.size)}
assert reps.size == selfc + (N - selfc) // 2
json.dump(summary, open(outdir + '/summary.json', 'w'), indent=1)
print(summary)
