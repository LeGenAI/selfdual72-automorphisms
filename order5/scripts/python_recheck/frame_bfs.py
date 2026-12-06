#!/usr/bin/env python3
"""Fiber BFS around a forced [56,21,16] residual with an order-7 automorphism.

Frame representation: G = [I_21 | P], P a
3x5 array of 7x7 circulants encoded by three 35-bit vectors v_0, v_1, v_2 over
R = F_2[x]/(x^7-1).  Self-orthogonality is herm(v_a, v_b) = 0 (a != b) and
herm(v_a, v_a) = 1; doubly-evenness is wt(v_a) = 3 mod 4; 1_56 in D is a block
parity condition.  A single-slot fiber = all 2^21 Hermitian-nullspace vectors for
one slot given the other two (exhaustive).  Every survivor of the side conditions
is enumerated exactly (2^21 words); forced-enumerator hits are scored by

  shadow k-statistics  (k(w) = 21 - rank(columns of D on supp w) over the 5082
                        minimum words w; n7, n8 = numbers with k = 7, 8)
  parent gates         (|G14|, XOR edges, clique number) from the 5+5 census

and expanded breadth-first.  Two lanes: "k" ranks by (n8, n7, |G14|, edges),
"g" ranks by (|G14|, edges, omega, n8).  Nothing here constructs a parent; a hit
with |G14| >= 120 and a 15-clique would be the only result that matters.

usage: frame_bfs.py --start D12.json --lane k --beam 4 --depth 3 --out DIR [--slots 0,1,2]
       (start = 21x56 systematic matrix JSON or {"frame": [v0,v1,v2]})
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
import sys
import time
from collections import Counter
from multiprocessing import Pool

import numpy as np

B, NBLK, NBITS = 7, 5, 35
N, K = 56, 21
FORCED = np.zeros(57, dtype=np.int64)
for _w, _c in {0: 1, 16: 5082, 20: 91168, 24: 507045, 28: 890560, 32: 507045,
               36: 91168, 40: 5082, 56: 1}.items():
    FORCED[_w] = _c
POP8 = np.array([bin(i).count("1") for i in range(256)], dtype=np.uint8)


def popcnt(a):
    a = np.ascontiguousarray(a, dtype=np.uint64)
    return POP8[a.view(np.uint8)].reshape(a.shape[0], 8).sum(axis=1, dtype=np.int64)


def wt(x):
    return bin(x).count("1")


# ------------------------------------------------------------ R = F2[x]/(x^7-1)
def poly_mul(a, b):
    r = 0
    for i in range(B):
        if a >> i & 1:
            r ^= b << i
    return (r & 0x7F) ^ (r >> B)


def poly_recip(p):
    r = p & 1
    for k in range(1, B):
        if p >> k & 1:
            r |= 1 << (B - k)
    return r


def get_poly(v, l):
    return (v >> (B * l)) & 0x7F


def herm(u, v):
    s = 0
    for l in range(NBLK):
        s ^= poly_mul(get_poly(u, l), poly_recip(get_poly(v, l)))
    return s


def check_masks(w):
    masks = [0] * B
    for pos in range(NBITS):
        d = herm(1 << pos, w)
        for j in range(B):
            if d >> j & 1:
                masks[j] |= 1 << pos
    return masks


def nullspace(masks):
    rows = [[(m >> j) & 1 for j in range(NBITS)] for m in masks]
    h, piv = 0, []
    for col in range(NBITS):
        p = next((i for i in range(h, len(rows)) if rows[i][col]), None)
        if p is None:
            continue
        rows[h], rows[p] = rows[p], rows[h]
        for i in range(len(rows)):
            if i != h and rows[i][col]:
                rows[i] = [x ^ y for x, y in zip(rows[i], rows[h])]
        piv.append(col)
        h += 1
    basis = []
    for f in [c for c in range(NBITS) if c not in piv]:
        v = 1 << f
        for r, c in enumerate(piv):
            if rows[r][f]:
                v |= 1 << c
        basis.append(v)
    return basis


def frame_rows(vs):
    """21 generator rows as 56-bit ints, bit j = coordinate j (systematic [I|P])."""
    rows = []
    for a in range(3):
        for i in range(B):
            r = 1 << (7 * a + i)
            for l in range(NBLK):
                p = get_poly(vs[a], l)
                p = ((p << i) | (p >> (B - i))) & 0x7F if i else p
                r |= p << (21 + B * l)
            rows.append(r)
    return rows


def frame_ok(vs):
    if any(herm(v, v) != 1 or wt(v) % 4 != 3 for v in vs):
        return False
    if any(herm(vs[a], vs[b]) for a in range(3) for b in range(a + 1, 3)):
        return False
    return all(sum(wt(get_poly(v, l)) for v in vs) % 2 == 1 for l in range(NBLK))


def frame_from_matrix(m):
    m = np.asarray(m, dtype=np.uint8)
    assert m.shape == (K, N) and np.array_equal(m[:, :K], np.eye(K, dtype=np.uint8))
    vs = []
    for a in range(3):
        v = 0
        for l in range(NBLK):
            v |= int(sum(int(m[7 * a, 21 + B * l + j]) << j for j in range(B))) << (B * l)
        vs.append(v)
    rows = frame_rows(vs)
    mrows = [int(sum(int(b) << j for j, b in enumerate(r))) for r in m]
    assert rows == mrows, "matrix is not in the 3x5 circulant frame form"
    assert frame_ok(tuple(vs))
    return tuple(vs)


# ---------------------------------------------------------------- evaluation
def weight_dist(rows):
    ra = np.array(rows, dtype=np.uint64)
    cw = np.zeros(1 << K, dtype=np.uint64)
    for i in range(K):
        h = 1 << i
        cw[h:2 * h] = cw[:h] ^ ra[i]
    return np.bincount(popcnt(cw), minlength=N + 1), cw


def rank_bits(cols):
    piv, r = {}, 0
    for v in cols:
        while v:
            h = v.bit_length() - 1
            if h in piv:
                v ^= piv[h]
            else:
                piv[h] = v
                r += 1
                break
    return r


def shadow_stats(rows, cw):
    w = popcnt(cw)
    mins = cw[w == 16]
    cols = [sum(((rows[i] >> j) & 1) << i for i in range(K)) for j in range(N)]
    kh = Counter()
    for m in mins.tolist():
        kh[K - rank_bits([cols[j] for j in range(N) if (m >> j) & 1])] += 1
    # J = ordered disjoint pairs of minimum words
    J = 0
    mu = mins.astype(np.uint64)
    for s in range(0, len(mu), 512):
        blk = mu[s:s + 512]
        J += int(((blk[:, None] & mu[None, :]) == 0).sum())
    return {int(k): int(v) for k, v in sorted(kh.items())}, J


_COMBOS = None


def combos5():
    global _COMBOS
    if _COMBOS is None:
        _COMBOS = np.array(list(itertools.combinations(range(N), 5)), dtype=np.int64)
    return _COMBOS


def perp_basis(rows):
    cols = [sum(((rows[i] >> j) & 1) << i for i in range(K)) for j in range(N)]
    piv, null = {}, []
    for j in range(N):
        img, combo = cols[j], 1 << j
        while img:
            h = img.bit_length() - 1
            if h in piv:
                img ^= piv[h][0]
                combo ^= piv[h][1]
            else:
                piv[h] = (img, combo)
                break
        if not img:
            null.append(combo)
    return null


def echelon(vs):
    piv = {}
    for v in vs:
        while v:
            h = v.bit_length() - 1
            if h in piv:
                v ^= piv[h]
            else:
                piv[h] = v
                break
    return piv


def g14_census(rows):
    """|G14|, edges, clique number via the complete 5+5 syndrome census."""
    piv = dict(echelon(rows))
    Y = []
    for v in perp_basis(rows):
        w = v
        while w:
            h = w.bit_length() - 1
            if h in piv:
                w ^= piv[h]
            else:
                piv[h] = w
                Y.append(v)
                break
    assert len(Y) == 14
    lam = np.array([sum(((Y[k] >> j) & 1) << k for k in range(14)) for j in range(N)], dtype=np.int64)
    syn_col = np.array([sum(((rows[i] >> j) & 1) << i for i in range(K)) for j in range(N)], dtype=np.int64)
    # q on labels: label of sum_{k in c} Y_k is Gram*c; build q by enumerating classes
    qlab = np.zeros(1 << 14, dtype=np.int8)
    reps = np.zeros(1 << 14, dtype=np.uint64)
    labs = np.zeros(1 << 14, dtype=np.int64)
    for i in range(14):
        h = 1 << i
        reps[h:2 * h] = reps[:h] ^ np.uint64(Y[i])
        L = 0
        for j in range(N):
            if (Y[i] >> j) & 1:
                L ^= int(lam[j])
        labs[h:2 * h] = labs[:h] ^ L
    qlab[labs] = ((popcnt(reps) // 2) & 1).astype(np.int8)
    C = combos5()
    syn = np.bitwise_xor.reduce(syn_col[C], axis=1)
    lab = np.bitwise_xor.reduce(lam[C], axis=1)
    mask = np.bitwise_or.reduce(np.int64(1) << C, axis=1).astype(np.uint64)
    order = np.argsort(syn, kind="stable")
    syn, lab, mask = syn[order], lab[order], mask[order]
    hit = []
    npairs = 0
    k = 1
    while True:
        same = syn[:-k] == syn[k:]
        if not same.any():
            break
        idx = np.flatnonzero(same)
        disj = (mask[idx] & mask[idx + k]) == 0
        idx = idx[disj]
        npairs += len(idx)
        hit.append(lab[idx] ^ lab[idx + k])
        k += 1
    hit = np.unique(np.concatenate(hit)) if hit else np.zeros(0, dtype=np.int64)
    assert npairs == 126 * 34496, npairs
    q1 = np.flatnonzero(qlab == 1)
    g14 = np.setdiff1d(q1, hit)
    gs = set(g14.tolist())
    edges = [(a, b) for a, b in itertools.combinations(g14.tolist(), 2) if a ^ b in gs]
    omega = 1 if len(g14) else 0
    if edges:
        adj = {v: set() for v in gs}
        for a, b in edges:
            adj[a].add(b)
            adj[b].add(a)

        def expand(r, cand, best):
            if not cand:
                return max(best, r)
            if r + len(cand) <= best:
                return best
            cand = set(cand)
            while cand:
                v = cand.pop()
                best = expand(r + 1, cand & adj[v], best)
                if r + len(cand) <= best:
                    break
            return best
        omega = expand(0, set(gs), 0)
    return int(len(g14)), len(edges), int(omega)


def evaluate(vs, want_census=True):
    rows = frame_rows(vs)
    dist, cw = weight_dist(rows)
    exact = bool(np.array_equal(dist, FORCED))
    out = {"frame": [int(v) for v in vs], "exact": exact, "d": int(np.nonzero(dist[1:])[0][0] + 1),
           "A16": int(dist[16]), "L1": int(np.abs(dist - FORCED).sum())}
    if exact:
        kh, J = shadow_stats(rows, cw)
        out.update(k_hist=kh, n7=kh.get(7, 0), n8=sum(v for k, v in kh.items() if k >= 8), J=J)
        if want_census:
            g, e, om = g14_census(rows)
            out.update(G14=g, edges=e, omega=om)
    return out


# ------------------------------------------------------------------- fibers
def fiber_survivors(vs, slot):
    """All v in the Hermitian nullspace of the other two slots passing the side
    conditions (herm(v,v)=1, wt=3 mod 4, all-ones block parity), excluding vs[slot]."""
    others = [vs[b] for b in range(3) if b != slot]
    basis = nullspace(check_masks(others[0]) + check_masks(others[1]))
    need = [1 ^ (sum(wt(get_poly(o, l)) for o in others) & 1) for l in range(NBLK)]
    out = []
    v, n = 0, len(basis)
    for g in range(1, 1 << n):
        v ^= basis[(g & -g).bit_length() - 1]
        if wt(v) % 4 != 3 or herm(v, v) != 1:
            continue
        if any(wt(get_poly(v, l)) & 1 != need[l] for l in range(NBLK)):
            continue
        if v != vs[slot]:
            out.append(v)
    return out


def _eval_job(args):
    vs, want_census = args
    try:
        return evaluate(tuple(vs), want_census)
    except AssertionError as e:
        return {"frame": [int(v) for v in vs], "exact": False, "error": str(e)}


def scan_fiber(vs, slot, pool, log):
    t0 = time.time()
    surv = fiber_survivors(vs, slot)
    cands = [tuple(vs[b] if b != slot else v for b in range(3)) for v in surv]
    log(f"  slot {slot}: {len(surv)} side-condition survivors ({time.time()-t0:.0f}s)")
    hits = []
    for res in pool.imap_unordered(_eval_job, [(c, False) for c in cands], chunksize=16):
        if res.get("exact"):
            hits.append(res)
    log(f"  slot {slot}: {len(hits)} exact hits ({time.time()-t0:.0f}s)")
    return hits


def fingerprint(r):
    return (tuple(sorted(r["k_hist"].items())), r["J"], r.get("G14"), r.get("edges"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", required=True)
    ap.add_argument("--lane", choices=("k", "g"), default="k")
    ap.add_argument("--beam", type=int, default=4)
    ap.add_argument("--depth", type=int, default=3)
    ap.add_argument("--slots", default="0,1,2")
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    logf = open(os.path.join(args.out, "log.txt"), "a")

    def log(m):
        line = f"[{time.strftime('%H:%M:%S')}] {m}"
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    d = json.load(open(args.start))
    vs = tuple(d["frame"]) if isinstance(d, dict) and "frame" in d else frame_from_matrix(d)
    assert frame_ok(vs)
    slots = [int(s) for s in args.slots.split(",")]
    key = ((lambda r: (r["n8"], r["n7"], r["G14"], r["edges"])) if args.lane == "k"
           else (lambda r: (r["G14"], r["edges"], r["omega"], r["n8"])))
    hits_path = os.path.join(args.out, "hits.jsonl")
    seen = set()
    with Pool(args.procs) as pool:
        root = evaluate(vs)
        root.update(depth=0, parent=None, lane=args.lane)
        log(f"start: k_hist={root['k_hist']} G14={root['G14']} edges={root['edges']} omega={root['omega']} J={root['J']}")
        seen.add(fingerprint(root))
        with open(hits_path, "a") as f:
            f.write(json.dumps(root) + "\n")
        frontier = [root]
        for depth in range(1, args.depth + 1):
            new = []
            for node in frontier:
                log(f"depth {depth}: expanding frame {node['frame']} key={key(node)}")
                for slot in slots:
                    for h in scan_fiber(tuple(node["frame"]), slot, pool, log):
                        rows = frame_rows(tuple(h["frame"]))
                        g, e, om = g14_census(rows)
                        h.update(G14=g, edges=e, omega=om, depth=depth, parent=node["frame"],
                                 slot=slot, lane=args.lane)
                        fp = fingerprint(h)
                        if fp in seen:
                            continue
                        seen.add(fp)
                        new.append(h)
                        with open(hits_path, "a") as f:
                            f.write(json.dumps(h) + "\n")
                        flag = " <-- COUNT GATE" if g >= 120 else ""
                        flag += " <-- 15-CLIQUE" if om >= 15 else ""
                        log(f"    hit: k_hist={h['k_hist']} G14={g} edges={e} omega={om} J={h['J']}{flag}")
            if not new:
                log("no new classes; stopping")
                break
            new.sort(key=key, reverse=True)
            frontier = new[:args.beam]
            log(f"depth {depth}: {len(new)} new classes; beam -> {[key(r) for r in frontier]}")
    log("done")


if __name__ == "__main__":
    main()
