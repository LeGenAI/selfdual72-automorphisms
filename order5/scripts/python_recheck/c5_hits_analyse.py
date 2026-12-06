"""Analyse forced residual hits of the C5 chain engine (JSON lines with 21 generator rows as 14-hex-digit strings).
Checks: weight distribution = FORCED, self-orthogonal, doubly even, contains 1, invariant under the block rotation sigma;
computes k_hist, J, |G14|, edges, omega (frame_bfs) and the nauty canonical form (56 coordinates | weight-16 words).
usage: c5_hits_analyse.py HITS.jsonl OUT.json [--no-census]"""
import sys, json, hashlib, re, subprocess, time, collections
import numpy as np
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import frame_bfs as F

N = 56


def sigma(w):
    """rotate every block of 5 by one position (x -> x*X in F_2[C_5]); point fixed."""
    r = w & (1 << 55)
    for b in range(11):
        blk = (w >> (5 * b)) & 31
        blk = ((blk << 1) | (blk >> 4)) & 31
        r |= blk << (5 * b)
    return r


def canon(rows, cw):
    w = F.popcnt(cw)
    mins = sorted(int(x) for x in cw[w == 16])
    nv = N + len(mins)
    adj = [[] for _ in range(nv)]
    for t, m in enumerate(mins):
        for j in range(N):
            if (m >> j) & 1:
                adj[N + t].append(j)
    body = ";\n".join(" ".join(map(str, a)) for a in adj) + ".\n"
    inp = f"n={nv} g\n{body}f=[0:{N-1}|{N}:{nv-1}] c x b\nq\n"
    out = subprocess.run(["dreadnaut"], input=inp, capture_output=True, text=True).stdout
    grp = re.search(r"grpsize=([0-9.e+]+)", out)
    lines = [l.strip() for l in out.splitlines() if re.match(r"^\s*\d+\s*:", l)]
    return hashlib.sha256("\n".join(lines).encode()).hexdigest()[:16], (grp.group(1) if grp else "?")


def fano_planes():
    """the 30 Fano planes on points 0..6 in the engine's order (sorted unique images of the standard plane)."""
    import itertools
    std = [(0, 1, 2), (0, 3, 4), (0, 5, 6), (1, 3, 5), (1, 4, 6), (2, 3, 6), (2, 4, 5)]
    planes = set()
    for perm in itertools.permutations(range(7)):
        planes.add(tuple(sorted(tuple(sorted(perm[i] for i in line)) for line in std)))
    planes = sorted(planes)
    assert len(planes) == 30
    return planes


FANO = fano_planes()


def rref2(rows):
    piv = {}
    for v in rows:
        while v:
            h = v.bit_length() - 1
            if h in piv:
                v ^= piv[h]
            else:
                piv[h] = v
                break
    return [piv[h] for h in sorted(piv, reverse=True)]


class _C5Field:
    """F_16 = F_2[x]/(x^4+x^3+x^2+x+1) multiplication and the even-weight lift to F_2^5, as in the sampling module
    c5_stratum.py of the original tool set (only these two tables were used from it)."""
    PHI5 = 0b11111

    @staticmethod
    def _pmod(p, m=0b11111):
        dm = m.bit_length() - 1
        while p and p.bit_length() - 1 >= dm:
            p ^= m << (p.bit_length() - 1 - dm)
        return p

    @staticmethod
    def _pmul(a, b):
        r = 0
        while b:
            if b & 1:
                r ^= a
            a <<= 1
            b >>= 1
        return r

    @classmethod
    def fmul(cls, a, b):
        return cls._pmod(cls._pmul(a, b))


_C5Field.LIFT = [a if bin(a).count("1") % 2 == 0 else a ^ _C5Field.PHI5 for a in range(16)]


def gens_from_slim(r):
    """21 generators of D from a slim hit record (L rows as 12-hex-digit strings, F, plane, Q)."""
    C = _C5Field
    blocks = [i for i in range(11) if (r["F"] >> i) & 1]
    fixed = []
    for line in FANO[r["plane"]]:
        bm = 0
        for i in line:
            bm |= 0b11111 << (5 * blocks[i])
        fixed.append(bm | (1 << 55))
    qm = 0
    for i in range(11):
        if (r["Q"] >> i) & 1:
            qm |= 0b11111 << (5 * i)
    fixed.append(qm)
    gens = rref2(fixed)
    assert len(gens) == 5
    for s in r["L"]:
        row = [int(s[::-1][i], 16) for i in range(11)]
        for sc in (1, 2, 4, 8):
            w = 0
            for i, a in enumerate(row):
                w |= C.LIFT[C.fmul(sc, a)] << (5 * i)
            gens.append(w)
    return gens


def main():
    path, outp = sys.argv[1], sys.argv[2]
    census = "--no-census" not in sys.argv
    recs = [json.loads(l) for l in open(path) if l.strip()]
    print("records:", len(recs), "forced:", sum(r.get("forced", True) for r in recs))
    out = []
    classes = collections.OrderedDict()
    seenL = set()
    for i, r in enumerate(recs):
        rows = [int(g, 16) for g in r["gens"]] if "gens" in r else gens_from_slim(r)
        if "gens" in r:
            alt = gens_from_slim(r)
            assert F.rank_bits(rows + alt) == 21 == F.rank_bits(alt), "slim reconstruction differs from engine generators"
        assert len(rows) == 21
        t0 = time.time()
        dist, cw = F.weight_dist(rows)
        exact = bool(np.array_equal(dist, F.FORCED))
        so = all(F.wt(a & b) % 2 == 0 for a in rows for b in rows)
        de = all(F.wt(a) % 4 == 0 for a in rows)
        cwset = set(int(x) for x in cw)
        has1 = ((1 << 56) - 1) in cwset
        sig = all(sigma(a) in cwset for a in rows)
        kh, J = F.shadow_stats(rows, cw)
        key, aut = canon(rows, cw)
        rec = {"index": i, "class3": r["class"], "L": r["L"], "F": r["F"], "plane": r["plane"], "Q": r["Q"],
               "exact": exact, "self_orth": so, "doubly_even": de, "has_one": has1, "sigma_invariant": sig,
               "k_hist": kh, "J": J, "canon": key, "aut": aut, "L_new": tuple(r["L"]) not in seenL}
        seenL.add(tuple(r["L"]))
        if census and key not in classes:
            g, e, om = F.g14_census(rows)
            rec.update(G14=g, edges=e, omega=om)
        if key not in classes:
            classes[key] = rec
        print(f"#{i}: exact={exact} so={so} de={de} one={has1} sigma={sig} k_hist={kh} J={J} canon={key} aut={aut} "
              f"{'G14=%d edges=%d omega=%d' % (rec['G14'], rec['edges'], rec['omega']) if 'G14' in rec else ''} ({time.time()-t0:.1f}s)", flush=True)
        out.append(rec)
    print("distinct L:", len(seenL), "nauty classes:", len(classes))
    for k, c in classes.items():
        print(f"  class {k}: aut={c['aut']} k_hist={c['k_hist']} J={c['J']}", "G14=%s edges=%s omega=%s" % (c.get('G14'), c.get('edges'), c.get('omega')))
    json.dump({"records": out, "classes": list(classes.values())}, open(outp, "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
