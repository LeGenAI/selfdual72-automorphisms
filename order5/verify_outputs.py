#!/usr/bin/env python3
"""Recompute, from the recorded outputs in data/, every total that Section 3 of the paper states, and check the
sha256 of every data file.  Prints PASS or FAIL per check and exits nonzero on any FAIL.

usage: python3 -I -B verify_outputs.py

Only the Python standard library is used, and only files inside this directory are read.  The two files listed in
LARGE_DATA.md are checked as well if they are present in data/large/.  Run time: about 20 seconds, memory about 1.3 GB.
"""
import ast
import collections
import hashlib
import io
import json
import lzma
import os
import re
import struct
import sys
import tarfile
from math import factorial

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ROOT, "scripts", "analysis"))
from f16 import rref_key  # noqa: E402

D = os.path.join(ROOT, "data")
LEVEL3_SHA256 = "83c001bc9455fdbc21b3e83d75d849756956dba9c680b53ace8ebde29b5f7010"   # data/levels/level3.bin.xz, decompressed
LARGE = {   # name in data/large/ -> (size in bytes, sha256, sha256 of the decompressed text); see LARGE_DATA.md
    "census_keys.txt.gz": (87670448, "194d6a07fc9eff5e7f6e673245ceff7fbac9f7d59e4778e28a4d87ed3f90d76a",
                           "f0093ba67b11a0d224c1fe5b2a86e3158d8c934d53745caa46db9aa096a824be"),
    "census_dcanon_all_hits.txt.gz": (105544883, "1e600c0965d6f30e07a341e210f30ea9c9977e255af1d594149a0604f435410b",
                                      "e556b90908f107226bea6f1765007a5dae8ec48bf3c75abdc189494deaea3aa6"),
}
TABLE2 = {252426: (120, 30, 3, 5), 993860: (120, 45, 3, 5), 1357193: (120, 15, 3, 5), 601817: (115, 495, 10, 55)}
FAILS = []


def report(ok, msg):
    print(("PASS  " if ok else "FAIL  ") + msg, flush=True)
    if not ok:
        FAILS.append(msg)
    return ok


def info(msg):
    print("      " + msg, flush=True)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def path(*p):
    return os.path.join(D, *p)


def pair_key(h):
    """compact key of a forced pair (level-3 class, code over F16 by its 4 rows, arrangement)"""
    return f'{h["class"]}:{"".join(h["L"])}:{h["F"]}:{h["plane"]}:{h["Q"]}'


# ------------------------------------------------------------------------------------------------- checksums
def check_checksums():
    listed = {}
    for line in open(os.path.join(ROOT, "SHA256SUMS")):
        s, p = line.rstrip("\n").split("  ", 1)
        listed[p] = s
    present = set()
    for dp, dn, fn in os.walk(D):
        if os.path.relpath(dp, ROOT).startswith(os.path.join("data", "large")):
            continue
        for f in fn:
            present.add(os.path.relpath(os.path.join(dp, f), ROOT))
    bad = [p for p, s in listed.items() if not os.path.exists(os.path.join(ROOT, p)) or sha256_file(os.path.join(ROOT, p)) != s]
    report(not bad and present == set(listed),
           f"sha256 of the {len(listed)} data files listed in SHA256SUMS ({len(bad)} mismatches; "
           f"unlisted: {sorted(present - set(listed))}; missing: {sorted(set(listed) - present)})")
    for name, (size, s, s_text) in LARGE.items():
        p = path("large", name)
        if os.path.exists(p):
            if os.path.getsize(p) == size and sha256_file(p) == s:
                report(True, f"LARGE_DATA file data/large/{name}: size and sha256")
            else:   # a regenerated file: gzip containers differ, the text must not
                import gzip
                h = hashlib.sha256()
                with gzip.open(p, "rb") as f:
                    for chunk in iter(lambda: f.read(1 << 20), b""):
                        h.update(chunk)
                report(h.hexdigest() == s_text, f"LARGE_DATA file data/large/{name}: sha256 of the decompressed text")
        else:
            info(f"LARGE_DATA file data/large/{name} not present locally: not checked")


# ------------------------------------------------------------------------------------------------- class files
class ClassFile:
    def __init__(self, data):
        assert data[:8] == b"C5CHAIN1"
        self.data = data
        self.count = struct.unpack("<Q", data[8:16])[0]
        assert len(data) == 16 + 56 * self.count

    def nj(self, i):
        return self.data[16 + 56 * i], self.data[16 + 56 * i + 1]

    def rows(self, i):
        n, j = self.nj(i)
        return list(struct.unpack_from("<4Q", self.data, 16 + 56 * i + 8)[:j])

    def hash(self, i):
        return self.data[16 + 56 * i + 40: 16 + 56 * i + 56]


def nz_mask_count(rows, n):
    x = 0
    for r in rows:
        x |= r
    y = (x | x >> 1 | x >> 2 | x >> 3) & int("1" * n, 16)
    return bin(y).count("1")


def check_levels():
    L1 = ClassFile(open(path("levels", "level1.bin"), "rb").read())
    L2 = ClassFile(open(path("levels", "level2_ord.bin"), "rb").read())
    raw = lzma.open(path("levels", "level3.bin.xz")).read()
    report(hashlib.sha256(raw).hexdigest() == LEVEL3_SHA256, "level3.bin (decompressed): sha256")
    L3 = ClassFile(raw)
    ok = L1.count == 7 and all(L1.nj(i) == (8, 1) for i in range(7))
    ok &= L2.count == 934 and all(L2.nj(i) == (9, 2) for i in range(934))
    ok &= L3.count == 2003738
    nj3 = all(L3.data[16 + 56 * i] == 10 and L3.data[17 + 56 * i] == 3 for i in range(L3.count))
    zf = all(nz_mask_count(L3.rows(i), 10) == 10 for i in range(L3.count))
    distinct = all(len({c.hash(i) for i in range(c.count)}) == c.count for c in (L1, L2, L3))
    report(ok and nj3 and zf and distinct,
           f"levels 1-3: {L1.count} [8,1], {L2.count} [9,2] and {L3.count:,} [10,3] classes; level 3 has no zero "
           f"column; keys distinct within each level")
    return L1, L2, L3


# ------------------------------------------------------------------------------------------------- Table 1
def gamma(n):
    return 4 * 5 ** n * factorial(n)


def load_mass(p, cf):
    m = {}
    f = lzma.open(p, "rt") if p.endswith(".xz") else open(p)
    for line in f:
        i, n, j, g, fr, nz, ok = line.split()
        i = int(i)
        assert ok == "1" and i not in m
        m[i] = (int(n), int(j), int(g), int(fr), int(nz))
    assert sorted(m) == list(range(cf.count))
    for i, (n, j, g, fr, nz) in m.items():
        assert (n, j) == cf.nj(i) and nz == nz_mask_count(cf.rows(i), n) and fr in (1, 2, 4)
    return m


def check_table1(L1, L2, L3):
    m1, m2, m3 = load_mass(path("mass", "mass_level1.txt"), L1), load_mass(path("mass", "mass_level2.txt"), L2), \
        load_mass(path("mass", "mass_level3.txt.xz"), L3)
    c1 = {int(a): int(b) for a, b in (l.split() for l in open(path("mass", "children_l1.txt")))}
    c2 = {int(a): int(b) for a, b in (l.split() for l in open(path("mass", "children_l2.txt")))}
    assert sorted(c1) == list(range(7)) and sorted(c2) == list(range(934))

    def orbit(n, g, f):
        q, r = divmod(gamma(n), g * f)
        assert r == 0
        return q
    # level 1: direct count from the norm patterns (n_1, n_w, n_w2)
    direct = 0
    for a in range(9):
        for b in range(9 - a):
            for c in range(9 - a - b):
                k = a + b + c
                if k + min(a, b, c) >= 8 and a % 2 == b % 2 == c % 2:
                    direct += factorial(8) // (factorial(8 - k) * factorial(a) * factorial(b) * factorial(c)) * 5 ** k
    assert direct % 15 == 0
    lhs1 = sum(orbit(8, g, f) for (n, j, g, f, nz) in m1.values())
    num2 = sum(orbit(9, g, f) * nz for (n, j, g, f, nz) in m2.values())
    assert num2 % 9 == 0
    lhs2 = num2 // 9
    rhs2 = sum(orbit(8, g, f) * c1[i] for i, (n, j, g, f, nz) in m1.items())
    lhs3 = sum(orbit(10, g, f) for (n, j, g, f, nz) in m3.values())
    rhs3 = sum(orbit(9, g, f) * c2[i] for i, (n, j, g, f, nz) in m2.items())
    info(f"level 1: {len(m1)} classes, {lhs1:,} labelled codes; direct count {direct // 15:,}")
    info(f"level 2: {len(m2)} classes, {lhs2:,} labelled codes (last column nonzero); from level 1 {rhs2:,}")
    info(f"level 3: {len(m3):,} classes, {lhs3:,} labelled codes; from level 2 {rhs3:,}")
    report(lhs1 == direct // 15 == 68109375 and lhs2 == rhs2 == 259372968750000 and
           lhs3 == rhs3 == 55166577037031250000,
           "Table 1: both counts agree at levels 1-3 (68,109,375; 259,372,968,750,000; 55,166,577,037,031,250,000); "
           "stabiliser files match the class files (n, j, nonzero columns)")


# ------------------------------------------------------------------------------------------------- last level
FINAL_RE = re.compile(r"^final (\d+)/400: classes (\d+), candidates (\d+), isotropic (\d+), admissible (\d+), "
                      r"non-orderly (\d+), dual_ok (\d+), L with some arrangement (\d+), arrangements passing all "
                      r"inequalities (\d+), d16 (\d+), forced (\d+) \((\d+)s\) -> \S+?(?:; rotation-skipped (\d+))?$",
                      re.M)
GATES_RE = re.compile(r"^gates: (\d+) hits processed, (?:(\d+) rotation duplicates skipped, )?(\d+) unparsable", re.M)


def check_last_level(L3):
    logs, gl = {}, {}
    with tarfile.open(path("first_run", "logs.tar.xz")) as tf:
        for m in tf.getmembers():
            t = tf.extractfile(m).read().decode()
            mm = re.match(r"logs/(final|gates)_(\d+)\.log$", m.name)
            assert mm, m.name
            i = int(mm.group(2))
            if mm.group(1) == "final":
                s = FINAL_RE.findall(t)
                assert len(s) == 1 and int(s[0][0]) == i, (m.name, len(s))
                v = s[0]
                logs[i] = dict(classes=int(v[1]), isotropic=int(v[3]), adm=int(v[4]), nonord=int(v[5]),
                               dual=int(v[6]), arr=int(v[8]), d16=int(v[9]), forced=int(v[10]), sec=int(v[11]),
                               rot=v[12] != "", skipped=int(v[12] or 0))
            else:
                s = GATES_RE.findall(t)
                assert len(s) == 1 and s[0][2] == "0", m.name
                gl[i] = dict(records=int(s[0][0]), dups=int(s[0][1] or 0), new=s[0][1] != "")
    machines = {}
    for line in list(open(path("first_run", "shard_machines.tsv")))[1:]:
        s, mach, rr, cl, sec = line.split()
        machines[int(s)] = (mach, rr == "yes", int(cl), int(sec))
    ok = sorted(logs) == sorted(gl) == sorted(machines) == list(range(400))
    per_shard = collections.Counter(i % 400 for i in range(L3.count))
    ok &= all(logs[i]["classes"] == per_shard[i] for i in range(400))
    ok &= all(machines[i][1:] == (logs[i]["rot"], logs[i]["classes"], logs[i]["sec"]) for i in range(400))
    v1 = sorted(i for i in range(400) if not logs[i]["rot"])
    tot = collections.Counter()
    for i, r in logs.items():
        m = 1 if r["rot"] else 5
        for k in ("isotropic", "adm", "dual", "arr", "d16", "forced"):
            assert r[k] % m == 0
        assert (r["adm"] - r["nonord"]) % m == 0 and r["isotropic"] == 16320 * r["classes"]
        tot["classes"] += r["classes"]
        tot["orbit"] += r["isotropic"] // m - r["skipped"]
        tot["adm"] += r["adm"] // m
        tot["orderly"] += (r["adm"] - r["nonord"]) // m
        tot["dual"] += r["dual"] // m
        tot["arr"] += r["arr"] // m
        tot["d16"] += r["d16"] // m
        tot["forced"] += r["forced"] // m
        tot["forced_raw"] += r["forced"]
    want = dict(classes=2003738, orbit=6540200832, adm=4313290671, orderly=382290654, dual=298179393, arr=1487145,
                d16=1487145, forced=610782)
    info(f"shards without the rotation reduction (first engine version, counts divided by 5): {v1}")
    for k, lab in (("classes", "level 3 classes"), ("orbit", "vectors v, one per orbit"), ("adm", "admissible"),
                   ("orderly", "passing the orderly test"), ("dual", "satisfying (N3)"),
                   ("arr", "pairs satisfying (N1)-(N4)"), ("forced", "forced pairs")):
        info(f"{lab:32s} {tot[k]:>16,}")
    ok &= all(tot[k] == v for k, v in want.items())
    report(ok, "last-level table of Section 3.5 recomputed from the 400 shard logs: 2,003,738 / 6,540,200,832 / "
               "4,313,290,671 / 382,290,654 / 298,179,393 / 1,487,145 / 610,782")
    return logs, gl, machines, tot


# ------------------------------------------------------------------------------------------------- hits, census
def check_hits(L3, logs):
    keys, per_shard = [], collections.Counter()
    ok = True
    for line in lzma.open(path("first_run", "hits.jsonl.xz"), "rt"):
        h = json.loads(line)
        c = h["class"]
        per_shard[c % 400] += 1
        rows = L3.rows(c)
        L = [int(x, 16) for x in h["L"]]
        ok &= h["forced"] is True and L[:3] == rows and (L[3] >> 40) == 1 and len(h["L"]) == 4
        keys.append(pair_key(h))
    ok &= all(per_shard[i] == logs[i]["forced"] for i in range(400))
    ok &= len(set(keys)) == len(keys) == 742914
    report(ok, f"first-run hit list: {len(keys):,} lines (610,782 forced pairs; the 22 shards without the rotation "
               f"reduction store all 5 rotations), per-shard counts equal the logs, every pair extends its level-3 class")
    return keys


def load_codes():
    codes = []
    with lzma.open(path("census", "codes.tsv.xz"), "rt") as f:
        head = f.readline().rstrip("\n").split("\t")
        assert head == ["code", "key_sha256_16", "aut", "pairs", "class", "L0", "L1", "L2", "L3", "F", "plane", "Q",
                        "G", "edges", "omega"]
        for line in f:
            t = line.rstrip("\n").split("\t")
            codes.append(dict(code=int(t[0]), sha=t[1], aut=int(t[2]), pairs=int(t[3]),
                              key=f"{t[4]}:{''.join(t[5:9])}:{t[9]}:{t[10]}:{t[11]}",
                              G=int(t[12]), edges=int(t[13]), omega=None if t[14] == "-" else int(t[14])))
    return codes


def check_census(keys):
    codes = load_codes()
    hc = [tuple(map(int, l.split())) for l in lzma.open(path("census", "hit_code_index.txt.xz"), "rt")]
    ok = len(hc) == len(keys) and [c["code"] for c in codes] == list(range(len(codes)))
    ok &= len({c["sha"] for c in codes}) == len(codes)
    first, npairs = {}, collections.Counter()
    for i, (c, a) in enumerate(hc):
        ok &= codes[c]["aut"] == a
        npairs[c] += 1
        first.setdefault(c, i)
    ok &= len(first) == len(codes) and all(npairs[c["code"]] == c["pairs"] for c in codes)
    ok &= all(keys[first[c["code"]]] == c["key"] for c in codes)
    aut = collections.Counter(c["aut"] for c in codes)
    report(ok and len(codes) == 607604 and aut == {5: 607603, 55: 1},
           f"census: the 742,914 hit lines give {len(codes):,} inequivalent codes; |Aut| = 5 for {aut[5]:,} codes and "
           f"55 for {aut[55]} code; representatives and pair counts consistent")
    return codes, hc


def check_large(codes, hc):
    p = path("large", "census_keys.txt.gz")
    if os.path.exists(p):
        import gzip
        ks = [l.rstrip("\n") for l in gzip.open(p, "rt")]
        ok = ks == sorted(ks) and len(ks) == len(set(ks)) == len(codes)
        ok &= all(hashlib.sha256(k.encode()).hexdigest()[:16] == c["sha"] for k, c in zip(ks, codes))
        report(ok, "data/large/census_keys.txt.gz: 607,604 sorted canonical forms; their sha256 prefixes are the "
                   "column key_sha256_16 of codes.tsv")
        p2 = path("large", "census_dcanon_all_hits.txt.gz")
        if os.path.exists(p2):
            index = {k: i for i, k in enumerate(ks)}
            n = len(hc)
            order = [i for k in range(4) for i in range(k, n, 4)]   # the file lists hits[0::4], hits[1::4], ...
            ok, cnt = True, 0
            for line, i in zip(gzip.open(p2, "rt"), order):
                tag, key, a, w = line.split()
                ok &= index.get(key) == hc[i][0] and int(a) == hc[i][1] and w == "5082"
                cnt += 1
            report(ok and cnt == n, "data/large/census_dcanon_all_hits.txt.gz: canonical form of every hit line "
                                    "agrees with hit_code_index.txt.xz")


# ------------------------------------------------------------------------------------------------- graphs
def check_graphs(keys, codes, hc, logs, gl):
    kidx = {k: i for i, k in enumerate(keys)}
    t2keys = {pair_key(json.loads(l)) for l in open(path("graph_checks", "table2_pairs.jsonl"))}
    inv, gate, t2full = {}, {}, {}
    ok = True
    per_shard = collections.Counter()
    no_omega_shards = set()
    for line in lzma.open(path("first_run", "gates.jsonl.xz"), "rt"):
        g = json.loads(line)
        k = pair_key(g)
        i = kidx[k]
        ok &= k not in gate
        gate[k] = (g["G14"], g["edges"], g.get("omega"))
        if k in t2keys:
            t2full[k] = g
        c = hc[i][0]
        per_shard[g["class"] % 400] += 1
        ok &= g["B10_ok"] is True
        if "omega" not in g:
            no_omega_shards.add(g["class"] % 400)
        G, E, W = inv.get(c, (g["G14"], g["edges"], None))
        ok &= (G, E) == (g["G14"], g["edges"])
        if "omega" in g:
            ok &= W is None or W == g["omega"]
            W = g["omega"]
        inv[c] = (G, E, W)
    report(ok, f"gate records: {len(gate):,} pairs, all with B10 = 34496 (126 pairs per vector of weight 10); "
               f"equivalent codes have equal |G|, edges and clique number")
    # per-shard bookkeeping and rotation representatives
    hits_shard = collections.Counter(int(k.split(":", 1)[0]) % 400 for k in keys)
    reps = 0
    ok = True
    for i in range(400):
        ok &= per_shard[i] == gl[i]["records"] and per_shard[i] + gl[i]["dups"] == hits_shard[i]
        if logs[i]["rot"] or gl[i]["dups"]:
            reps += per_shard[i]
        else:
            assert per_shard[i] % 5 == 0
            reps += per_shard[i] // 5
    old = sorted(i for i in range(400) if not gl[i]["new"])
    ok &= reps == 610782 and sorted(no_omega_shards) == old
    report(ok, f"every forced pair has a gate record up to rotation of the last cycle ({reps:,} representatives); "
               f"the clique number is missing only in the {len(old)} shards run by an earlier build of `gates` {old}")
    # per code
    ok = len(inv) == len(codes)
    ok &= all((c["G"], c["edges"], c["omega"]) == inv[c["code"]] for c in codes)
    maxG = max(c["G"] for c in codes)
    big = [c for c in codes if c["edges"] > 90]
    noom = [c for c in codes if c["omega"] is None]
    report(ok, f"codes.tsv graph columns equal the gate records; every code has a record ({len(inv):,})")
    clique = json.load(open(path("graph_checks", "clique_recheck_output.json")))["records"]
    cl = {}
    for r in clique:
        if "omega" in r:
            k = pair_key(dict(r, **{"class": r["class3"]}))
            cl[hc[kidx[k]][0]] = (r["G14"], r["edges"], r["omega"])
    e60 = sorted(c["code"] for c in noom if c["edges"] >= 60)
    # the pairs of the old shards, recomputed on 6 December 2026 with the `gates` of src/ (clique number included)
    re_om, nre, okr = {}, 0, True
    for line in lzma.open(path("first_run", "gates_old_shards_recomputed.jsonl.xz"), "rt"):
        g = json.loads(line)
        k = pair_key(g)
        nre += 1
        okr &= k in gate and gate[k] == (g["G14"], g["edges"], None) and g["B10_ok"] is True
        c = hc[kidx[k]][0]
        okr &= re_om.setdefault(c, g["omega"]) == g["omega"]
        okr &= codes[c]["omega"] is None or codes[c]["omega"] == g["omega"]
    okr &= nre == 18120 and all(c["code"] in re_om for c in noom)
    okr &= all(re_om[c] == cl[c][2] for c in e60)
    report(okr, f"clique numbers of the old shards recomputed with the gates of src/: {nre:,} pairs (one per rotation "
                f"class), same |G| and edges as the first-run records; they cover all {len(noom):,} codes without a "
                f"first-run clique number (largest clique number {max(re_om[c['code']] for c in noom)}) and agree "
                f"with the first-run and Python values where these exist")
    ok = maxG == 120 and len(big) == 1 and (big[0]["G"], big[0]["edges"], big[0]["omega"], big[0]["aut"]) == \
        (115, 495, 10, 55) and big[0]["key"].startswith("601817:")
    ok &= max(c["edges"] for c in codes if c is not big[0]) == 90
    ok &= max(c["edges"] for c in noom) <= 60 and sorted(cl) == e60 and \
        all(cl[c][:2] == (codes[c]["G"], codes[c]["edges"]) and cl[c][2] < 15 for c in e60)
    ok &= okr
    maxw = max(c["omega"] if c["omega"] is not None else re_om[c["code"]] for c in codes)
    ok &= maxw == 10
    info(f"{len(noom):,} codes have no clique number in the first-run records; they have at most 60 edges (a "
         f"15-clique needs 105); the {len(e60)} with 60 edges were also rechecked in Python: clique numbers "
         f"{[cl[c][2] for c in e60]}")
    report(ok, "Section 3.7: |G| <= 120 for every forced pair; at most 90 edges except one code with 495 edges, "
               "clique number 10, |G| = 115 and |Aut| = 55; largest clique number 10, so no 15-clique and never "
               "the 1680 edges of T(16)")
    # Table 2
    t2 = sorted((c["G"], c["edges"], c["omega"], c["aut"], int(c["key"].split(":")[0])) for c in codes
                if c["G"] == 120 or c["edges"] > 90)
    want = sorted(v + (k,) for k, v in TABLE2.items())
    rec = [json.loads(l) for l in open(path("graph_checks", "table2_pairs.jsonl"))]
    ok = t2 == want and all(t2full.get(pair_key(r)) == r for r in rec) and \
        sorted((r["G14"], r["edges"], r["omega"], codes[hc[kidx[pair_key(r)]][0]]["aut"], r["class"]) for r in rec) == want
    report(ok, "Table 2: exactly 4 codes have |G| = 120 or more than 90 edges: (120,30,3,5) (120,45,3,5) "
               "(120,15,3,5) (115,495,10,55); data/graph_checks/table2_pairs.jsonl holds their gate records")
    # census_extremes.json (written by scripts/analysis/census.py)
    ext = json.load(open(path("census", "census_extremes.json")))
    by_sha = {c["sha"]: c for c in codes}
    ok = True
    for key, lst in ext.items():
        c = by_sha.get(hashlib.sha256(key.encode()).hexdigest()[:16])
        ok &= c is not None and all(tuple(x) == (c["G"], c["edges"], c["omega"])[:len(x)] for x in lst)
    sel = {c["sha"] for c in codes if c["edges"] >= 90 or c["G"] >= 115}
    ok &= {hashlib.sha256(k.encode()).hexdigest()[:16] for k in ext} == sel
    report(ok, f"census_extremes.json: the {len(ext)} codes with at least 90 edges or |G| >= 115, values agree")
    return kidx, gate


def check_python_recheck(keys, kidx, codes, hc, gate):
    rr = []
    for i in range(3):
        rr += [(i, r) for r in json.load(open(path("graph_checks", f"python_recheck_{i}.json")))["records"]]
    ok = True
    sel = set()
    with_inv, same_canon = 0, 0
    canon_inv = {}
    for i, r in rr:
        k = pair_key(dict(r, **{"class": r["class3"]}))
        sel.add(k)
        c = hc[kidx[k]][0]
        ok &= all(r[f] is True for f in ("exact", "self_orth", "doubly_even", "has_one", "sigma_invariant"))
        ok &= int(r["aut"]) == codes[c]["aut"]
        if "G14" in r:
            with_inv += 1
            g = gate[k]
            ok &= (r["G14"], r["edges"]) == g[:2] == (codes[c]["G"], codes[c]["edges"])
            ok &= codes[c]["omega"] is None or r["omega"] == codes[c]["omega"]
            canon_inv[(i, r["canon"])] = c
    for i, r in rr:
        if "G14" not in r:
            k = pair_key(dict(r, **{"class": r["class3"]}))
            ok &= canon_inv.get((i, r["canon"])) == hc[kidx[k]][0]
            same_canon += 1
    big = {k for k, g in gate.items() if g[1] >= 60 or g[0] >= 110}
    codes_rr = {hc[kidx[k]][0] for k in sel}
    ok &= len(rr) == len(sel) == 428 and big <= sel and len(sel - big) == 200
    info(f"{len(rr)} pairs = {len(big)} with at least 60 edges or |G| >= 110 + {len(sel - big)} others; "
         f"{len(codes_rr)} distinct codes; |G|, edges and clique number recomputed for {with_inv} pairs, the other "
         f"{same_canon} have the canonical form of a recomputed pair in the same run")
    report(ok, "independent Python recheck (Section 3.6): weight enumerator, double evenness, sigma-invariance, "
               "|Aut|, |G|, edges and clique number agree with the C++ results")
    t2 = json.load(open(path("graph_checks", "python_recheck_table2.json")))["records"]
    ok = sorted((r["class3"], r["G14"], r["edges"], r["omega"], int(r["aut"])) for r in t2) == \
        sorted((k,) + v for k, v in TABLE2.items())
    report(ok, "independent Python recheck of the 4 pairs of Table 2")


# ------------------------------------------------------------------------------------------------- full re-run
def check_full_rerun(L3, keys, tot):
    S = {}
    with tarfile.open(path("full_rerun", "summaries.tar.xz")) as tf:
        for m in tf.getmembers():
            s = json.loads(tf.extractfile(m).read())
            assert m.name == f"summaries/{s['shard']:04d}.summary.json"
            S[s["shard"]] = s
    ok = sorted(S) == list(range(4000))
    cls = collections.Counter(i % 4000 for i in range(L3.count))
    orig = collections.Counter(int(k.split(":", 1)[0]) % 4000 for k in keys)
    t, aut = collections.Counter(), collections.Counter()
    for i, s in S.items():
        st = s["stats"]
        ok &= st["classes"] == cls[i] and s["original_hits"] == orig[i] and s["original_missing"] == 0
        ok &= s["new_keys"] == 0 and s["hits"] == st["forced"] == sum(s["aut"].values()) and st["non_orderly"] == 0
        for k, v in st.items():
            t[k] += v
        for k, v in s["aut"].items():
            aut[k] += v
        t["original_hits"] += s["original_hits"]
        t["original_missing"] += s["original_missing"]
    info(f"vectors v {t['isotropic']:,}; admissible {t['admissible']:,} (first run x 5 = {5 * tot['adm']:,}); "
         f"(N3) {t['dual_ok']:,}; (N1)-(N4) {t['arr_pass']:,}; forced pairs {t['forced']:,}; |Aut| {dict(aut)}")
    ok &= t["classes"] == 2003738 and t["isotropic"] == 32701004160 == 16320 * 2003738
    ok &= t["admissible"] == 21566453355 == 5 * tot["adm"] and t["forced"] == 33528085
    ok &= t["original_hits"] == 742914 and t["original_missing"] == 0 and aut == {"5": 33528030, "55": 55}
    agg = open(path("full_rerun", "aggregate.txt")).read()
    m = re.search(r"totals: (\{.*\})", agg)
    ok &= m is not None and ast.literal_eval(m.group(1)) == {k: t[k] for k in ("classes", "candidates", "isotropic",
                                                                        "admissible", "non_orderly", "dual_ok",
                                                                        "L_some_arr", "arr_pass", "d16", "forced")}
    ok &= "census classes met: 607604 of 607604; keys not in the census (summed over shards): 0" in agg
    ok &= "original hit lines: 742914; missing from the re-run: 0" in agg
    report(ok, "full re-run without orderly test and rotation reduction (Section 3.6): 4000 shard summaries; "
               "32,701,004,160 vectors; admissible = 5 x first run; 33,528,085 forced pairs, no code outside the "
               "census, no first-run pair missing")
    info("the statement that all 607,604 codes occur in the re-run rests on the recorded aggregate.txt; the "
         "per-shard lists of codes met were not kept (see README, limitations)")


# ------------------------------------------------------------------------------------------------- samples
SUMMARY_RE = re.compile(r"final (\d+)/(\d+): classes (\d+), candidates (\d+), isotropic (\d+), admissible (\d+), "
                        r"non-orderly (\d+), dual_ok (\d+), L with some arrangement (\d+), arrangements passing all "
                        r"inequalities (\d+), d16 (\d+), forced (\d+) \(\d+s\) -> \S+; rotation-skipped (\d+)")


def eng_log(p, classes):
    t = (lzma.open(p, "rt") if p.endswith(".xz") else open(p)).read()
    d = {}
    for m in SUMMARY_RE.finditer(t):
        v = list(map(int, m.groups()))
        assert v[1] == len(classes) and v[2] == 1 and v[6] == 0 and v[12] == 0
        d[classes[v[0]]] = (v[4], v[5], v[7], v[9], v[11])
    return d


def ind_log(p):
    d = {}
    for line in open(p):
        t = line.split()
        if "isotropic" in t:
            d[int(t[0])] = tuple(int(t[t.index(k) + 1]) for k in
                                 ("isotropic", "admissible", "dual_ok", "arrangements_passing", "forced"))
    return d


PLANES = None


def engine_pair_key(h):
    global PLANES
    if PLANES is None:
        import itertools
        std = [(0, 1, 2), (0, 3, 4), (0, 5, 6), (1, 3, 5), (1, 4, 6), (2, 3, 6), (2, 4, 5)]
        PLANES = sorted({tuple(sorted(tuple(sorted(p[a] for a in ln)) for ln in std))
                         for p in itertools.permutations(range(7))})
    blocks = [i for i in range(11) if (h["F"] >> i) & 1]
    lines = frozenset(sum(1 << blocks[a] for a in ln) for ln in PLANES[h["plane"]])
    return (h["class"], rref_key([int(r, 16) for r in h["L"]], 11), h["Q"], lines)


def check_samples(L3, keys, codes, hc, logs):
    s144 = json.load(open(path("samples", "sample144_classes.json")))
    s2000 = json.load(open(path("samples", "sample2000_classes.json")))
    ok = len(set(s144)) == 144 and len(set(s2000)) == 2000 and not set(s144) & set(s2000)
    ok &= set(TABLE2) <= set(s144) and all(0 <= c < L3.count for c in s144 + s2000)
    # "20 classes with at least 12 forced pairs each": the selection counted stored hit lines, and the 22 old shards
    # store every forced pair with its 5 rotations; the counts up to rotation are checked below (README, section 7)
    m = {i: (1 if logs[i]["rot"] else 5) for i in range(400)}
    lines = collections.Counter(int(k.split(":", 1)[0]) for k in keys)
    top = sorted(lines.items(), key=lambda x: -x[1])
    cut = top[19][1]
    above = {c for c, v in top if v > cut}
    tied = {c for c, v in top if v == cut}
    ok &= above <= set(s144) and len(above) + len(tied & set(s144)) == 20
    reps = {c: v // m[c % 400] for c, v in lines.items()}
    best = max(reps.items(), key=lambda x: x[1])
    chosen = sorted(above | (tied & set(s144)))
    old = sum(m[c % 400] == 5 for c in chosen)
    info(f"the 20 classes with the most stored hit lines ({len(above)} with more than {cut}, {len(tied & set(s144))} of "
         f"the {len(tied)} with {cut}) are in the first sample; {old} of them lie in the 22 old shards, and counted up to "
         f"rotation they have {min(reps[c] for c in chosen)}-{max(reps[c] for c in chosen)} forced pairs each, while "
         f"the largest number for one class is {best[1]} (class {best[0]})")
    with_pairs = sum(1 for c in s144 if lines[c] > 0)
    ok &= len(chosen) == 20 and min(reps[c] for c in chosen) >= 12
    report(ok, f"samples: 144 and 2000 distinct level-3 classes, disjoint; the first contains the 4 classes of "
               f"Table 2 and 20 classes with at least 12 forced pairs each (the 20 with the most stored hit lines); "
               f"{with_pairs} of its classes have forced pairs in the first run")
    by_sha = {c["sha"]: c for c in codes}
    for name, smp in (("sample144", s144), ("sample2000", s2000)):
        e = eng_log(path("samples", f"{name}_engine_noreduction_log.txt" + (".xz" if name == "sample2000" else "")), smp)
        ind = ind_log(path("samples", f"{name}_independent_log.txt"))
        ok = sorted(e) == sorted(ind) == sorted(smp) and all(e[c] == ind[c] for c in smp)
        t = [sum(ind[c][k] for c in smp) for k in range(5)]
        dc = [l.split() for l in lzma.open(path("samples", f"{name}_independent_dcanon.txt.xz"), "rt") if l.strip()]
        ok &= len(dc) == t[4] and collections.Counter(int(x[0]) for x in dc) == \
            collections.Counter({c: ind[c][4] for c in smp if ind[c][4]})
        found = [by_sha.get(hashlib.sha256(x[1].encode()).hexdigest()[:16]) for x in dc]
        ok &= all(f is not None and f["aut"] == int(x[2]) and x[3] == "5082" for f, x in zip(found, dc))
        ind_codes = {f["code"] for f in found if f}
        smp_set = set(smp)
        first_idx = [i for i, k in enumerate(keys) if int(k.split(":", 1)[0]) in smp_set]
        first_codes = {hc[i][0] for i in first_idx}
        ok &= first_codes <= ind_codes
        msg = (f"{name}: engine without reductions and separate program agree class by class on all "
               f"{len(smp)} classes; totals: vectors {t[0]:,}, admissible {t[1]:,}, (N3) {t[2]:,}, (N4) {t[3]:,}, "
               f"forced {t[4]:,}; the separate program's {len(dc):,} forced pairs give {len(ind_codes):,} codes, all "
               f"in the census; the {len(first_idx):,} first-run hit lines of these classes give {len(first_codes):,} "
               f"codes, all among them")
        if name == "sample2000":
            ok &= t == [32640000, 21523550, 16389660, 80425, 32525]
        else:
            rows = {c: L3.rows(c) for c in s144}
            ip = set()
            for line in lzma.open(path("samples", "sample144_independent_pairs.txt.xz"), "rt"):
                x = line.split()
                c = int(x[0])
                ip.add((c, rref_key(rows[c] + [int(x[1], 16)], 11), int(x[2]), frozenset(int(v) for v in x[3:10])))
            fl = []
            for line in lzma.open(path("first_run", "hits.jsonl.xz"), "rt"):
                if int(line[9:line.index(",")]) in smp_set:
                    fl.append(engine_pair_key(json.loads(line)))
            ok &= set(fl) <= ip and len(ip) == t[4]
            msg += f"; pair level: all {len(fl):,} first-run hit lines of these classes are among its {len(ip):,} pairs"
        report(ok, msg)


def main():
    print("== checksums")
    check_checksums()
    print("== levels 1-3 and Table 1 (Sections 3.5, 3.6)")
    L1, L2, L3 = check_levels()
    check_table1(L1, L2, L3)
    print("== last level (Section 3.5)")
    logs, gl, machines, tot = check_last_level(L3)
    keys = check_hits(L3, logs)
    print("== codes, graphs and Table 2 (Sections 3.6, 3.7)")
    codes, hc = check_census(keys)
    check_large(codes, hc)
    kidx, gate = check_graphs(keys, codes, hc, logs, gl)
    check_python_recheck(keys, kidx, codes, hc, gate)
    print("== second run of the last level and the separate program (Section 3.6)")
    check_full_rerun(L3, keys, tot)
    check_samples(L3, keys, codes, hc, logs)
    print()
    if FAILS:
        print(f"{len(FAILS)} CHECK(S) FAILED")
        sys.exit(1)
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    try:
        main()
    except Exception as e:   # a malformed or missing file is a failure, not a crash
        import traceback
        traceback.print_exc()
        print(f"FAIL  unexpected error: {type(e).__name__}: {e}")
        sys.exit(1)
