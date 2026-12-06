#!/usr/bin/env python3
"""Comparisons used by run_quick_checks.sh.  Each subcommand prints one line "PASS  ..." or "FAIL  ..." and exits
with status 0 or 1.  Only the Python standard library is used.

  forced-enum OUT           output of scripts/finite_checks/forced_enum.py           (Proposition 3.1)
  de12 OUT                  output of scripts/finite_checks/de12.py                  (Lemma 3.7)
  same-lines OUT REC        every line of OUT occurs in REC with the same first field, and both have the same set of
                            first fields                                             (children counts)
  lines-in OUT REC          every line of OUT occurs in REC (REC may be .xz), matched by the first field
  extend-check LOG BIN L3 CHILDREN IDX
                            an `extend` run on the single level-2 class IDX: its admissible zero-column-free count
                            equals the count of the separate program, and every class it outputs is in level 3
  last-level WORK DATA      the runs on the four classes of Table 2 (see run_quick_checks.sh)
  table2 WORK DATA          gates, dgens and dcanon on the four pairs of Table 2
  old-shards WORK DATA      the engine with --no-rot on two classes of the 22 shards that an earlier build without the
                            rotation reduction ran: the hit lines equal the stored ones
  json-equal A B            two JSON files are equal
"""
import ast
import hashlib
import json
import lzma
import os
import re
import struct
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "analysis"))
from f16 import rref_key  # noqa: E402

TABLE2 = [252426, 993860, 1357193, 601817]


def result(ok, msg):
    print(("PASS  " if ok else "FAIL  ") + msg)
    sys.exit(0 if ok else 1)


def opentext(path):
    return lzma.open(path, "rt") if path.endswith(".xz") else open(path)


# ---------------------------------------------------------------------------------------------- finite checks
def forced_enum(out):
    t = open(out).read()
    ok = "A16 = 249849  A16 mod 5 = 4" in t
    ok &= "W_D solution(s): [{u16: 5082, u20: 91168, u24: 507045, u28: 890560}]" in t
    ok &= "Jacobian det: 68719476736" in t          # 2^36
    m = re.search(r"D\^perp enumerator \(nonzero\): (\{.*\})", t)
    B = ast.literal_eval(m.group(1)) if m else {}
    ok &= all(B.get(i, 0) == 0 for i in range(1, 8))
    ok &= (B.get(8), B.get(10), B.get(12), B.get(14)) == (1155, 34496, 539280, 5480640)
    m = re.search(r"D enumerator: (\{.*\})", t)
    A = ast.literal_eval(m.group(1)) if m else {}
    ok &= A == {0: 1, 16: 5082, 20: 91168, 24: 507045, 28: 890560, 32: 507045, 36: 91168, 40: 5082, 56: 1}
    result(ok, "Proposition 3.1: A16(C)=249849 (= 4 mod 5); W of the residual code 5082/91168/507045/890560; "
               "determinant 2^36; dual B8..B14 = 1155/34496/539280/5480640, B2=B4=B6=0")


def de12(out):
    t = open(out).read()
    prof = {}
    for m in re.finditer(r"weight-4 words, per-point counts: (\(.*\)) codes: (\d+)", t):
        prof[ast.literal_eval(m.group(1))] = int(m.group(2))
    want = {(15, (1,) * 4 + (7,) * 8): 14850, (15, (5,) * 12): 10395}
    ok = prof == want
    ok &= "dim 5: 25245 codes" in t
    ok &= "mass check: 25245 = 25245 = 14850 + 10395" in t
    ok &= "dim 6 extensions: 0" in t
    result(ok, "Lemma 3.7: 25245 labelled codes = 14850 (e8+d4: counts 7 and 1) + 10395 (d12: count 5); "
               "no doubly-even self-orthogonal [12,6] code")


# ---------------------------------------------------------------------------------------------- line files
def firstfield_map(path):
    d = {}
    for line in opentext(path):
        if line.strip():
            d[line.split()[0]] = line.rstrip("\n")
    return d


def same_lines(out, rec):
    a, b = firstfield_map(out), firstfield_map(rec)
    ok = a == b
    result(ok, f"{os.path.basename(out)}: {len(a)} lines, identical to {os.path.basename(rec)}")


def lines_in(out, rec):
    a, b = firstfield_map(out), firstfield_map(rec)
    bad = [k for k, v in a.items() if b.get(k) != v]
    result(bool(a) and not bad, f"{os.path.basename(out)}: {len(a)} lines, all equal to the recorded lines of "
                                f"{os.path.basename(rec)} ({len(bad)} differ)")


# ---------------------------------------------------------------------------------------------- class files
def class_hashes(path):
    data = lzma.open(path).read() if path.endswith(".xz") else open(path, "rb").read()
    assert data[:8] == b"C5CHAIN1"
    cnt = struct.unpack("<Q", data[8:16])[0]
    assert len(data) == 16 + 56 * cnt
    return [data[16 + 56 * i + 40: 16 + 56 * i + 56] for i in range(cnt)]


def extend_check(log, binf, l3, children, idx):
    t = open(log).read()
    m = re.search(r"admissible (\d+), zero-col pruned (\d+), non-orderly (\d+), canon calls \d+, classes (\d+)", t)
    adm, zc, nonord, ncls = map(int, m.groups())
    ch = int(firstfield_map(children)[idx].split()[1])
    out = class_hashes(binf)
    L3 = set(class_hashes(l3))
    inside = sum(h in L3 for h in out)
    ok = (adm - zc == ch) and len(out) == ncls and inside == len(out)
    result(ok, f"level-2 class {idx}: engine finds {adm - zc} admissible zero-column-free borders (separate program: "
               f"{ch}); {len(out)} classes pass the orderly test, {inside} of them are in the level-3 list")


# ---------------------------------------------------------------------------------------------- last level
FINAL_RE = re.compile(r"final (\d+)/(\d+): classes (\d+), candidates (\d+), isotropic (\d+), admissible (\d+), "
                      r"non-orderly (\d+), dual_ok (\d+), L with some arrangement (\d+), arrangements passing all "
                      r"inequalities (\d+), d16 (\d+), forced (\d+) \(\d+s\) -> \S+; rotation-skipped (\d+)")
FIELDS = ("shard", "nshard", "classes", "candidates", "isotropic", "admissible", "nonorderly", "dual_ok", "plane_ok",
          "arr_ineq", "d16", "forced", "rot_skipped")


def final_summaries(path):
    return [dict(zip(FIELDS, map(int, m.groups()))) for m in FINAL_RE.finditer(opentext(path).read())]


def ind_log(path):
    d = {}
    for line in opentext(path):
        t = line.split()
        if "isotropic" in t:
            d[int(t[0])] = {k: int(t[t.index(k) + 1]) for k in
                            ("isotropic", "admissible", "dual_ok", "some_typeA", "arrangements_passing", "forced")}
    return d


def fano_planes():
    import itertools
    std = [(0, 1, 2), (0, 3, 4), (0, 5, 6), (1, 3, 5), (1, 4, 6), (2, 3, 6), (2, 4, 5)]
    planes = sorted({tuple(sorted(tuple(sorted(p[a] for a in ln)) for ln in std))
                     for p in itertools.permutations(range(7))})
    assert len(planes) == 30
    return planes


PLANES = fano_planes()


def engine_pair_key(h):
    """(class, code over F16 as RREF, d4 cycle set, Fano lines as cycle sets) of a hit line of the engine"""
    blocks = [i for i in range(11) if (h["F"] >> i) & 1]
    lines = frozenset(sum(1 << blocks[a] for a in ln) for ln in PLANES[h["plane"]])
    return (h["class"], rref_key([int(r, 16) for r in h["L"]], 11), h["Q"], lines)


def ind_pair_key(line, level3_rows):
    t = line.split()
    c = int(t[0])
    return (c, rref_key(level3_rows[c] + [int(t[1], 16)], 11), int(t[2]), frozenset(int(v) for v in t[3:10]))


def last_level(work, data):
    idx = [int(x) for x in open(os.path.join(work, "t2.idx"))]
    assert idx == TABLE2
    rows = {}
    for line in open(os.path.join(work, "t2.txt")):
        t = line.split()
        rows[int(t[0])] = [int(x, 16) for x in t[1:]]
    sample = json.load(open(os.path.join(data, "samples", "sample144_classes.json")))
    rec_eng = {sample[s["shard"]]: s for s in final_summaries(os.path.join(data, "samples",
                                                                           "sample144_engine_noreduction_log.txt"))}
    rec_ind = ind_log(os.path.join(data, "samples", "sample144_independent_log.txt"))
    msgs, ok = [], True
    # (a) engine with both reductions, one run per class; (b) engine without reductions, one run per class
    red, nored, mine_hits = {}, {}, []
    for k, c in enumerate(idx):
        s = final_summaries(os.path.join(work, f"t2_red_{k}.log"))
        assert len(s) == 1 and s[0]["classes"] == 1
        red[c] = s[0]
        s = final_summaries(os.path.join(work, f"t2_nored_{k}.log"))
        assert len(s) == 1 and s[0]["classes"] == 1 and s[0]["rot_skipped"] == 0 and s[0]["nonorderly"] == 0
        nored[c] = s[0]
        for line in open(os.path.join(work, f"t2_red_{k}.jsonl")):
            h = json.loads(line)
            assert h["class"] == k
            h["class"] = c
            mine_hits.append(h)
    first = []
    want = set(idx)
    for line in lzma.open(os.path.join(data, "first_run", "hits.jsonl.xz"), "rt"):
        if int(line[9:line.index(",")]) in want:
            first.append(json.loads(line))
    key = lambda h: (h["class"], tuple(h["L"]), h["F"], h["plane"], h["Q"])
    a = sorted(map(key, mine_hits))
    b = sorted(map(key, first))
    c1 = a == b
    ok &= c1
    msgs.append(f"with both reductions the engine finds the {len(b)} forced pairs that the first run stored for the "
                f"four classes of Table 2 {'(identical)' if c1 else '(DIFFERENT)'}")
    c2 = all(nored[c]["admissible"] == 5 * red[c]["admissible"] for c in idx)
    ok &= c2
    msgs.append("admissible vectors without the rotation reduction = 5 x with it, class by class" + ("" if c2 else " FAILED"))
    stage = ("isotropic", "admissible", "dual_ok", "arr_ineq", "forced")
    c3 = all(all(nored[c][f] == rec_eng[c][f] for f in FIELDS[2:]) for c in idx)
    ok &= c3
    msgs.append("counts without reductions equal the recorded sample run of the engine" + ("" if c3 else " FAILED"))
    ind = ind_log(os.path.join(work, "t2_ind.log"))
    c4 = all(ind[c] == rec_ind[c] for c in idx) and \
        all(tuple(nored[c][f] for f in stage) == tuple(ind[c][f] for f in ("isotropic", "admissible", "dual_ok",
                                                                         "arrangements_passing", "forced"))
            for c in idx)
    ok &= c4
    msgs.append("the separate program gives the same counts, equal to its recorded run" + ("" if c4 else " FAILED"))
    ind_lines = [l.rstrip("\n") for l in open(os.path.join(work, "t2_ind_pairs.txt")) if l.strip()]
    rec_lines = [l.rstrip("\n") for l in lzma.open(os.path.join(data, "samples", "sample144_independent_pairs.txt.xz"),
                                                     "rt") if l.strip() and int(l.split()[0]) in want]
    c5 = Counter(ind_lines) == Counter(rec_lines) and len(ind_lines) == sum(ind[c]["forced"] for c in idx)
    ok &= c5
    msgs.append(f"its {len(ind_lines)} forced pairs equal its recorded pairs" + ("" if c5 else " FAILED"))
    ikeys = {ind_pair_key(l, rows) for l in ind_lines}
    ekeys = {engine_pair_key(h) for h in first}
    c6 = ekeys <= ikeys
    ok &= c6
    msgs.append(f"every first-run pair of these classes is among them ({len(ekeys & ikeys)} of {len(ekeys)})")
    dc = [l.rstrip("\n") for l in open(os.path.join(work, "t2_ind.keys")) if l.strip()]
    rec_dc = [l.rstrip("\n") for l in lzma.open(os.path.join(data, "samples", "sample144_independent_dcanon.txt.xz"),
                                                  "rt") if l.strip() and int(l.split()[0]) in want]
    census = {}
    for line in lzma.open(os.path.join(data, "census", "codes.tsv.xz"), "rt"):
        f = line.rstrip("\n").split("\t")
        census[f[1]] = f
    sha = lambda k: hashlib.sha256(k.encode()).hexdigest()[:16]
    c7 = Counter(dc) == Counter(rec_dc) and all(sha(l.split()[1]) in census for l in dc)
    ok &= c7
    msgs.append(f"their canonical forms equal the recorded ones and give {len({l.split()[1] for l in dc})} codes, all "
                f"in the census of 607,604 codes" + ("" if c7 else " FAILED"))
    result(ok, "last level on the 4 classes of Table 2: " + "; ".join(msgs))


def table2(work, data):
    rec = [json.loads(l) for l in open(os.path.join(data, "graph_checks", "table2_pairs.jsonl"))]
    mine = [json.loads(l) for l in open(os.path.join(work, "t2_gates.jsonl"))]
    ok = rec == mine
    census = {}
    for line in lzma.open(os.path.join(data, "census", "codes.tsv.xz"), "rt"):
        f = line.rstrip("\n").split("\t")
        census[f[1]] = f
    rows = []
    for line in open(os.path.join(work, "t2_dcanon.keys")):
        tag, key, aut, w = line.split()
        f = census.get(hashlib.sha256(key.encode()).hexdigest()[:16])
        ok &= f is not None and w == "5082" and f[2] == aut
        if f:
            rows.append((int(f[12]), int(f[13]), int(f[14]), int(aut), int(tag)))
    want = sorted([(120, 30, 3, 5, 252426), (120, 45, 3, 5, 993860), (120, 15, 3, 5, 1357193),
                   (115, 495, 10, 55, 601817)])
    ok &= sorted(rows) == want
    ok &= sorted((g["G14"], g["edges"], g["omega"], g["class"]) for g in mine) == sorted(r[:3] + (r[4],) for r in want)
    result(ok, "Table 2: gates on the 4 pairs reproduce the recorded (|G|, edges, clique number); dcanon maps them to "
               "4 census codes with |Aut| 5, 5, 5, 55; rows (120,30,3,5) (120,45,3,5) (120,15,3,5) (115,495,10,55)")


def old_shards(work, data):
    idx = [int(x) for x in open(os.path.join(work, "old.idx"))]
    mine = []
    for line in open(os.path.join(work, "old_norot.jsonl")):
        h = json.loads(line)
        h["class"] = idx[h["class"]]
        mine.append(h)
    want = set(idx)
    first = [json.loads(l) for l in lzma.open(os.path.join(data, "first_run", "hits.jsonl.xz"), "rt")
             if int(l[9:l.index(",")]) in want]
    key = lambda h: (h["class"], tuple(h["L"]), h["F"], h["plane"], h["Q"])
    ok = sorted(map(key, mine)) == sorted(map(key, first)) and len(first) > 0
    ok &= all(c % 400 in set(range(13)) | set(range(236, 245)) for c in idx)
    result(ok, f"old shards: `final --no-rot` on classes {idx} gives exactly the {len(first)} stored hit lines "
               f"(all 5 rotations of each forced pair)")


def json_equal(a, b):
    x, y = json.load(open(a)), json.load(open(b))
    result(x == y, f"{os.path.basename(a)} equals the recorded {os.path.basename(b)}")


def main():
    cmd, args = sys.argv[1], sys.argv[2:]
    {"forced-enum": forced_enum, "de12": de12, "same-lines": same_lines, "lines-in": lines_in,
     "extend-check": extend_check, "last-level": last_level, "table2": table2, "old-shards": old_shards,
     "json-equal": json_equal}[cmd](*args)


if __name__ == "__main__":
    try:
        main()
    except SystemExit:
        raise
    except Exception as e:  # any parse error is a failure of the check
        result(False, f"{' '.join(sys.argv[1:3])}: {type(e).__name__}: {e}")
