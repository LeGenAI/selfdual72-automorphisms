"""Recomputes, from the recorded outputs in this directory, every number that Section 4 of the paper states for the
Klein four group, and checks the sha256 of every data file.

Usage (from any directory):  python3 -I verify_outputs.py [--large DIR]

Reads only files inside this directory (klein/). Prints one line per check, "PASS", "FAIL" or "INFO" (information that
is not compared with a stated number), and exits with status 1 if any check fails. Standard library only; about 10 s.

--large DIR: a directory holding the large data files listed in LARGE_DATA.md, as DIR/production/preps_h0/...,
DIR/production/preps_nb/..., DIR/production/preps_w0/..., DIR/independent/cls/..., DIR/independent/cls_ord/...
(default: large_data/ in this directory). Files that are not present are reported as missing and not counted as
failures; files that are present must match their recorded sha256.

Program and data names: "production" is the program that produced the results of the paper (row engine), and
"independent" the second, separately written program (Section 4.4, last item). Classes are named F<code>_c<class>
by the first program and c<code>_k<class> by the second (the class numbering differs; the code numbering is the order
of the codes in the file 36-d8.magma).
"""
import glob
import hashlib
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
P = os.path.join(HERE, "production")
IND = os.path.join(HERE, "independent")
RES = os.path.join(P, "results")
NFAIL = [0]
NCHECK = [0]


def report(ok, text):
    NCHECK[0] += 1
    if not ok:
        NFAIL[0] += 1
    print(("PASS  " if ok else "FAIL  ") + text)


def info(text):
    print("INFO  " + text)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def near(x, stated):
    """x agrees with the stated value to the number of digits given (half a unit of the last stated digit)."""
    s = "%g" % stated
    mant = s.split("e")[0]
    dec = len(mant.split(".")[1]) if "." in mant else 0
    exp = int(s.split("e")[1]) if "e" in s else 0
    return abs(x - stated) <= 0.5 * 10 ** (exp - dec) * (1 + 1e-9)


def fields(line):
    t = line.split()[1:]
    d = {}
    for k, v in zip(t[0::2], t[1::2]):
        try:
            d[k] = float(v) if "." in v else int(v)
        except ValueError:
            d[k] = v
    return d


# ----------------------------------------------------------------------------------------------------------------------
def check_checksums(large):
    lines = [l.split(None, 1) for l in open(os.path.join(HERE, "SHA256SUMS")) if l.strip()]
    bad = [p.strip() for h, p in lines if not os.path.exists(os.path.join(HERE, p.strip()))
           or sha256(os.path.join(HERE, p.strip())) != h]
    report(not bad, f"sha256 of the {len(lines)} data files listed in SHA256SUMS" + (f"; mismatched or missing: {bad[:5]}" if bad else ""))
    for lst, sub in (("production/data/conditions_sha256.txt", "production"),
                     ("independent/data/class_files_sha256.txt", "independent")):
        ent = [l.split(None, 1) for l in open(os.path.join(HERE, lst)) if l.strip()]
        present = [(h, p.strip()) for h, p in ent if os.path.exists(os.path.join(large, sub, p.strip()))]
        badl = [p for h, p in present if sha256(os.path.join(large, sub, p)) != h]
        if present:
            report(not badl, f"large data ({sub}): {len(present)} of {len(ent)} files present, sha256 as recorded"
                   + (f"; mismatched: {badl[:5]}" if badl else ""))
        else:
            info(f"large data ({sub}): none of the {len(ent)} files of {lst} is present under {large}/{sub} (skipped)")


# ----------------------------------------------------------------------------------------------------------------------
def span_basis(vs):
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


def in_span(piv, v):
    while v:
        h = v.bit_length() - 1
        if h not in piv:
            return False
        v ^= piv[h]
    return True


def permute(v, p):
    return sum(1 << p[i] for i in range(36) if v >> i & 1)


def r_and_one(rows, p):
    D = span_basis(rows)
    assert len(D) == 18
    assert all(p[p[i]] == i and p[i] != i for i in range(36)), "not a fixed-point-free involution"
    assert all(in_span(D, permute(g, p)) for g in rows), "not an automorphism"
    W = span_basis([g ^ permute(g, p) for g in rows])
    return 18 - len(W), in_span(W, (1 << 36) - 1)


def check_codes_and_classes():
    codes = json.load(open(os.path.join(HERE, "codes", "F36_all41.json")))
    aut = json.load(open(os.path.join(P, "data", "aut41.json")))
    report(len(codes) == 41 and len(aut) == 41 and all(c["A8"] in (225, 289) for c in codes),
           "41 self-dual [36,18,8] codes (A8 = 225 or 289), automorphism data for all 41 (first program)")
    cls1 = [(a["index"], k, c["fixed_dim"]) for a in aut for k, c in enumerate(a["fpf_involution_classes"])]
    rs1 = {r: sum(1 for _, _, x in cls1 if x == r) for r in (9, 10, 11)}
    report(len(cls1) == 119 and rs1 == {9: 84, 10: 31, 11: 4},
           f"first program: {len(cls1)} classes (C_36, tau-bar), dim of the fixed code r = 9/10/11: {rs1[9]}/{rs1[10]}/{rs1[11]} (stated 119 = 84/31/4)")
    # the same from the second program
    c2 = json.load(open(os.path.join(IND, "data", "classes36.json")))
    cls2 = [(c["index"], k["class_index"], k["r"]) for c in c2 for k in c["classes"]]
    rs2 = {r: sum(1 for _, _, x in cls2 if x == r) for r in (9, 10, 11)}
    report(len(cls2) == 119 and rs2 == {9: 84, 10: 31, 11: 4},
           f"second program: {len(cls2)} classes, r = 9/10/11: {rs2[9]}/{rs2[10]}/{rs2[11]}")
    # group orders and classes per code, compared between the programs
    ordr = {}
    for l in open(os.path.join(IND, "logs", "aut_classes.log")):
        m = re.match(r"code\s+(\d+) \|Aut\|=\s*(\d+) .*r=\[([0-9, ]*)\]", l)
        if m:
            ordr[int(m.group(1))] = (int(m.group(2)), sorted(int(x) for x in m.group(3).split(",") if x.strip()))
    same = all(ordr[a["index"]] == (a["aut_order"], sorted(c["fixed_dim"] for c in a["fpf_involution_classes"]))
               for a in aut)
    report(len(ordr) == 41 and same, "automorphism group orders and the r of the classes agree code by code between "
           "the two programs (nauty from words of weight <= 10 / weights 8 and 10)")
    t = open(os.path.join(IND, "logs", "aut_check2.log")).read()
    report("for all 41 codes" in t and "119 {9: 84, 10: 31, 11: 4}" in t,
           "second set of generating words (weights 10 and 12): same 41 groups, 119 classes 84/31/4 (aut_check2.log)")
    # 1 in (1 + tau-bar) C_36, recomputed from the codes and the involutions of both programs
    one1 = {}
    byidx = {c["index"]: c for c in codes}
    for a in aut:
        for c in a["fpf_involution_classes"]:
            r, one = r_and_one(byidx[a["index"]]["rows_systematic"], c["perm"])
            assert r == c["fixed_dim"]
            one1[(r, one)] = one1.get((r, one), 0) + 1
    one2 = {}
    for c in c2:
        for k in c["classes"]:
            r, one = r_and_one(c["rows"], k["tau"])
            assert r == k["r"]
            one2[(r, one)] = one2.get((r, one), 0) + 1
    exp = {(9, True): 84, (10, True): 22, (10, False): 9, (11, True): 4}
    report(one1 == exp and one2 == exp, "1 in (1+tau-bar)C_36 for all classes except 9 of the 31 with r = 10, "
           f"recomputed from the codes (first program: {sorted(one1.items())}; second: {sorted(one2.items())})")


def check_dimensions():
    inst = {l.split()[0]: int(l.split()[2]) for l in open(os.path.join(P, "data", "instances_all.txt"))}
    recs = []
    for l in open(os.path.join(P, "data", "prep_all.log")):
        m = re.match(r"code (\d+) class (\d+): (\{.*\})", l)
        if m:
            d = eval(m.group(3), {})  # a dict literal written by c22_prep.py
            recs.append((f"F{m.group(1)}_c{m.group(2)}", d))
    dimv = {(inst[n], d["dimV"]) for n, d in recs}
    report(len(recs) == 119 and dimv == {(9, 90), (10, 91), (11, 94)},
           "tau-bar-invariant symmetric forms: 90 / 91 / 94 for r = 9 / 10 / 11, in all 119 classes (prep_all.log)")
    report(all(d["rankN"] == 17 for _, d in recs), "dim N = 17 in all 119 classes (prep_all.log)")
    t = open(os.path.join(IND, "logs", "dim_check.log")).read()
    rows = re.findall(r"\((\d+), (\d+), (\d+), (\d+), (\d+), (True|False)\) (\d+)", t)
    got = sorted((int(a), int(b), int(c), int(d), int(e), f == "True", int(g)) for a, b, c, d, e, f, g in rows)
    want = sorted([(9, 90, 9, 17, 64, True, 84), (10, 91, 10, 17, 64, True, 22), (10, 91, 9, 17, 65, False, 9),
                   (11, 94, 11, 17, 66, True, 4)])
    report(got == want, "second program (generic count): rank of (de) r or r-1, dim N = 17, affine dimension "
           "64 / 64 or 65 / 66 (dim_check.log)")


# ----------------------------------------------------------------------------------------------------------------------
def stratum(path):
    done, infeasible = {}, []
    for l in open(path):
        m = re.search(r" (F\d+_c\d+) natural 2\^(\d+) \| (DONE[^|]*)\|(.*)$", l)
        if m:
            d = fields(m.group(3))
            d["nat"] = int(m.group(2))
            d["tail"] = m.group(4)
            done[m.group(1)] = d
        m = re.search(r" (F\d+_c\d+) (INFEASIBLE|FAILED at order: AssertionError: equations inconsistent)", l)
        if m:
            infeasible.append(m.group(1))
    return done, infeasible


def outfile(path):
    sols, done, levels = 0, None, None
    for l in open(path):
        if l.startswith("SOLUTION"):
            sols += 1
        elif l.startswith("DONE"):
            done = fields(l)
        elif l.startswith("LEVELS"):
            levels = [int(x) for x in l.split()[1:]]
    return sols, done, levels


def check_search():
    inst = {l.split()[0]: int(l.split()[2]) for l in open(os.path.join(P, "data", "instances_all.txt"))}
    nonfree = [l.split()[0] for l in open(os.path.join(P, "data", "list_nonfree.txt"))]
    sym, inf_s = stratum(os.path.join(RES, "stratum_symmetric.log"))
    pla, inf_p = stratum(os.path.join(RES, "stratum_plain.log"))
    # per-class outputs agree with the summary log
    runs = {os.path.basename(p)[:-4]: outfile(p) for p in glob.glob(os.path.join(RES, "symmetric_runs", "*.out"))}
    prun = {os.path.basename(p)[:-4]: outfile(p) for p in glob.glob(os.path.join(RES, "plain_runs", "*.out"))}
    same = all(runs[n][1] is not None and all(runs[n][1][k] == sym[n][k] for k in ("valid", "searched", "tests"))
               for n in sym) and set(runs) == set(sym)
    same &= all(prun[n][1] is not None and all(prun[n][1][k] == pla[n][k] for k in ("valid", "searched", "tests"))
                for n in pla) and set(prun) == set(pla)
    report(same, f"per-class engine outputs agree with the run logs ({len(runs)} classes with symmetry, "
           f"{len(prun)} without the freeness conditions)")
    full = {}
    for p in glob.glob(os.path.join(RES, "full_runs", "*.out")):
        n, k = re.match(r"(F\d+_c\d+)_c(\d+)\.out", os.path.basename(p)).groups()
        full.setdefault(n, []).append(outfile(p))
    p22 = [outfile(p) for p in glob.glob(os.path.join(RES, "plain22_runs", "*.out"))]
    # coverage of the 119 classes
    covered = set(sym) | set(inf_s) | {"F22_c2"}
    report(covered == set(inst) and len(sym) == 111 and sorted(inf_s) == sorted(inf_p) and len(inf_s) == 7,
           "with the freeness conditions: 111 classes searched with symmetry, 7 with inconsistent derived equations, "
           "F22_c2 over every first-stage assignment without symmetry = all 119 classes")
    report(set(pla) | set(inf_p) | {"F22_c2"} == set(nonfree) and len(nonfree) == 35,
           "without the freeness conditions: all 35 classes with r >= 10 (27 searched with symmetry, the same 7 "
           "inconsistent, F22_c2 over every first-stage assignment)")
    # no solutions anywhere
    nsol = sum(d["solutions"] for d in list(sym.values()) + list(pla.values()))
    nsol += sum(s + (d or {}).get("solutions", 1) for s, d, _ in list(runs.values()) + list(prun.values()) + p22
                + [x for v in full.values() for x in v])
    report(nsol == 0, "no solution in any run (symmetric pass, pass without freeness conditions, passes without symmetry)")
    # orbit sums
    allrec = list(sym.values()) + list(pla.values()) + [d for _, d, _ in p22]
    report(all(d["orbit_sum"] == d["valid"] for d in allrec),
           f"orbit sizes of the searched assignments add up to the number of valid assignments in every run "
           f"({len(allrec)} DONE lines)")
    # the level check runs for classes with at most 10 rows below the first stage (run_stratum.sh); F34_c4 has 11
    lv = [(n, re.search(r"level sizes: (\d+) assignments agree, (\d+) disagree", d["tail"]))
          for n, d in list(sym.items()) + list(pla.items())]
    nolv = sorted({n for n, m in lv if m is None})
    lv = [m for _, m in lv if m is not None]
    report(all(m.group(2) == "0" for m in lv) and nolv == ["F34_c4"],
           f"engine level sizes agree with the Python reference in {len(lv)} class runs "
           f"({sum(int(m.group(1)) for m in lv)} assignments, 0 disagreements; no level check for {nolv}, which has "
           "11 rows below the first stage)")
    # passes without symmetry (six classes)
    want = {"F4_c7": 2 ** 25, "F16_c0": 2 ** 24, "F21_c7": 2 ** 25, "F24_c0": 2 ** 25, "F26_c2": 2 ** 25, "F22_c2": 2 ** 11}
    ok = set(full) == set(want)
    for n, chunks in full.items():
        ok &= len(chunks) == 64 and all(d is not None and d["first_stage_fail"] == 0 and d["solutions"] == 0 and s == 0
                                         for s, d, _ in chunks)
        ok &= sum(d["assignments"] for _, d, _ in chunks) == want[n]
        if n in sym:
            ok &= sym[n]["valid"] == want[n]
    hours = {n: sum(d["seconds"] for _, d, _ in c) / 3600 for n, c in full.items()}
    report(ok, "earlier version, six classes over every first-stage assignment, no symmetry (64 chunks each, all "
           "finished, 0 solutions, numbers of assignments equal the valid ones of the symmetric pass): "
           + ", ".join(f"{n} {want[n]}" for n in sorted(want)))
    ok22 = len(p22) == 64 and sum(d["assignments"] for _, d, _ in p22) == 2048 and all(d["solutions"] == 0 for _, d, _ in p22)
    report(ok22, "F22_c2 without the freeness conditions, every first-stage assignment: 64 chunks, 2048 assignments, 0 solutions")
    info("engine time of the passes without symmetry (core-hours): "
         + ", ".join(f"{n} {h:.2f}" for n, h in sorted(hours.items()))
         + f"; F22_c2 without freeness conditions {sum(d['seconds'] for _, d, _ in p22) / 3600:.2f}")
    # Table 3
    fs = {}
    for p in glob.glob(os.path.join(RES, "logs_symmetric", "*.log")):
        m = re.search(r"first stage (\d+) \(natural part (\d+)\), below (\d+)", open(p).read())
        if m:
            fs[os.path.basename(p)[:-4]] = tuple(int(x) for x in m.groups())
    f22 = full["F22_c2"]
    stated = {9: (84, 22, (34, 40), (28, 28), (24, 30), 5.6e7, 5.2e6, 3.4e10, 0.15),
              10: (31, 26, (23, 28), (8, 18), (29, 38), 1.5e8, 6.2e6, 3.4e11, 2.2),
              11: (4, 2, (11, 12), (1, 2), (45, 45), 6144, 4096, 6.4e11, 2.9)}
    for r in (9, 10, 11):
        names = [n for n in inst if inst[n] == r]
        empty = [n for n in names if n in inf_s or (n in sym and sym[n]["valid"] == 0)]
        a = sum(sym[n]["valid"] for n in names if n in sym)
        s = sum(sym[n]["searched"] for n in names if n in sym)
        te = sum(sym[n]["tests"] for n in names if n in sym)
        h = sum(sym[n]["seconds"] for n in names if n in sym) / 3600
        if r == 11:      # F22_c2: every first-stage assignment, without the symmetry (first-version run, with freeness)
            a += sum(d["assignments"] for _, d, _ in f22)
            s += sum(d["assignments"] for _, d, _ in f22)
            te += sum(d["tests"] for _, d, _ in f22)
            h += sum(d["seconds"] for _, d, _ in f22) / 3600
        f = [fs[n] for n in names if n in fs]
        got = (len(names), len(empty), (min(x[0] for x in f), max(x[0] for x in f)),
               (min(x[1] for x in f), max(x[1] for x in f)), (min(x[2] for x in f), max(x[2] for x in f)), a, s, te, h)
        st = stated[r]
        ok = got[:5] == st[:5] and all(near(g, x) for g, x in zip(got[5:], st[5:]))
        report(ok, f"Table 3, r = {r}: classes {got[0]}, empty {got[1]}, first stage {got[2][0]}-{got[2][1]} "
               f"({got[3][0]}-{got[3][1]}), below {got[4][0]}-{got[4][1]}, assignments {a:.3g}, searched {s:.3g}, "
               f"tests {te:.3g}, core-hours {h:.3f}  (stated: {st[0]}, {st[1]}, {st[2][0]}-{st[2][1]} "
               f"({st[3][0]}-{st[3][1]}), {st[4][0]}-{st[4][1]}, {st[5]:g}, {st[6]:g}, {st[7]:g}, {st[8]:g})")
        miss = [n for n in names if n not in fs and n not in inf_s]
        if miss:
            info(f"r = {r}: first-stage sizes taken from {len(f)} class logs; recorded log empty for {miss} "
                 "(rerun_class.sh reproduces them; see README)")
    report(len(inf_s) == 7 and sum(1 for n in inf_s if inst[n] >= 10) == 7,
           f"7 classes empty by linear consequences alone (derived equations inconsistent): {sorted(inf_s)}")
    # per-assignment size of the search for the r = 10 classes with a nonempty first stage
    vals = []
    for n in sorted(sym):
        if inst[n] == 10 and sym[n]["valid"] > 0:
            _, d, lev = runs[n]
            vals.append((n, sum(lev) / d["searched"], d["tests"] / d["searched"], 1000 * d["seconds"] / d["searched"]))
    pm = [a for _, a, _, _ in vals]
    ts = [b for _, _, b, _ in vals]
    ms = [c for _, _, _, c in vals]
    okv = (len(vals) == 5 and round(min(pm), -2) == 200 and round(max(pm), -2) == 1000
           and 1.5e4 <= min(ts) < 2.5e4 and 0.95e5 <= max(ts) < 1.05e5
           and round(min(ms), 1) == 0.4 and round(max(ms), 1) == 2.6)
    report(okv, "Section 4.3: five classes with r = 10 have first-stage assignments; averages per searched assignment "
           "are 200 to 1000 partial matrices, 2*10^4 to 10^5 tests, 0.4 to 2.6 ms: "
           + "; ".join(f"{n} {a:.0f} partial matrices, {b:.2g} tests, {c:.2f} ms" for n, a, b, c in vals))
    # direct check of the conditions
    tot = viol = 0
    nlog = 0
    for p in sorted(glob.glob(os.path.join(RES, "direct_check", "*.log"))):
        t = open(p).read()
        m = re.search(r"all 4 points agree: (\d+) satisfied and (\d+) violated", t)
        if m:
            nlog += 1
            tot += int(m.group(1)) + int(m.group(2))
            viol += int(m.group(2))
    report(nlog == 6 and tot == 488944, f"conditions against the definition: {nlog} classes x 4 forms, {tot} verdicts "
           f"agree ({viol} violations) (stated 488,944)")
    t = open(os.path.join(RES, "validcount.log")).read()
    report("F1_c0 validcount: 1064 valid" in t and t.count(": 0 valid") == 7,
           "first-stage counts recounted with numpy over the natural part: 1064 for F1_c0, 0 for the 7 classes the "
           "old solver had not finished (validcount.log)")


# ----------------------------------------------------------------------------------------------------------------------
def check_independent():
    L = os.path.join(IND, "logs")
    c2 = json.load(open(os.path.join(IND, "data", "classes36.json")))
    rof = {"c%02d_k%d" % (c["index"], k["class_index"]): k["r"] for c in c2 for k in c["classes"]}
    for name, sym in (("search_all.log", True), ("search_all_nosym.log", False)):
        lines = [l for l in open(os.path.join(L, name)) if re.match(r"c\d+_k\d+ ", l)]
        ok = len(lines) == 119 and all("solutions=0 complete=yes" in l for l in lines)
        sat = {l.split()[0]: int(re.search(r"satisfying=(\d+)", l).group(1)) for l in lines}
        if sym:
            ok &= all(" OK " in l for l in lines)
        emp = {r: sum(1 for t, v in sat.items() if v == 0 and rof[t] == r) for r in (9, 10, 11)}
        report(ok and emp == {9: 22, 10: 26, 11: 2},
               f"second program, {'with' if sym else 'without'} the orbits of Z: 119 classes, no solution, all "
               f"complete{', orbit sums OK' if sym else ''}; empty first stage {emp[9]}/{emp[10]}/{emp[11]} = "
               f"{sum(emp.values())} (stated 50)")
    t = open(os.path.join(L, "linear_consequences.log")).read()
    report("empty by linear consequences alone: 7" in t, "second program: 7 classes empty by linear consequences alone")
    # q48
    t = open(os.path.join(L, "q48_search.log")).read()
    res = dict(re.findall(r"=== (q48_V4_\d \w+)\n(?:.*\n)*?RESULT \S+ solutions=(\d+) complete=yes", t))
    ok = res.get("q48_V4_1 nosym") == "192" and res.get("q48_V4_1 sym") == "96"
    v = open(os.path.join(L, "verify_q48.log")).read()
    ok &= ("q48_V4_1: r=7, solutions without symmetry 192, at the orbit representative 96" in v
           and v.count("q48's own form among the solutions: True") == 2
           and "192 forms: doubly-even self-dual [48,24,12]" in v and v.count("equal to the full set: True") == 2)
    report(ok, "second program, q48 control: 192 forms without symmetry, 96 with the orbits of Z, their images are the "
           "192, q48's form among them, all doubly-even self-dual [48,24,12] (q48_search.log, verify_q48.log)")
    info("second program, q48: the other class of Klein four groups gives " + res.get("q48_V4_0 nosym", "?")
         + " forms (" + res.get("q48_V4_0 sym", "?") + " with the orbits of Z)")
    # planted forms
    t = open(os.path.join(L, "planted_tests_part1.log")).read() + open(os.path.join(L, "planted_tests_part2.log")).read()
    passed = sorted(set(re.findall(r"PLANTED (c\d+_k\d+) seed \d+: PASS", t)))
    report(len(passed) == 7, f"planted forms found in 7 classes: {passed}")
    # conditions against the minimum weights
    t = open(os.path.join(L, "condition_tests.log")).read()
    summ = re.findall(r"SUMMARY (c\d+_k\d+): (\d+) verdicts \(both v and tau v\), all agree with the direct minimum "
                      r"weight; (\d+) violations; weight-14 words: (\d+) tested, (\d+) with minimum >= 16", t)
    forms = len(re.findall(r"c\d+_k\d+ form \d+:", t))
    tot = sum(int(s[1]) for s in summ)
    report(len(summ) == 11 and forms == 44 and tot == 525168 and all(s[3] == s[4] for s in summ) and "FAILED" not in t,
           f"second program: conditions agree with the minimum weights for {forms} forms in {len(summ)} classes, "
           f"{tot} verdicts (stated 525,168)")


def main():
    large = os.path.join(HERE, "large_data")
    if "--large" in sys.argv:
        large = os.path.abspath(sys.argv[sys.argv.index("--large") + 1])
    check_checksums(large)
    check_codes_and_classes()
    check_dimensions()
    check_search()
    check_independent()
    print(f"verify_outputs: {NCHECK[0]} checks, {NFAIL[0]} failed -> {'PASS' if NFAIL[0] == 0 else 'FAIL'}")
    return 1 if NFAIL[0] else 0


if __name__ == "__main__":
    sys.exit(main())
