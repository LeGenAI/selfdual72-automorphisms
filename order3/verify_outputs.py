#!/usr/bin/env python3
"""Recompute the totals stated in Section 5 of the paper from the recorded outputs in data/, and verify checksums.

usage (from this folder):  python3 -I verify_outputs.py [--preprint FILE]

FILE (default external/mcguire_2612.00471v1.txt) is the text of McGuire's preprint made by
scripts/mcguire/fetch_mcguire_preprint.sh; if it is present, Tables 2 and 3 of the preprint are compared with ours.

Reads only files inside this folder.  Prints one PASS/FAIL line per check and exits with status 1 if any check
fails.  Files of large_data.sha256 that are present under large_data/ are hashed, and some of them are used for
additional checks (marked "large data"); missing large files are reported as SKIP, not as failures.
Run time: about one minute without large data (numpy is needed).
"""
import os
import sys

os.environ.setdefault('OMP_NUM_THREADS', '1')
sys.dont_write_bytecode = True

import hashlib
import io
import json
import lzma
import math
import re
import sys
import tarfile
from collections import Counter, defaultdict
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'tools'))
import make_first_run_tables  # noqa: E402  (tools/make_first_run_tables.py)


def P(*a):
    return os.path.join(HERE, *a)


FAILS = []


def check(name, ok, detail=''):
    print(('PASS ' if ok else 'FAIL ') + name + (f'  [{detail}]' if detail else ''), flush=True)
    if not ok:
        FAILS.append(name)


def skip(name, why):
    print(f'SKIP {name}  [{why}]', flush=True)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 24), b''):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------- numbers stated in the paper (main.tex, Section 5)
N_CLASSES = 26_924_931          # Proposition 5.2
N_SELFCONJ = 46_701             # Section 5.2, after the proof of Proposition 5.2
N_REPS = 13_485_816             # Section 5.2 and Section 5.4
MASS24 = 1_568_638_925_289_250_935_970_591_648_823_135_611_392_000   # proof of Proposition 5.2, Step 3
N22, N22_D6, N22_D8 = 578_446, 377_014, 723                           # Step 1
N_PARENTS = 377_737                                                   # Step 3
GOLAY_INDEX = 26_923_788        # index of g24 (x) F4 in the list (data/classification/h24_golay_check.json)
CODES_AB = 40_320               # Section 5.4
FIRST_KIND = 5760
LEAVES = 195_840
N_SECOND = 3_459_816
N_SECOND_SELFCONJ = 9367
MCGUIRE_MASS = Fraction(939253247414167, 209848320)   # the exact mass of Table 2 of McGuire's preprint
G22, G24 = 3 ** 22 * math.factorial(22), 3 ** 24 * math.factorial(24)


# ---------------------------------------------------------------- checksums
def verify_checksums():
    listed = {}
    for line in open(P('SHA256SUMS')):
        h, name = line.rstrip('\n').split('  ', 1)
        listed[name] = h
    bad = [n for n, h in listed.items() if not os.path.isfile(P(n)) or sha256_file(P(n)) != h]
    check('SHA256SUMS: every listed file is present and has the recorded SHA-256', not bad,
          f'{len(listed)} files' + (f'; bad: {bad[:5]}' if bad else ''))
    present = []
    for root, dirs, files in os.walk(HERE):
        rel = os.path.relpath(root, HERE)
        dirs[:] = [d for d in dirs if not (rel == '.' and d in ('bin', 'large_data', 'external')) and d != '__pycache__']
        for f in files:
            r = os.path.normpath(os.path.join(rel, f))
            if r not in ('SHA256SUMS', '.DS_Store') and not f.endswith('.DS_Store'):
                present.append(r)
    unlisted = sorted(set(present) - set(listed))
    check('SHA256SUMS: every file of the folder is listed', not unlisted, ', '.join(unlisted[:5]))

    large = {}
    for line in open(P('large_data.sha256')):
        if not line.strip() or line.startswith('#'):
            continue
        h, size, name = line.split()
        large[name] = (h, size)
    found = 0
    for name, (h, size) in large.items():
        path = P('large_data', name)
        if not os.path.exists(path):
            continue
        found += 1
        ok = sha256_file(path) == h and (size == '-' or os.path.getsize(path) == int(size))
        check(f'large data: {name} has the recorded size and SHA-256', ok)
    if not found:
        skip('large data checksums', f'none of the {len(large)} files of large_data.sha256 is present in large_data/')
    return large


# ---------------------------------------------------------------- Proposition 5.2
def verify_classification(fr):
    h22 = json.load(open(P('data/classification/h22_certificate.json')))
    cnt = {int(k): v for k, v in h22['counts_by_distance'].items()}
    prod = math.prod(2 ** (2 * i + 1) + 1 for i in range(11))
    check('Prop 5.2 Step 1: 578,446 classes of length 22', sum(cnt.values()) == N22 == h22['total_classes'])
    check('Prop 5.2 Step 1: 377,014 of them with d = 6 and 723 with d = 8', cnt[6] == N22_D6 and cnt[8] == N22_D8)
    check('Prop 5.2 Step 1: mass of the length-22 list = prod_{i=0}^{10} (2^{2i+1}+1)',
          int(h22['counted_mass']) == prod == int(h22['target_mass']) and h22['remaining_mass'] == '0', str(prod))
    check('Prop 5.2 Step 3: 377,014 + 723 = 377,737 codes of length 22 with d >= 6', N22_D6 + N22_D8 == N_PARENTS)

    summ = json.load(open(P('data/classification/h24_summary.json')))
    ver = json.load(open(P('data/classification/h24_verify.json')))
    par = json.load(open(P('data/classification/h24_run_parameters.json')))
    ad = {int(k): v for k, v in summ['aut_distribution'].items()}
    check('Prop 5.2: aut_distribution of summary.json and of the independent check agree',
          ad == {int(k): v for k, v in ver['aut_distribution'].items()})
    check('Prop 5.2: 26,924,931 codes in the list', sum(ad.values()) == N_CLASSES == summ['classes_found_ge3'] == ver['classes'])
    mass = sum(c * (G24 // a) for a, c in ad.items())
    check('Prop 5.2 Step 3: sum over the list of 3^24 24!/|Mon(C)| (from |Mon| of every code) equals the stated mass',
          all(G24 % a == 0 for a in ad) and mass == MASS24 == int(summ['found_mass']) == int(ver['orbit_sum']), str(mass))
    check('Prop 5.2 Step 3: the recorded target 6 sum 3^22 22! N/|Mon| equals the stated mass',
          int(ver['target']) == int(par['target_mass']) == MASS24 and int(par['g24']) == G24)
    check('Prop 5.2: canonical keys pairwise different (recorded check)', ver['duplicate_keys'] == 0)
    check('Prop 5.2: N recomputed by a separate program for all 377,737 codes, no mismatch (recorded check)',
          ver['parents_with_recomputed_N'] == ver['parents_total'] == N_PARENTS and ver['recomputed_N_mismatches'] == 0)
    check('Prop 5.2: 2000 random codes rechecked by a separate program, all self-dual with d = 8 (recorded check)',
          ver['sample_size'] == 2000 and ver['sample_not_self_dual'] == 0 and ver['sample_distance_not_8'] == 0)
    ids = Counter()
    with lzma.open(P('data/classification/recomputed_parent_census.txt.xz'), 'rt') as f:
        for line in f:
            t = line.split()
            assert t[0] == 'N' and len(t) == 4
            ids[int(t[1])] += 1
    check('Prop 5.2: recomputed_parent_census has one line for each of the 377,737 codes of length 22',
          len(ids) == N_PARENTS and max(ids.values()) == 1 and sorted(ids) == list(range(1, N_PARENTS + 1)))

    st = json.load(open(P('data/classification/h24_stats_summary.json')))
    hist = {int(k): v for k, v in st['A8_hist'].items()}
    check('Prop 5.2: A8 ranges from 513 to 2277 over the list', min(hist) == 513 and max(hist) == 2277
          and sum(hist.values()) == N_CLASSES)
    top = [e for e in st['A8_ge_954'] if e[1] == 2277]
    gc = json.load(open(P('data/classification/h24_golay_check.json')))
    check('Prop 5.2: only one code attains A8 = 2277, namely list index 26,923,788 (g24 (x) F4, |Mon| = 734,469,120)',
          hist[2277] == 1 and top == [[GOLAY_INDEX, 2277, 734469120]] and gc['record_index'] == GOLAY_INDEX)
    sc_a8, sc_aut = Counter(), Counter()
    for (a8, aut_g, sc), c in fr['groups'].items():
        sc_a8[a8] += c * (2 - sc)
        sc_aut[aut_g // (1 + sc)] += c * (2 - sc)
    check('Prop 5.2: A8 and |Mon| of the first run (one code per conjugate pair) give back the A8 and |Mon| '
          'distributions of the whole list', dict(sc_a8) == hist and dict(sc_aut) == ad)



def verify_h22_list():
    """Step 1 of Proposition 5.2 and the right-hand side of Step 3, recomputed from the list of length 22."""
    ids, aut, dm, rows = [], [], [], []
    with lzma.open(P('data/classification/h22_codes.txt.xz'), 'rt') as f:
        for line in f:
            t = line.split()
            assert t[0] == 'P' and t[2] == '22' and t[3] == '11' and len(t) == 7 + 242
            ids.append(int(t[1]))
            aut.append(int(t[4]))
            dm.append(int(t[5]))
            rows.append(np.array(t[7:], dtype=np.uint8))
    G = np.stack(rows).reshape(-1, 11, 22)
    del rows
    check('Prop 5.2 Step 1: the list h22_codes has 578,446 codes, with increasing identifiers',
          len(ids) == N22 and all(a < b for a, b in zip(ids, ids[1:])) and int(G.max()) <= 3)
    # GF(4) = {0, 1, w, w^2} written 0, 1, 2, 3; Hermitian product sum x_i conj(y_i)
    mul = np.array([[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]], dtype=np.uint8)
    conj = np.array([0, 1, 3, 2], dtype=np.uint8)
    bad = 0
    for i in range(11):
        for j in range(i, 11):
            bad += int(np.bitwise_xor.reduce(mul[G[:, i, :], conj[G[:, j, :]]], axis=1).any())
    nz = G != 0
    lead = nz.argmax(axis=2)
    echelon = bool(nz.any(axis=2).all() and (np.diff(lead, axis=1) > 0).all())
    check('Prop 5.2 Step 1: every code of the list is Hermitian self-dual (11 independent rows in echelon form, '
          'pairwise Hermitian orthogonal)', bad == 0 and echelon)
    cnt = Counter(dm)
    check('Prop 5.2 Step 1: minimum weights in the list: 3,427 / 197,282 / 377,014 / 723 codes with d = 2 / 4 / 6 / 8',
          dict(cnt) == {2: 3427, 4: 197282, 6: N22_D6, 8: N22_D8})
    g22 = 3 ** 22 * math.factorial(22)
    prod = math.prod(2 ** (2 * i + 1) + 1 for i in range(11))
    mass = sum(Fraction(g22, a) for a in aut)
    check('Prop 5.2 Step 1: the sum of 3^22 22!/|Mon| over the list equals prod_{i=0}^{10} (2^{2i+1}+1)',
          mass == prod, str(prod))
    # canonical keys (first 16 hex digits of each), |Mon| and minimum weights recomputed with `hucensus canon`
    # (README, section 4).  Mode canon gives up at group orders above 10^15.  This happens for one code of the list,
    # the direct sum of 11 codes of length 2, which is checked here from its generator matrix.
    rec = {}
    with lzma.open(P('data/classification/h22_canon.tsv.xz'), 'rt') as f:
        for line in f:
            t = line.split()
            rec[int(t[0])] = (t[1], int(t[2]), int(t[3]))
    okc = len(rec) == N22 - 1 and len({v[0] for v in rec.values()}) == N22 - 1
    okc = okc and all(rec[i][1:] == (a, d) for i, a, d in zip(ids, aut, dm) if i in rec)
    check('Prop 5.2 Step 1: canonical forms recomputed for 578,445 codes of the list: pairwise different, |Mon| and '
          'minimum weight as in the list', okc)
    rest = [k for k, i in enumerate(ids) if i not in rec]
    big = 6 ** 11 * math.factorial(11)
    oks = len(rest) == 1
    if oks:
        k = rest[0]
        sup = [frozenset(np.flatnonzero(r).tolist()) for r in G[k]]
        oks = all(len(x) == 2 for x in sup) and len(frozenset().union(*sup)) == 22 and aut[k] == big and dm[k] == 2
        oks = oks and max(v[1] for v in rec.values()) < big
    check('Prop 5.2 Step 1: the remaining code is the direct sum of 11 codes of length 2, with |Mon| = 6^11 11! = '
          '14,481,697,524,940,800; every other code has a smaller group, so none is equivalent to it', oks)
    # right-hand side of the mass formula of Step 3: N of the j-th code with d >= 6 is line j of the census
    par = [k for k in range(len(ids)) if dm[k] >= 6]
    nval = {}
    with lzma.open(P('data/classification/recomputed_parent_census.txt.xz'), 'rt') as f:
        for line in f:
            t = line.split()
            nval[int(t[1])] = int(t[2])
    rhs = 6 * sum(Fraction(g22, aut[k]) * nval[j + 1] for j, k in enumerate(par))
    check('Prop 5.2 Step 3: 6 sum 3^22 22! N/|Mon| over the 377,737 codes of length 22 with d >= 6 equals the stated '
          'mass', len(par) == N_PARENTS == len(nval) and rhs == MASS24, str(rhs))
    okp, m = True, 0
    for line in open(P('data/extract/parents_extract.txt')):
        t = line.split()
        k = par[int(t[1]) - 1]
        okp &= int(t[2]) == aut[k] and int(t[4]) == nval[int(t[1])]
        okp &= np.array_equal(np.array(t[5:], dtype=np.uint8), G[k].ravel())
        m += 1
    check('Prop 5.2 Step 3: the numbering of the census is the order of the codes with d >= 6 in the list (matrix, '
          '|Mon| and N of the 40 codes of data/extract/parents_extract.txt)', okp and m == 40)


def verify_classes_bin():
    path = P('large_data', 'classes.bin')
    if not os.path.exists(path):
        skip('checks on the full list classes.bin', 'large_data/classes.bin not present')
        return
    mm = np.memmap(path, dtype=np.uint8, mode='r')
    n = len(mm) // 93
    a = mm.reshape(n, 93)
    idx = np.fromfile(P('data/extract/extract_index.u32'), dtype='<u4')
    ext = np.fromfile(P('data/extract/classes_extract.bin'), dtype=np.uint8).reshape(-1, 93)
    check('large data: the records of data/extract are the records of classes.bin at extract_index.u32',
          np.array_equal(a[idx.astype(np.int64)], ext))
    aut = np.ascontiguousarray(a[:, 16:20]).view('<u4').ravel()
    ua, ca = np.unique(aut, return_counts=True)
    summ = json.load(open(P('data/classification/h24_summary.json')))
    mass = sum(int(c) * (G24 // int(u)) for u, c in zip(ua.tolist(), ca.tolist()))
    check('large data: classes.bin has 26,924,931 records with d = 8, the recorded |Mon| distribution and the stated mass',
          n == N_CLASSES and bool((a[:, 20] == 8).all()) and mass == MASS24
          and {str(int(u)): int(c) for u, c in zip(ua, ca)} == summ['aut_distribution'])
    keys = np.sort(np.ascontiguousarray(a[:, :16]).view([('x', '>u8'), ('y', '>u8')]).ravel(), order=['x', 'y'])
    dup = int(np.count_nonzero((keys[1:]['x'] == keys[:-1]['x']) & (keys[1:]['y'] == keys[:-1]['y'])))
    check('large data: the canonical keys of classes.bin are pairwise different', dup == 0)


# ---------------------------------------------------------------- Section 5.2: Frobenius pairing
def load_bitmap(name):
    with lzma.open(P('data/pairing', name)) as f:
        b = np.frombuffer(f.read(), dtype=np.uint8)
    return np.unpackbits(b, bitorder='little')[:N_CLASSES].astype(bool)


def verify_pairing(large):
    in_reps, in_other = load_bitmap('reps_bitmap.bin.xz'), load_bitmap('reps_other_bitmap.bin.xz')
    reps = np.flatnonzero(in_reps).astype('<u4')
    other = np.flatnonzero(in_other).astype('<u4')
    sc = in_reps & in_other
    check('Sec 5.2: conjugation has 46,701 fixed points', int(sc.sum()) == N_SELFCONJ)
    check('Sec 5.2: 13,485,816 codes up to equivalence and conjugation (one code of each pair)',
          len(reps) == len(other) == N_REPS and bool((in_reps | in_other).all())
          and 2 * N_REPS - N_SELFCONJ == N_CLASSES)
    check('Sec 5.2: reps.u32 and reps_other.u32 rebuilt from the bitmaps have the recorded SHA-256',
          hashlib.sha256(reps.tobytes()).hexdigest() == large['pairing/reps.u32'][0]
          and hashlib.sha256(other.tobytes()).hexdigest() == large['pairing/reps_other.u32'][0])
    s = json.load(open(P('data/pairing/summary.json')))
    logs = [open(P('data/pairing', f'conj_{i}.log')).read().split() for i in range(8)]
    check('Sec 5.2: pairing summary and the eight logs of mode h24conj agree',
          s == {'classes': N_CLASSES, 'self_conjugate': N_SELFCONJ, 'pairs': (N_CLASSES - N_SELFCONJ) // 2,
                'representatives': N_REPS}
          and sum(int(t[4]) for t in logs) == N_CLASSES and sum(int(t[6]) for t in logs) == N_SELFCONJ,
          'stored keys rechecked: %d' % sum(int(t[10]) for t in logs))
    ppath = P('large_data/pairing/partner.u32')
    partner = None
    if os.path.exists(ppath):
        partner = np.fromfile(ppath, dtype='<u4')
        i = np.arange(N_CLASSES)
        check('large data: partner.u32 is an involution, and reps / reps_other are {i <= partner(i)} / {i >= partner(i)}',
              bool((partner[partner] == i).all()) and np.array_equal(reps, i[i <= partner]) and np.array_equal(other, i[i >= partner]))
    else:
        skip('pairwise check of partner.u32', 'large_data/pairing/partner.u32 not present')
    return reps, other, in_reps, sc, partner


# ---------------------------------------------------------------- Section 5.4: the first run
def read_reduced():
    cols = []
    with lzma.open(P('data/first_run/first_run_reduced.tsv.xz'), 'rb') as f:
        head = f.readline()
        assert head.startswith(b'# block\tindex\taut\tA8\tcodes_ab\tcodes_abc\taborted')
        rest = b''
        while True:
            chunk = f.read(1 << 26)
            if not chunk:
                break
            chunk = rest + chunk
            cut = chunk.rfind(b'\n') + 1
            rest = chunk[cut:]
            cols.append(np.fromstring(chunk[:cut].decode('ascii'), dtype=np.int64, sep=' ').reshape(-1, 7))
        assert not rest
    a = np.concatenate(cols)
    return {'block': a[:, 0], 'index': a[:, 1], 'aut': a[:, 2], 'a8': a[:, 3], 'ab': a[:, 4], 'abc': a[:, 5],
            'aborted': a[:, 6]}


def read_totals():
    rows = [l.rstrip('\n').split('\t') for l in open(P('data/first_run/first_run_block_totals.tsv')) if not l.startswith('#')]
    return rows


def verify_first_run(fr, reps, totals):
    nb = len(totals)
    lines = [int(r[1]) for r in totals]
    check('Sec 5.4: 6,742 blocks of 2000 codes and one block of 1816',
          nb == 6743 and [int(r[0]) for r in totals] == list(range(6743)) and lines[:-1] == [2000] * 6742 and lines[-1] == 1816)
    s = [sum(int(r[j]) for r in totals) for j in range(4, 13)]
    agg_text = open(P('data/first_run/AGGREGATE_20261129.txt')).read()
    agg = json.loads(agg_text[:agg_text.index('}') + 1])
    check('Sec 5.4: 5.91e13 nodes with four tetrads, 3.56e13 complete sextets, 2.28e10 pass their tests',
          f'{s[0]:.2e}' == '5.91e+13' and f'{s[2]:.2e}' == '3.56e+13' and f'{s[3]:.2e}' == '2.28e+10'
          and [s[0], s[1], s[2], s[3]] == [agg['four_tetrad_nodes'], agg['quadruple_tests'], agg['sextets'], agg['sextets_kept']],
          f'{s[0]} / {s[2]} / {s[3]}')
    core_hours = s[7] / 1000 / 3600
    check('Sec 5.4: the run took 2,246 core-hours (sum of the per-code times)',
          round(core_hours) == 2246 and abs(s[7] / 1000 - agg['seconds']) < 1, f'{core_hours:.1f}')
    check('Sec 5.4: 40,320 codes satisfying (a) and (b), none satisfying (c), no search aborted (block sums)',
          s[4] == CODES_AB and s[5] == 0 and s[6] == 0 and agg['codes_ab'] == CODES_AB and agg['codes_abc'] == 0)
    comb = hashlib.sha256(''.join(f'{r[14]}  ./{int(r[0]):05d}.txt\n' for r in totals).encode()).hexdigest()
    check('Sec 5.4: the SHA-256 of the 6,743 raw block files combine to the hash recorded at the end of the run',
          comb == 'aa98b6fa8da5d682843b675b7372dbf8d496ecbaaa0b8289cb7c44be11e808e9')

    n = len(fr['index'])
    check('Sec 5.4: every code of the list occurs exactly once in the output, in the order of reps.u32',
          n == N_REPS and np.array_equal(fr['index'], reps))
    bl = fr['block']
    ok = (np.array_equal(np.bincount(bl, minlength=nb), np.array(lines))
          and all(int(r[2]) == fr['index'][int(r[0]) * 2000] and int(r[3]) == fr['index'][int(r[0]) * 2000 + int(r[1]) - 1]
                  for r in totals)
          and np.array_equal(np.bincount(bl, weights=fr['ab'], minlength=nb).astype(np.int64), np.array([int(r[8]) for r in totals])))
    check('Sec 5.4: the per-code table agrees with the per-block totals', ok)
    nz = np.flatnonzero(fr['ab'])
    check('Sec 5.4: all 40,320 codes belong to g24 (x) F4; no code satisfies (c); nothing aborted (per-code table)',
          len(nz) == 1 and fr['index'][nz[0]] == GOLAY_INDEX and fr['ab'][nz[0]] == CODES_AB
          and not fr['abc'].any() and not fr['aborted'].any() and fr['a8'][nz[0]] == 2277)
    check('Sec 5.4: A8 of the searched codes ranges from 513 to 2277', fr['a8'].min() == 513 and fr['a8'].max() == 2277)
    hits = open(P('data/first_run/first_run_hits.txt')).read().splitlines()
    check('Sec 5.4: one HIT line, for g24 (x) F4 in block 6742', len(hits) == 1 and hits[0].startswith(f'6742\tHIT {GOLAY_INDEX} '))

    red, hit2, tot = make_first_run_tables.tables(P('data/first_run/raw'))
    want = {int(r[0]): '\t'.join(r) for r in totals}
    ok = all(want[int(t.split('\t')[0])] == t for t in tot) and len(tot) == 2
    for t in red:
        b, i, aut, a8, ab, abc, abo = (int(x) for x in t.split('\t'))
        k = int(np.searchsorted(fr['index'], i))
        ok &= (fr['index'][k], fr['aut'][k], fr['a8'][k], fr['ab'][k], fr['abc'][k], fr['aborted'][k], fr['block'][k]) == (i, aut, a8, ab, abc, abo, b)
    check('Sec 5.4: the raw blocks 00000 and 06742 give back their rows of the two tables', ok and hit2 == hits)

    log = open(P('data/first_run/logs/master.log')).read().splitlines()
    done = Counter(int(m.group(1)) for l in log for m in [re.match(r'\S+ block (\d+) done$', l)] if m)
    check('Sec 5.4: ten processes from 19 to 28 November 2026, every block finished once (master.log)',
          log[0] == '2026-11-19_01:15:49 START processes=10 representatives=13485816 blocks=6743 block_size=2000'
          and log[-1] == '2026-11-28_12:46:29 ALL_FINISHED' and sorted(done) == list(range(6743)) and max(done.values()) == 1)

    raw = P('large_data/first_run_out')
    if os.path.isdir(raw):
        red, hit2, tot = make_first_run_tables.tables(raw)
        ok = len(tot) == 6743 and tot == ['\t'.join(r) for r in totals] and hit2 == hits
        with lzma.open(P('data/first_run/first_run_reduced.tsv.xz'), 'rt') as f:
            ok &= f.read() == make_first_run_tables.HEADER_RED + '\n' + '\n'.join(red) + '\n'
        check('large data: the 6,743 raw block files give back the three tables of data/first_run byte for byte', ok)
    else:
        skip('recomputation from the raw first-run outputs', 'large_data/first_run_out/ not present')


# ---------------------------------------------------------------- McGuire's Tables 2 and 3
def mcguire_table(fr):
    # same output as scripts/mcguire/compare_mcguire_tables.py, from the grouped per-code data
    by_a8 = defaultdict(lambda: [0, 0, 0, 0, Fraction(0)])
    by_aut = defaultdict(lambda: [0, 0])
    for (a8, aut_g, sc), c in sorted(fr['groups'].items()):
        e = by_a8[a8]
        e[0] += c
        e[1] += sc * c
        e[2] += (aut_g > 3) * c
        e[3] += (2 - sc) * c
        e[4] += Fraction(c, aut_g)
        by_aut[aut_g][0] += c
        by_aut[aut_g][1] += sc * c
    out = [f'codes up to conjugation: {len(fr["a8"])}', 'A8 (beta) classes sc=1 |AutG|>3 monomial mass']
    total = [0, 0, 0, 0, Fraction(0)]
    for a8 in sorted(by_a8):
        e = by_a8[a8]
        out.append(f'{a8:5d} ({a8 // 9:3d}) {e[0]:10d} {e[1]:6d} {e[2]:7d} {e[3]:10d} {e[4]}')
        for i in range(5):
            total[i] += e[i]
    out.append(f'total {total[0]} {total[1]} {total[2]} {total[3]} {total[4]}')
    out.append(f'number of A8 values: {len(by_a8)}  mass equals McGuire (6): {total[4] == MCGUIRE_MASS}')
    out.append(f'|AutG| classes (sc=1); number of values: {len(by_aut)}')
    for g in sorted(by_aut):
        out.append(f'{g} {by_aut[g][0]} ({by_aut[g][1]})')
    return '\n'.join(out) + '\n', by_a8, by_aut


def digits(s):
    return re.sub(r'\s+', '', s)


def verify_mcguire(fr, preprint):
    text, by_a8, by_aut = mcguire_table(fr)
    rec = open(P('data/mcguire/compare_list_vs_mcguire_tables.txt')).read()
    check('Sec 5.2: the comparison table with McGuire\'s Tables 2 and 3 is recomputed exactly from the data', text == rec)
    tot = sum((e[4] for e in by_a8.values()), Fraction(0))
    check('Sec 5.2: the exact mass sum 1/|Aut_Gamma| of the list equals that of McGuire\'s Table 2', tot == MCGUIRE_MASS)
    ext = preprint
    if not os.path.exists(ext):
        skip('comparison with the text of McGuire\'s preprint', 'external/mcguire_2612.00471v1.txt not present; '
             'see scripts/mcguire/fetch_mcguire_preprint.sh')
        return
    lines = open(ext, encoding='utf-8').read().splitlines()
    i2 = next(k for k, l in enumerate(lines) if l.lstrip().startswith('Table 2:'))
    i3 = next(k for k, l in enumerate(lines) if l.lstrip().startswith('Table 3:'))
    t2 = [l for l in lines[i2:i3] if re.match(r'^\s+\d+ \(\s*\d+\)\s', l)]
    ours2 = [f'{a8}({a8 // 9})' + ''.join(str(x) for x in e[:4]) + str(e[4]) for a8, e in sorted(by_a8.items())]
    s3 = sorted(by_aut)
    ours3 = [''.join(f'{g}{by_aut[g][0]}({by_aut[g][1]})' for g in (s3[i], s3[i + 15], s3[i + 30])) for i in range(15)]
    t3 = [l for l in lines[i3:i3 + 30] if re.match(r'^\s+\d[\d ]*\d? +[\d ]+ \([\d ]+\)', l)][:15]
    check('Sec 5.2: the 27 rows of Table 2 and the 45 entries of Table 3 of the preprint equal ours (digits compared)',
          [digits(l) for l in t2] == ours2 and [digits(l) for l in t3] == ours3)


# ---------------------------------------------------------------- Section 5.4: the second program
def verify_second_run(fr, other, in_reps, partner):
    rows = [l.rstrip('\n').split('\t') for l in open(P('data/second_run/second_run_blocks.tsv')) if not l.startswith('#')]
    info = {int(r[0]): r for r in rows}
    lines_all, ok_sha, ok_idx = [], True, True
    with tarfile.open(P('data/second_run/second_run_out.tar.xz'), 'r:xz') as tar:
        members = [m for m in tar.getmembers() if m.isfile()]
        for m in members:
            b = int(m.name.split('/')[-1][:-4])
            data = tar.extractfile(m).read()
            ok_sha &= b in info and hashlib.sha256(data).hexdigest() == info[b][9] and len(data) == int(info[b][8])
            arr = np.array(data.split(), dtype=np.int64).reshape(-1, 3)
            ok_idx &= np.array_equal(arr[:, 0], other[b * 2000:b * 2000 + 2000])
            lines_all.append((b, arr))
    blocks = sorted(b for b, _ in lines_all)
    check('Sec 5.4 (second program): 1,730 block files with the recorded SHA-256',
          ok_sha and len(members) == len(rows) == 1730)
    check('Sec 5.4 (second program): blocks 0-9 (Apple M4 Max) and 5023-6742 (Apple M5 Pro), each the slice of reps_other',
          blocks == list(range(10)) + list(range(5023, 6743)) and ok_idx
          and {info[b][1] for b in range(10)} == {'Apple_M4_Max'} and {info[b][1] for b in range(5023, 6743)} == {'Apple_M5_Pro'})
    a = np.concatenate([arr for _, arr in sorted(lines_all, key=lambda x: x[0])])
    check('Sec 5.4 (second program): run on 3,459,816 codes, about a quarter of the list',
          len(a) == N_SECOND == 1729 * 2000 + 1816 and len(np.unique(a[:, 0])) == N_SECOND, f'{len(a) / N_REPS:.3f}')
    nz = np.flatnonzero(a[:, 1] | a[:, 2])
    check('Sec 5.4 (second program): it finds 40,320 codes (a)(b) and 0 codes (a)(b)(c) for g24 (x) F4 and nothing else',
          len(nz) == 1 and tuple(a[nz[0]]) == (GOLAY_INDEX, CODES_AB, 0))
    sc = in_reps[a[:, 0]]
    check('Sec 5.4 (second program): 9,367 of these codes are self-conjugate', int(sc.sum()) == N_SECOND_SELFCONJ)
    k = np.searchsorted(fr['index'], a[sc, 0])
    same = np.array_equal(fr['index'][k], a[sc, 0]) and np.array_equal(fr['ab'][k], a[sc, 1]) and np.array_equal(fr['abc'][k], a[sc, 2])
    # For a code i that is not self-conjugate, partner(i) is in reps.u32 and differs from the Golay index (which is
    # self-conjugate); the first run gives 0 0 for every such code, so agreement means that the second run gives 0 0.
    first_zero = set(np.asarray(fr['index'])[np.flatnonzero(fr['ab'] | fr['abc'])].tolist()) == {GOLAY_INDEX}
    nsc_zero = not (a[~sc, 1] | a[~sc, 2]).any()
    check('Sec 5.4 (second program): for each of these codes it gives the same numbers as the first program gives '
          'for the conjugate (self-conjugate codes compared directly)', same and first_zero and nsc_zero and bool(in_reps[GOLAY_INDEX]))
    if partner is not None:
        p = partner[a[:, 0]]
        k = np.searchsorted(fr['index'], p)
        check('large data: pair-by-pair comparison with partner.u32',
              np.array_equal(fr['index'][k], p) and np.array_equal(fr['ab'][k], a[:, 1]) and np.array_equal(fr['abc'][k], a[:, 2]))
    cf = open(P('data/second_run/COMPARE_FINAL_20261129.txt')).read()
    check('Sec 5.4 (second program): recorded comparison COMPARE_FINAL agrees with these numbers',
          f'second run: {N_SECOND} lines, {N_SECOND} distinct classes' in cf and f'pairs compared: {N_SECOND}' in cf
          and f'self-conjugate classes compared directly: {N_SECOND_SELFCONJ}' in cf and 'mismatches: 0' in cf
          and f'[({GOLAY_INDEX}, {CODES_AB}, 0)]' in cf and 'agree = True' in cf)
    sec = defaultdict(float)
    for r in rows:
        sec[r[1]] += float(r[3])
    ok = True
    for name in sorted(os.listdir(P('data/second_run/cross_machine_check'))):
        if not name.endswith('.txt'):
            continue
        b = int(name[:-4])
        x = np.array(open(P('data/second_run/cross_machine_check', name)).read().split(), dtype=np.int64).reshape(-1, 3)
        y = dict(lines_all)[b]
        ok &= len(x) == 50 and np.array_equal(x, y[:50])
    check('Sec 5.4 (second program): the Apple M4 Max build reproduces 8 x 50 lines of the Apple M5 Pro run', ok,
          'core-hours: ' + ', '.join(f'{k} {v / 3600:.0f}' for k, v in sorted(sec.items())))


# ---------------------------------------------------------------- Section 5.4: controls
def verify_controls(fr, reps):
    rows = [json.loads(l) for l in open(P('data/controls/golay_extend_golay_f4/golay_f4_8parts.jsonl')) if l.startswith('{')]
    five = np.sum([r['octad_through_five_contains'] for r in rows], axis=0)
    mat = [l.strip() for l in open(P('data/controls/golay_f4.txt')) if l.strip()]
    row1 = {c for c, x in enumerate(mat[0]) if x != '0'}
    octad = {0, 2, 4, 5, 6, 10, 11, 23}
    check('Sec 5.4 control: golay_extend on g24 (x) F4 (8 parts): 40,320 codes (a)(b), none (a)(b)(c)',
          len(rows) == 8 and sum(r['leaves_ab'] for r in rows) == CODES_AB and sum(r['solutions'] for r in rows) == 0
          and not any(r['aborted'] for r in rows) and {r['A8'] for r in rows} == {2277})
    first = int(five[10])
    check('Sec 5.4 control: with five points {0,2,4,5,6} of the weight-8 support {0,2,4,5,6,10,11,23}, the octad through '
          'the five points contains a given sixth point of this support (10, 11 or 23) for 5760 of the codes',
          row1 == octad and all(five[c] == CODES_AB for c in (0, 2, 4, 5, 6)) and all(five[c] == FIRST_KIND for c in (10, 11, 23))
          and all(five[c] == 6480 for c in range(24) if c not in octad) and first == FIRST_KIND)
    logs = [open(P('data/controls/cubic72_fc_golay_f4', f'part_{i}.log')).read().splitlines()[-1].split() for i in range(8)]
    leaves = sum(int(t[t.index('leaves') + 1]) for t in logs)
    summ = json.load(open(P('data/controls/cubic72_fc_golay_f4/summary.json')))
    check('Sec 5.4 control: 16*5760 + 3*34,560 = 195,840 = number of leaves of the earlier search (cubic72_fc, 8 parts)',
          16 * first + 3 * (CODES_AB - first) == LEAVES == leaves
          and all(t[0] == 'RESULT' and t[2] == str(GOLAY_INDEX) and t[t.index('solutions') + 1] == '0' and t[t.index('aborted') + 1] == '0' for t in logs)
          and sum(p['leaves'] for p in summ['parts']) == LEAVES, f'{leaves}')
    out = open(P('data/controls/order3_check_golay_f4/golay_f4.out')).read().split()
    err = open(P('data/controls/order3_check_golay_f4/golay_f4.err')).read()
    check('Sec 5.4 control: the second program on g24 (x) F4: 40,320 codes (a)(b), none (a)(b)(c)',
          out == ['0', str(CODES_AB), '0'] and 'supports=759,0,37996' in err)
    ge, chk = {}, {}
    ok = True
    for start in (100000, 3000000, 8000000, 13000000):
        g = [l.split() for l in open(P('data/controls/cmp300/golay_extend', f'ge_{start}.txt'))]
        c = [l.split() for l in open(P('data/controls/cmp300/order3_check', f'chk_{start}.txt'))]
        ok &= [int(t[0]) for t in g] == reps[start:start + 75].tolist() == [int(t[0]) for t in c]
        for t in g:
            ge[int(t[0])] = t
        for t in c:
            chk[int(t[0])] = t
    ok &= len(ge) == len(chk) == 300 and all((ge[i][7], ge[i][8]) == (chk[i][1], chk[i][2]) for i in ge)
    k = np.searchsorted(fr['index'], np.array(sorted(ge)))
    ok &= all([str(fr['index'][j]), str(fr['aut'][j]), str(fr['a8'][j])] + [str(fr['ab'][j]), str(fr['abc'][j]), str(fr['aborted'][j])]
              == ge[int(fr['index'][j])][0:3] + ge[int(fr['index'][j])][7:10] for j in k)
    check('Sec 5.4 control: on 300 codes the two programs agree before the long runs, and agree with the first run', ok)


def verify_planted():
    """Recorded reruns of the two planted-code controls (scripts/controls/record_planted.py)."""
    rows = [json.loads(l) for l in lzma.open(P('data/controls/planted/golay_extend_planted.jsonl.xz'), 'rt')]
    by = defaultdict(dict)
    for r in rows:
        by[r['index']][r['nplant']] = r
    ok = len(rows) == 2000 and len(by) == 500 and all(sorted(v) == [1, 2, 3, 4] for v in by.values())
    ok = ok and all(r['solutions'] == r['nplant'] and r['planted_found'] == 1 and not r['aborted'] for r in rows)
    check('Sec 5.4 control (recorded rerun): golay_extend on 500 codes with the first k of four planted Golay codes, '
          'k = 1, ..., 4: exactly k codes satisfy (a)-(c) and the k-th planted code is among them', ok,
          f'{len(rows)} runs')
    inst = [l.split() for l in open(P('data/controls/planted/order3_check_planted.tsv')) if not l.startswith('#')]
    ok = len(inst) == 300 and {(int(t[0]), int(t[1])) for t in inst} == {(1000 + j, k) for k in range(1, 7) for j in range(50)}
    ok = ok and all(int(t[2]) == 900000 + int(t[1]) and t[3] == t[4] == t[1] and t[5] == 'yes' for t in inst)
    check('Sec 5.4 control (recorded rerun): the second program finds exactly the planted codes in 300 instances '
          '(50 codes, 1 to 6 planted codes)', ok, f'{len(inst)} instances')


def main():
    preprint = P('external', 'mcguire_2612.00471v1.txt')
    if len(sys.argv) == 3 and sys.argv[1] == '--preprint':
        preprint = sys.argv[2]
    elif len(sys.argv) != 1:
        sys.exit('usage: python3 -I verify_outputs.py [--preprint TEXT_OF_MCGUIRE_PREPRINT]')
    large = verify_checksums()
    fr = read_reduced()
    pr = verify_pairing(large)
    reps, other, in_reps, sc, partner = pr
    fr['sc'] = sc[fr['index']].astype(np.int64)
    keys, counts = np.unique(np.stack([fr['a8'], fr['aut'] * (1 + fr['sc']), fr['sc']], axis=1), axis=0, return_counts=True)
    fr['groups'] = {tuple(int(x) for x in k): int(c) for k, c in zip(keys, counts)}
    verify_classification(fr)
    verify_h22_list()
    verify_classes_bin()
    verify_mcguire(fr, preprint)
    totals = read_totals()
    verify_first_run(fr, reps, totals)
    verify_second_run(fr, other, in_reps, partner)
    verify_controls(fr, reps)
    verify_planted()
    print(f'{len(FAILS)} check(s) failed' if FAILS else 'all checks passed')
    sys.exit(1 if FAILS else 0)


if __name__ == '__main__':
    main()
