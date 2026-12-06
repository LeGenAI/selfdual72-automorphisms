#!/usr/bin/env python3
"""Quick checks of the order-3 programs (Section 5 of the paper).  Called by run_quick_checks.sh after the build.

usage (from this folder):  python3 -I quick_checks.py [--extended]

Every check runs a program built from src/ (in bin/) on data of this folder and compares the result with a recorded
output or with a value stated in the paper.  Programs run one at a time under nice -n 10.  Prints PASS/FAIL per
check; exit status 1 if any check fails.  Run time about 3 minutes on an Apple M5 Pro.

--extended adds the long controls of README.md (several core-hours, see there); they use two processes at a time.

The programs address a code of data/extract/classes_extract.bin by its position in that file; the class index of
the full list is extract_index.u32[position] (see data/extract/segments.tsv).
"""
import os
import sys

os.environ.setdefault('OMP_NUM_THREADS', '1')
sys.dont_write_bytecode = True

import json
import lzma
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def P(*a):
    return os.path.join(HERE, *a)


sys.path.insert(0, P('scripts', 'classification'))
import verify_h24_classes as vh  # noqa: E402  (pure-Python GF(4) arithmetic, shares no code with the C++ programs)

BIN = P('bin')
EXTRACT = P('data', 'extract', 'classes_extract.bin')
IDX = np.fromfile(P('data', 'extract', 'extract_index.u32'), dtype='<u4')
PARTNER = np.fromfile(P('data', 'extract', 'extract_partner.u32'), dtype='<u4')
SEG = {}
for line in open(P('data', 'extract', 'segments.tsv')):
    if not line.startswith('#'):
        t = line.split('\t')
        SEG[t[0]] = (int(t[1]), int(t[2]))
GOLAY_INDEX = 26923788
GOLAY_POS = int(np.flatnonzero(IDX == GOLAY_INDEX)[0])
TMP = tempfile.mkdtemp(prefix='order3_quick_')
FAILS = []


def check(name, ok, detail='', t0=None):
    dt = f' ({time.time() - t0:.0f} s)' if t0 else ''
    print(('PASS ' if ok else 'FAIL ') + name + dt + (f'  [{detail}]' if detail else ''), flush=True)
    if not ok:
        FAILS.append(name)


def run(args, stdin=None):
    """run a program of bin/ under nice; returns (returncode, stdout, stderr)"""
    p = subprocess.run(['nice', '-n', '10', os.path.join(BIN, args[0])] + [str(a) for a in args[1:]],
                       capture_output=True, text=True)
    return p.returncode, p.stdout, p.stderr


def list_file(name, positions):
    path = os.path.join(TMP, name)
    np.asarray(positions, dtype='<u4').tofile(path)
    return path


def raw_first_run(block):
    """recorded lines of the first run (raw block file), HIT lines removed"""
    return [l.split() for l in open(P('data', 'first_run', 'raw', f'{block:05d}.txt')) if not l.startswith('HIT')]


def golay_extend_brief(positions):
    """golay_extend --brief on extract positions (consecutive); index field mapped to the class index"""
    out = []
    for start, count in runs_of(positions):
        rc, so, se = run(['golay_extend', '--classes', EXTRACT, '--index', start, '--count', count, '--order', '--brief'])
        assert rc == 0, se
        for l in so.splitlines():
            t = l.split()
            if t[0] == 'HIT':
                continue
            t[0] = str(IDX[int(t[0])])
            out.append(t)
    return out


def runs_of(positions):
    positions = list(positions)
    res, s = [], 0
    for i in range(1, len(positions) + 1):
        if i == len(positions) or positions[i] != positions[i - 1] + 1:
            res.append((positions[s], i - s))
            s = i
    return res


# ------------------------------------------------------------------------------------------------ the first program
def q_first_run_lines():
    t0 = time.time()
    s0, _ = SEG['first_block0']
    s1, _ = SEG['first_block6742']
    got = golay_extend_brief(list(range(s0, s0 + 30)) + list(range(s1, s1 + 30)))
    want = raw_first_run(0)[:30] + raw_first_run(6742)[:30]
    ok = len(got) == 60 and all(g[:10] == w[:10] for g, w in zip(got, want))
    check('Sec 5.4 first program: golay_extend reproduces the recorded lines of 60 codes of blocks 0 and 6742 '
          '(all fields except the time)', ok, t0=t0)


def q_cmp300():
    t0 = time.time()
    s, _ = SEG['cmp300']
    pos, want = [], []
    for g, start in enumerate((100000, 3000000, 8000000, 13000000)):
        rec = [l.split() for l in open(P('data', 'controls', 'cmp300', 'golay_extend', f'ge_{start}.txt'))]
        pos += list(range(s + 75 * g, s + 75 * g + 10))
        want += rec[:10]
    got = golay_extend_brief(pos)
    check('Sec 5.4 first program: golay_extend reproduces 40 of the recorded lines of the 300-code comparison',
          len(got) == 40 and all(a[:10] == b[:10] for a, b in zip(got, want)), t0=t0)


def q_golay_levels():
    t0 = time.time()
    rec = [json.loads(l) for l in open(P('data', 'controls', 'golay_extend_golay_f4', 'golay_f4_8parts.jsonl')) if l.startswith('{')]
    ok = len(rec) == 8
    for part in range(8):
        rc, so, se = run(['golay_extend', '--matrix', P('data', 'controls', 'golay_f4.txt'), '--five', '0,2,4,5,6',
                          '--levels', '--part', part, '--of', 8, '--stop', 5])
        d = json.loads(so)
        ok &= rc == 0 and d['A8'] == 2277 and d['A10'] == 0 and d['A12'] == 220248
        ok &= d['nodes_by_level'][:5] == rec[part]['nodes_by_level'][:5]
        ok &= d['candidates_by_level'][:4] == rec[part]['candidates_by_level'][:4]
    check('Sec 5.4 control: golay_extend on g24 (x) F4, 8 parts stopped at the complete sextets, reproduces the '
          'recorded node counts of the first four levels', ok, t0=t0)


def q_golay_record():
    t0 = time.time()
    rec = open(EXTRACT, 'rb').read()[93 * GOLAY_POS:93 * GOLAY_POS + 93]
    G = [[(rec[21 + (r * 24 + c) // 4] >> (2 * ((r * 24 + c) % 4))) & 3 for c in range(24)] for r in range(12)]
    rows = [sum(1 << c for c in range(24) if G[r][c]) for r in range(12)]
    weights = set()
    for m in range(1, 4096):
        v = 0
        for r in range(12):
            if m >> r & 1:
                v ^= rows[r]
        weights.add(bin(v).count('1'))
    binary = all(x in (0, 1) for r in G for x in r)
    check('Prop 5.2: the code with A8 = 2277 has a binary generator matrix spanning a [24,12,8] doubly-even code, '
          'so it is g24 (x) F4', binary and len(vh.pivots(G, 24)) == 12 and weights == {8, 12, 16, 24}, t0=t0)


def q_planted_golay_extend():
    t0 = time.time()
    s0, _ = SEG['first_block0']
    first, count, seed = s0 + 100, 8, 7
    res = {}
    for k in (1, 2, 3, 4):
        rc, so, se = run(['golay_extend', '--classes', EXTRACT, '--index', first, '--count', count, '--order',
                          '--plant', seed, '--nplant', k])
        res[k] = [json.loads(l) for l in so.splitlines()]
        assert rc == 0 and len(res[k]) == count, se
    ok = all(d['planted_found'] == 1 and d['solutions'] == k and d['leaves_ab'] == k and not d['aborted']
             for k in res for d in res[k])
    check(f'Sec 5.4 control: for {count} codes with four planted Golay codes, golay_extend finds exactly four codes '
          'satisfying (a)-(c), namely the planted ones', ok,
          'planted code j is found in the run with j planted codes, and planting more codes only enlarges the set of '
          'admissible codes', t0=t0)


# ------------------------------------------------------------------------------------------------ the second program
def diag(line):
    """diagnostic line of order3_check without the timing fields"""
    d = dict(x.split('=', 1) for x in line.split()[2:])
    return {k: v for k, v in d.items() if not k.endswith('seconds')}


def q_order3_check_cmp300():
    t0 = time.time()
    s, _ = SEG['cmp300']
    pos, want_out, want_err = [], [], []
    for g, start in enumerate((100000, 3000000, 8000000, 13000000)):
        out = [l.split() for l in open(P('data', 'controls', 'cmp300', 'order3_check', f'chk_{start}.txt'))]
        err = [l for l in open(P('data', 'controls', 'cmp300', 'order3_check', f'chk_{start}.err')) if l.startswith('# fast')]
        pos += list(range(s + 75 * g, s + 75 * g + 5))
        want_out += out[:5]
        want_err += err[:5]
    rc, so, se = run(['order3_check', '--classes', EXTRACT, '--list', list_file('cmp.u32', pos), '--from', 0, '--to', len(pos)])
    got_out = [[str(IDX[int(t[0])])] + t[1:] for t in (l.split() for l in so.splitlines())]
    got_err = [l for l in se.splitlines() if l.startswith('# fast')]
    ok = rc == 0 and got_out == want_out and len(got_err) == 20
    for g, w in zip(got_err, want_err):
        dg, dw = diag(g), diag(w)
        dg['index'] = str(IDX[int(dg['index'])])
        ok &= dg == dw
    check('Sec 5.4 second program: order3_check reproduces 20 recorded results and search statistics of the '
          '300-code comparison', ok, t0=t0)


def q_second_run_block0():
    t0 = time.time()
    s, _ = SEG['second_block0']
    with tarfile.open(P('data', 'second_run', 'second_run_out.tar.xz'), 'r:xz') as tar:
        want = tar.extractfile('out/00000.txt').read().decode().split('\n')[:20]
    rc, so, se = run(['order3_check', '--classes', EXTRACT, '--list', list_file('b0.u32', range(s, s + 20)), '--from', 0, '--to', 20])
    got = [' '.join([str(IDX[int(t[0])])] + t[1:]) for t in (l.split() for l in so.splitlines())]
    check('Sec 5.4 second program: order3_check reproduces the first 20 lines of block 0 of the second run', rc == 0 and got == want, t0=t0)


def q_planted_order3_check():
    t0 = time.time()
    s, _ = SEG['first_block0']
    ok, n = True, 0
    for pos in (s + 1000, s + 1001):
        for k in range(1, 7):
            rc, so, se = run(['order3_check', '--classes', EXTRACT, '--index', pos, '--plant', k, '--seed', 900000 + k])
            ok &= rc == 0 and so.split() == [str(pos), str(k), str(k)] and 'planted_found=yes' in se
            n += 1
    check(f'Sec 5.4 second program: finds the planted codes in {n} instances (1 to 6 planted codes)', ok, t0=t0)


# ------------------------------------------------------------------------------------------------ the classification
def q_h24stats():
    t0 = time.time()
    rc, so, se = run(['hucensus', 'h24stats', '--q', 2, '--d0', 0, '--in', EXTRACT])
    a = {}
    for l in so.splitlines():
        t = l.split()
        if t[0] == 'A':
            a[int(t[1])] = (int(t[2]), int(t[3]))
    ok = rc == 0 and len(a) == len(IDX) and f'D {len(IDX)}' in so
    s0, _ = SEG['first_block0']
    s1, _ = SEG['first_block6742']
    raw = raw_first_run(0) + raw_first_run(6742)
    pos = list(range(s0, s0 + 2000)) + list(range(s1, s1 + 1816))
    ok &= all(a[p] == (int(w[2]), int(w[1])) for p, w in zip(pos, raw))
    by_index = {int(IDX[p]): a[p] for p in a}
    ok &= all(by_index[int(PARTNER[p])] == a[p] for p in a if int(PARTNER[p]) in by_index)
    check('Prop 5.2: for all 6,136 codes of the extract mode h24stats confirms rank 12, Hermitian self-orthogonality '
          'and d = 8, and gives the recorded A8 and |Mon|', ok, t0=t0)


def q_h22_canon():
    """mode canon (canonical form, |Mon|, minimum weight) on 300 codes of the list of length 22"""
    t0 = time.time()
    want = {}
    with lzma.open(P('data', 'classification', 'h22_canon.tsv.xz'), 'rt') as f:
        for line in f:
            t = line.split()
            want[t[0]] = t[1:]
    lines = lzma.open(P('data', 'classification', 'h22_codes.txt.xz'), 'rt').read().splitlines()
    pick = [l.split() for l in lines[::len(lines) // 300][:300]]
    pick = [t for t in pick if t[1] in want]      # the one code that is not in the table is checked by verify_outputs.py
    inp, out = os.path.join(TMP, 'h22_in.txt'), os.path.join(TMP, 'h22_out.txt')
    with open(inp, 'w') as f:
        for t in pick:
            f.write('22 11 ' + ' '.join(t[7:]) + '\n')
    rc, so, se = run(['hucensus', 'canon', '--q', 2, '--in', inp, '--out', out])
    got = [l.split()[:6] for l in open(out)] if rc == 0 else []
    ok = len(got) == len(pick) == 300
    for t, g in zip(pick, got):
        ok &= g[0] == 'C' and g[2:4] == ['22', '11'] and [g[1][:16], g[4], g[5]] == want[t[1]] and g[4:6] == t[4:6]
    check('Prop 5.2 Step 1: for 300 codes of the list of length 22, mode canon gives the recorded canonical key '
          '(first 16 hex digits), |Mon| and minimum weight', ok, t0=t0)


def q_parents():
    """mode h24 (the extension step and the recomputation of N) on 40 codes of length 22"""
    t0 = time.time()
    shard = os.path.join(TMP, 'parents_q2.txt')
    with open(shard, 'w') as f:
        for line in open(P('data', 'extract', 'parents_extract.txt')):
            t = line.split()
            t[3] = '2'                       # two random admissible functionals per code
            f.write(' '.join(t) + '\n')
    kids = os.path.join(TMP, 'children.bin')
    p = subprocess.run(['nice', '-n', '10', os.path.join(BIN, 'hucensus'), 'h24', '--q', '2', '--fastkey', '--in', shard,
                        '--seed', '11'], stdout=open(kids, 'wb'), stderr=subprocess.PIPE, text=True, cwd=TMP)
    census = {}
    with lzma.open(P('data', 'classification', 'recomputed_parent_census.txt.xz'), 'rt') as f:
        for line in f:
            t = line.split()
            census[int(t[1])] = (int(t[2]), int(t[3]))
    got = [l.split() for l in p.stderr.splitlines() if l.startswith('N ')]
    ok = p.returncode == 0 and len(got) == 40 and all(census[int(t[1])] == (int(t[2]), int(t[3])) for t in got)
    ok &= all(census[int(l.split()[1])][0] == int(l.split()[4]) for l in open(P('data', 'extract', 'parents_extract.txt')))
    rc, so, se = run(['hucensus', 'h24stats', '--q', 2, '--in', kids])
    ok &= rc == 0 and 'D 80' in so
    detail = '80 codes of length 24, all Hermitian self-dual with d = 8'
    big = P('large_data', 'classes.bin')
    if os.path.exists(big):
        mm = np.memmap(big, dtype=np.uint8, mode='r').reshape(-1, 93)
        hi = np.ascontiguousarray(mm[:, :8]).view('>u8').ravel()
        order = np.argsort(hi)
        c = np.fromfile(kids, dtype=np.uint8).reshape(-1, 93)
        pos = np.searchsorted(hi[order], np.ascontiguousarray(c[:, :8]).view('>u8').ravel())
        inlist = sum(1 for j in range(len(c)) if pos[j] < len(order) and bytes(mm[order[pos[j]], :21]) == bytes(c[j, :21]))
        ok &= inlist == len(c)
        detail += f'; {inlist} of {len(c)} keys found in large_data/classes.bin'
    check('Prop 5.2: mode h24 on 40 codes of length 22 recomputes the recorded N and extends them to codes of the list',
          ok, detail, t0=t0)


def q_conjugates():
    t0 = time.time()
    out = os.path.join(TMP, 'conj.bin')
    rc, so, se = run(['hucensus_conj', 'h24conj', '--q', 2, '--fastkey', '--in', EXTRACT, '--out', out])
    d = np.fromfile(out, dtype=[('i', '<u4'), ('k', 'u1', (16,))])
    rec = np.fromfile(EXTRACT, dtype=np.uint8).reshape(-1, 93)
    own = (d['k'] == rec[:, :16]).all(axis=1)
    keys = {bytes(rec[j, :16]): int(IDX[j]) for j in range(len(IDX))}
    s, n = SEG['partners']
    b0 = [j for j in range(SEG['first_block0'][0], SEG['first_block0'][0] + 2000) if not own[j]][:n]
    ok = rc == 0 and len(d) == len(IDX) and np.array_equal(own, IDX == PARTNER)
    ok &= [keys.get(bytes(d['k'][j])) for j in b0] == [int(x) for x in IDX[s:s + n]] == [int(PARTNER[j]) for j in b0]
    ok &= 'stored keys rechecked 24' in se
    check('Sec 5.2: canonical keys of the conjugate codes (mode h24conj) give the recorded self-conjugacy of all '
          '6,136 codes and the recorded partners of 20 codes; 24 stored keys recomputed', ok, se.strip(), t0=t0)


def q_python_sample():
    t0 = time.time()
    data = open(EXTRACT, 'rb').read()
    pos = list(range(0, len(IDX), 307))[:20] + [GOLAY_POS]
    ok = True
    for p in pos:
        rec = data[93 * p:93 * p + 93]
        G = [[(rec[21 + (r * 24 + c) // 4] >> (2 * ((r * 24 + c) % 4))) & 3 for c in range(24)] for r in range(12)]
        ok &= len(vh.pivots(G, 24)) == 12 and not any(vh.herm(x, y) for x in G for y in G)
        ok &= vh.min_weight_upto(G, 24, 8) == 8
    check(f'Prop 5.2: pure-Python GF(4) check (scripts/classification/verify_h24_classes.py) of {len(pos)} codes: '
          'Hermitian self-dual with d = 8', ok, t0=t0)


# ------------------------------------------------------------------------------------------------ long controls
def q_extended():
    """long controls (README.md, "Extended checks"); two processes at a time"""
    t0 = time.time()
    rec = [json.loads(l) for l in open(P('data', 'controls', 'golay_extend_golay_f4', 'golay_f4_8parts.jsonl')) if l.startswith('{')]

    def part(i):
        rc, so, se = run(['golay_extend', '--matrix', P('data', 'controls', 'golay_f4.txt'), '--five', '0,2,4,5,6',
                          '--levels', '--part', i, '--of', 8])
        d = json.loads(so)
        return all(d[k] == rec[i][k] for k in rec[i] if k != 'seconds')
    with ThreadPoolExecutor(2) as ex:
        ok = all(ex.map(part, range(8)))
    check('extended: golay_extend on g24 (x) F4, all 8 parts, reproduces every recorded field (40,320 codes (a)(b), '
          'none (a)(b)(c))', ok, t0=t0)

    t0 = time.time()
    rc, so, se = run(['order3_check', '--matrix', P('data', 'controls', 'golay_f4.txt')])
    want = open(P('data', 'controls', 'order3_check_golay_f4', 'golay_f4.err')).read().splitlines()[0]
    check('extended: order3_check on g24 (x) F4 gives 0 40320 0 with the recorded search statistics',
          rc == 0 and so.split() == ['0', '40320', '0'] and diag(se.splitlines()[0]) == diag(want), t0=t0)

    t0 = time.time()
    logs = [open(P('data', 'controls', 'cubic72_fc_golay_f4', f'part_{i}.log')).read().splitlines()[-1].split() for i in range(8)]

    def cpart(i):
        rc, so, se = run(['cubic72_fc', 'run', '--classes', EXTRACT, '--index', GOLAY_POS, '--split', 9, i, 8])
        t = [l for l in so.splitlines() if l.startswith('RESULT')][0].split()
        return t[t.index('nodes'):t.index('seconds')] == logs[i][logs[i].index('nodes'):logs[i].index('seconds')]
    with ThreadPoolExecutor(2) as ex:
        ok = all(ex.map(cpart, range(8)))
    check('extended: the earlier search cubic72_fc on g24 (x) F4, 8 parts, reproduces the recorded nodes and the '
          '195,840 leaves', ok, t0=t0)

    t0 = time.time()
    s0, _ = SEG['first_block0']

    def planted(first):
        res = {}
        for k in (1, 2, 3, 4):
            rc, so, se = run(['golay_extend', '--classes', EXTRACT, '--index', first, '--count', 5, '--order',
                              '--plant', 11, '--nplant', k])
            res[k] = [json.loads(l) for l in so.splitlines()]
        return all(len(res[k]) == 5 and all(d['planted_found'] == 1 and d['solutions'] == k for d in res[k]) for k in res)
    with ThreadPoolExecutor(2) as ex:
        ok = all(ex.map(planted, range(s0, s0 + 500, 5)))
    check('extended: 500 codes with four planted Golay codes each: exactly the four planted codes are found', ok, t0=t0)

    t0 = time.time()

    def planted3(job):
        pos, k, seed = job
        rc, so, se = run(['order3_check', '--classes', EXTRACT, '--index', pos, '--plant', k, '--seed', seed])
        return rc == 0 and so.split() == [str(pos), str(k), str(k)] and 'planted_found=yes' in se
    jobs = [(s0 + 1000 + j, k, 900000 + k) for k in range(1, 7) for j in range(50)]
    with ThreadPoolExecutor(2) as ex:
        ok = all(ex.map(planted3, jobs))
    check('extended: order3_check finds the planted codes in 300 instances (positions 1000-1049 of block 0 with 1 to 6 '
          'planted codes)', ok, t0=t0)

    t0 = time.time()
    got = golay_extend_brief(range(s0, s0 + 2000))
    want = raw_first_run(0)
    check('extended: golay_extend reproduces all 2000 recorded lines of block 0 of the first run',
          len(got) == 2000 and all(g[:10] == w[:10] for g, w in zip(got, want)), t0=t0)


def main():
    extended = sys.argv[1:] == ['--extended']
    if sys.argv[1:] and not extended:
        sys.exit('usage: python3 -I quick_checks.py [--extended]')
    try:
        for q in (q_golay_record, q_python_sample, q_h24stats, q_h22_canon, q_parents, q_conjugates, q_first_run_lines,
                  q_cmp300,
                  q_golay_levels, q_planted_golay_extend, q_order3_check_cmp300, q_second_run_block0,
                  q_planted_order3_check):
            q()
        if extended:
            q_extended()
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print(f'{len(FAILS)} check(s) failed' if FAILS else 'all quick checks passed')
    sys.exit(1 if FAILS else 0)


if __name__ == '__main__':
    main()
