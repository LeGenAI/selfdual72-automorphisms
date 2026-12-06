#!/usr/bin/env python3
"""Run the two planted-code controls of Section 5.4 and record their outputs.

usage (from the order3 folder, after make):  python3 -I scripts/controls/record_planted.py OUTDIR [NPROC]

First program (golay_extend): for each of the 500 codes at positions 0..499 of data/extract/classes_extract.bin
(the first 500 codes of block 0 of the first run) and for k = 1, 2, 3, 4, the program is run with the first k of four
random Golay codes planted (--plant 11 --nplant k; the random generator is seeded by the code, so the runs with
k = 1, ..., 4 plant nested sets).  The program reports the number of Golay codes satisfying (a), (b) (`leaves_ab`),
the number satisfying (a)-(c) (`solutions`) and whether the last planted code is among them (`planted_found`).
So "exactly the planted codes are found" means solutions = k and planted_found = 1 for k = 1, ..., 4.

Second program (order3_check): the 300 instances of its test log, positions 1000..1049 of the same file with
K = 1, ..., 6 planted codes and seed 900000 + K.  The program prints "position n_ab n_abc" and, on standard error,
planted_found=yes if every planted code was found.

Writes OUTDIR/golay_extend_planted.jsonl (2000 lines, the output lines of the program with the field "nplant" added
and the field "seconds" removed) and OUTDIR/order3_check_planted.tsv (300 lines).
"""
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BIN = os.path.join(HERE, 'bin')
EXTRACT = os.path.join(HERE, 'data', 'extract', 'classes_extract.bin')


def run(args):
    p = subprocess.run(['nice', '-n', '10', os.path.join(BIN, args[0])] + [str(a) for a in args[1:]],
                       capture_output=True, text=True)
    return p.returncode, p.stdout, p.stderr


def planted(first):
    out = []
    for k in (1, 2, 3, 4):
        rc, so, se = run(['golay_extend', '--classes', EXTRACT, '--index', first, '--count', 5, '--order',
                          '--plant', 11, '--nplant', k])
        assert rc == 0, se
        for line in so.splitlines():
            d = json.loads(line)
            d.pop('seconds')
            out.append(dict(nplant=k, **d))
    return out


def planted3(job):
    pos, k, seed = job
    rc, so, se = run(['order3_check', '--classes', EXTRACT, '--index', pos, '--plant', k, '--seed', seed])
    assert rc == 0, se
    t = so.split()
    return pos, k, seed, int(t[1]), int(t[2]), 'yes' if 'planted_found=yes' in se else 'no'


def main():
    outdir = sys.argv[1]
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    os.makedirs(outdir, exist_ok=True)
    with ThreadPoolExecutor(nproc) as ex:
        res = [d for part in ex.map(planted, range(0, 500, 5)) for d in part]
    res.sort(key=lambda d: (d['index'], d['nplant']))
    with open(os.path.join(outdir, 'golay_extend_planted.jsonl'), 'w') as f:
        for d in res:
            f.write(json.dumps(d) + '\n')
    good = sum(d['solutions'] == d['nplant'] and d['planted_found'] == 1 and not d['aborted'] for d in res)
    print(f'golay_extend: {len(res)} runs ({len(set(d["index"] for d in res))} codes, k = 1..4), {good} with exactly '
          'the planted codes', flush=True)
    jobs = [(1000 + j, k, 900000 + k) for k in range(1, 7) for j in range(50)]
    with ThreadPoolExecutor(nproc) as ex:
        res3 = list(ex.map(planted3, jobs))
    with open(os.path.join(outdir, 'order3_check_planted.tsv'), 'w') as f:
        f.write('# position\tK\tseed\tn_ab\tn_abc\tplanted_found\n')
        for r in res3:
            f.write('\t'.join(str(x) for x in r) + '\n')
    good3 = sum(r[3] == r[4] == r[1] and r[5] == 'yes' for r in res3)
    print(f'order3_check: {len(res3)} instances, {good3} with exactly the planted codes', flush=True)
    sys.exit(0 if good == len(res) == 2000 and good3 == len(res3) == 300 else 1)


if __name__ == '__main__':
    main()
