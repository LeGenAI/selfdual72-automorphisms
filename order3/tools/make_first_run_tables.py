#!/usr/bin/env python3
"""Derive the compact tables of data/first_run/ from the raw block outputs of the first program.

usage: python3 -I tools/make_first_run_tables.py RAW_OUT_DIR OUT_DIR

RAW_OUT_DIR holds the 6,743 files 00000.txt .. 06742.txt written by scripts/first_run/run_block.sh (one line per
code: index |Aut| A8 four_tetrad_nodes quadruple_tests sextets sextets_kept codes_ab codes_abc aborted seconds,
see the --brief option of src/golay_extend.cpp; plus a line starting with HIT for a code with codes_ab > 0).
The raw files are listed in LARGE_DATA.md.  This script writes

  OUT_DIR/first_run_reduced.tsv      block index |Aut| A8 codes_ab codes_abc aborted, one line per code, in the
                                     order of the raw files (fields 1, 2, 3, 8, 9, 10 of the raw lines unchanged)
  OUT_DIR/first_run_hits.txt         the HIT lines, unchanged, each preceded by its block number
  OUT_DIR/first_run_block_totals.tsv per block: number of lines, first and last index, the sums of the numeric
                                     fields 4-10, the sum and maximum of the seconds (in milliseconds; the raw
                                     field has three decimals), and the size and SHA-256 of the raw file

Running it on the archived raw files reproduces these three files byte for byte; verify_outputs.py does the same
in memory when the raw files are present.
"""
import hashlib
import os
import sys


def ms(s):
    a, b = s.split('.')
    assert len(b) == 3
    return int(a) * 1000 + int(b)


def tables(raw_dir):
    names = sorted(f for f in os.listdir(raw_dir) if f.endswith('.txt'))
    red, hits, tot = [], [], []
    for name in names:
        b = int(name[:-4])
        data = open(os.path.join(raw_dir, name), 'rb').read()
        h = hashlib.sha256(data).hexdigest()
        n = first = last = None
        sums = [0] * 7
        sms = mx = 0
        n = 0
        for line in data.decode('ascii').splitlines():
            if line.startswith('HIT'):
                hits.append(f'{b}\t{line}')
                continue
            t = line.split()
            assert len(t) == 11, (name, line)
            red.append('\t'.join([str(b), t[0], t[1], t[2], t[7], t[8], t[9]]))
            if first is None:
                first = t[0]
            last = t[0]
            for j in range(7):
                sums[j] += int(t[3 + j])
            m = ms(t[10])
            sms += m
            mx = max(mx, m)
            n += 1
        tot.append('\t'.join([str(b), str(n), first, last] + [str(x) for x in sums] + [str(sms), str(mx), str(len(data)), h]))
    return red, hits, tot


HEADER_RED = '# block\tindex\taut\tA8\tcodes_ab\tcodes_abc\taborted'
HEADER_TOT = ('# block\tlines\tfirst_index\tlast_index\tfour_tetrad_nodes\tquadruple_tests\tsextets\tsextets_kept'
              '\tcodes_ab\tcodes_abc\taborted\tmilliseconds\tmax_milliseconds\tbytes\tsha256')


def main():
    raw_dir, out = sys.argv[1], sys.argv[2]
    red, hits, tot = tables(raw_dir)
    with open(os.path.join(out, 'first_run_reduced.tsv'), 'w') as f:
        f.write(HEADER_RED + '\n' + '\n'.join(red) + '\n')
    with open(os.path.join(out, 'first_run_hits.txt'), 'w') as f:
        f.write('\n'.join(hits) + '\n')
    with open(os.path.join(out, 'first_run_block_totals.tsv'), 'w') as f:
        f.write(HEADER_TOT + '\n' + '\n'.join(tot) + '\n')
    print(len(red), 'lines,', len(hits), 'HIT lines,', len(tot), 'blocks')


if __name__ == '__main__':
    main()
