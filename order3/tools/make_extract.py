#!/usr/bin/env python3
"""Write the small extract of the class list used by the quick checks (data/extract/).

usage: python3 -I tools/make_extract.py CLASSES_BIN REPS_U32 REPS_OTHER_U32 PARTNER_U32 OUT_DIR

The four inputs are the large files of LARGE_DATA.md.  The extract holds whole 93-byte records of classes.bin
(key[16], |Aut| u32 LE, d u8, generator matrix 12 x 24 with 2 bits per entry), in this order:

  segment first_block0     reps.u32 entries 0 .. 1999            (block 0 of the first run)
  segment first_block6742  reps.u32 entries 13,484,000 .. end    (block 6742 of the first run, contains g24 x F4)
  segment cmp300           reps.u32 entries 100,000+i, 3,000,000+i, 8,000,000+i, 13,000,000+i, i < 75
                           (the 300 codes on which the two programs were compared before the long runs)
  segment second_block0    reps_other.u32 entries 0 .. 1999     (block 0 of the second run)
  segment partners         the conjugate partners of the first 20 codes of first_block0 that are not
                           self-conjugate

Written files: classes_extract.bin (the records), extract_index.u32 (class index of every record, u32 LE),
extract_partner.u32 (class index of the Frobenius conjugate of every record, from partner.u32), segments.tsv.
The programs address a record of the extract by its position; extract_index.u32 maps positions back to class
indices of the full list.
"""
import os
import sys

import numpy as np

R = 93


def main():
    cpath, rpath, opath, ppath, out = sys.argv[1:6]
    reps = np.fromfile(rpath, dtype='<u4')
    other = np.fromfile(opath, dtype='<u4')
    partner = np.fromfile(ppath, dtype='<u4')
    segs = [('first_block0', reps[0:2000]),
            ('first_block6742', reps[13484000:]),
            ('cmp300', np.concatenate([reps[s:s + 75] for s in (100000, 3000000, 8000000, 13000000)])),
            ('second_block0', other[0:2000])]
    b0 = reps[0:2000]
    nsc = b0[partner[b0] != b0][:20]
    segs.append(('partners', partner[nsc]))
    idx = np.concatenate([s for _, s in segs]).astype('<u4')
    with open(cpath, 'rb') as f, open(os.path.join(out, 'classes_extract.bin'), 'wb') as g:
        for i in idx:
            f.seek(int(i) * R)
            rec = f.read(R)
            assert len(rec) == R
            g.write(rec)
    idx.tofile(os.path.join(out, 'extract_index.u32'))
    partner[idx].astype('<u4').tofile(os.path.join(out, 'extract_partner.u32'))
    with open(os.path.join(out, 'segments.tsv'), 'w') as f:
        f.write('# segment\tfirst_position\tcount\tsource\n')
        src = {'first_block0': 'reps.u32[0:2000]', 'first_block6742': 'reps.u32[13484000:13485816]',
               'cmp300': 'reps.u32[100000:100075]+[3000000:3000075]+[8000000:8000075]+[13000000:13000075]',
               'second_block0': 'reps_other.u32[0:2000]',
               'partners': 'partner.u32 of the first 20 codes of first_block0 that are not self-conjugate'}
        pos = 0
        for name, s in segs:
            f.write(f'{name}\t{pos}\t{len(s)}\t{src[name]}\n')
            pos += len(s)
    print(len(idx), 'records')


if __name__ == '__main__':
    main()
