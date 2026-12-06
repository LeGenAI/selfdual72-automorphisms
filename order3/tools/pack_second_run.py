#!/usr/bin/env python3
"""Pack the block outputs of the second program (order3_check) into data/second_run/.

usage: python3 -I tools/pack_second_run.py OUT_DIR RUN_DIR:LABEL [RUN_DIR:LABEL ...]

Each RUN_DIR is a run directory of scripts/second_run/master.sh (it holds out/BBBBB.txt and logs/blocks.log);
LABEL names the hardware it ran on (for example "Apple M4 Max").  The block ranges of the run directories must be
disjoint.  The script writes

  OUT_DIR/second_run_out.tar.xz   the files out/BBBBB.txt of all run directories, unchanged (owner and group are
                                  set to 0 and left unnamed; modification times are kept)
  OUT_DIR/second_run_blocks.tsv   per block: hardware, finishing time and summed seconds (from logs/blocks.log),
                                  number of lines, first and last class index, number of lines other than
                                  "index 0 0", size and SHA-256 of the file
"""
import hashlib
import io
import lzma
import os
import sys
import tarfile


def main():
    out = sys.argv[1]
    runs = [a.rsplit(':', 1) for a in sys.argv[2:]]
    files = {}
    for d, label in runs:
        log = {}
        for line in open(os.path.join(d, 'logs', 'blocks.log')):
            t = line.split()
            if len(t) >= 5 and t[1] == 'block' and t[3] == 'done':
                sec = [x.split('=')[1] for x in t if x.startswith('seconds=')][0]
                log[int(t[2])] = (t[0], sec)
        for name in sorted(os.listdir(os.path.join(d, 'out'))):
            if not name.endswith('.txt'):
                continue
            b = int(name[:-4])
            assert b not in files, ('block in two run directories', b)
            files[b] = (os.path.join(d, 'out', name), label) + log.get(b, ('-', '-'))
    rows = []
    with lzma.open(os.path.join(out, 'second_run_out.tar.xz'), 'wb', preset=9) as xz:
        with tarfile.open(fileobj=xz, mode='w', format=tarfile.PAX_FORMAT) as tar:
            for b in sorted(files):
                path, label, when, sec = files[b]
                data = open(path, 'rb').read()
                ti = tarfile.TarInfo('out/%05d.txt' % b)
                ti.size = len(data)
                ti.mtime = int(os.stat(path).st_mtime)
                ti.mode = 0o644
                ti.uid = ti.gid = 0
                ti.uname = ti.gname = ''
                tar.addfile(ti, io.BytesIO(data))
                lines = data.decode('ascii').splitlines()
                idx = [ln.split()[0] for ln in lines]
                nz = sum(1 for ln in lines if ln.split()[1:] != ['0', '0'])
                rows.append('\t'.join([str(b), label.replace(' ', '_'), when, sec, str(len(lines)), idx[0], idx[-1],
                                       str(nz), str(len(data)), hashlib.sha256(data).hexdigest()]))
    with open(os.path.join(out, 'second_run_blocks.tsv'), 'w') as f:
        f.write('# block\thardware\tfinished\tseconds\tlines\tfirst_index\tlast_index\tnonzero_lines\tbytes\tsha256\n')
        f.write('\n'.join(rows) + '\n')
    print(len(rows), 'blocks,', sum(int(r.split('\t')[4]) for r in rows), 'lines')


if __name__ == '__main__':
    main()
