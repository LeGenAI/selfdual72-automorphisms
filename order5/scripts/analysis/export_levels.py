"""Export class files of the C5 chain engine as text lines "idx row0 row1 ..." (hex, engine nibble packing)."""
import struct, sys
def read(path):
    data = open(path, 'rb').read()
    assert data[:8] == b'C5CHAIN1'
    cnt = struct.unpack('<Q', data[8:16])[0]
    out = []
    for i in range(cnt):
        rec = data[16 + 56 * i: 16 + 56 * (i + 1)]
        n, j = rec[0], rec[1]
        rows = struct.unpack('<4Q', rec[8:40])[:j]
        out.append((n, j, rows))
    return out
if __name__ == '__main__':
    src, dst = sys.argv[1], sys.argv[2]
    with open(dst, 'w') as f:
        for i, (n, j, rows) in enumerate(read(src)):
            f.write(f"{i} " + " ".join(f"{r:x}" for r in rows) + "\n")
