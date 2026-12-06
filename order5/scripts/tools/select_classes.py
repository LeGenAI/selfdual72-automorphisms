#!/usr/bin/env python3
"""Extract selected classes from a class file of the engine (format C5CHAIN1, optionally xz-compressed).

usage: select_classes.py IN(.bin|.bin.xz) OUT_PREFIX IDX [IDX ...]
       select_classes.py IN(.bin|.bin.xz) OUT_PREFIX --all

Writes
  OUT_PREFIX.bin   a class file with the selected records, copied byte for byte, in the order given
                   (the engine reports a class by its position in this file: 0, 1, 2, ...);
  OUT_PREFIX.txt   one line "IDX row0 row1 ..." per record (rows in hex, coordinate i in bits 4i..4i+3), the input
                   format of c5_independent_check; IDX is the index in the input file;
  OUT_PREFIX.idx   the selected indices, one per line (position in OUT_PREFIX.bin -> index in the input file).

Record layout (56 bytes, little endian): n (1 byte), j (1 byte), 6 bytes padding, 4 rows of 8 bytes (only the first
j are used), 16 bytes canonical hash.  The file starts with the 8-byte magic C5CHAIN1 and an 8-byte record count.
"""
import lzma
import struct
import sys

MAGIC = b"C5CHAIN1"
REC = 56


def read_class_file(path):
    data = lzma.open(path).read() if path.endswith(".xz") else open(path, "rb").read()
    if data[:8] != MAGIC:
        raise SystemExit(f"{path}: not a class file")
    cnt = struct.unpack("<Q", data[8:16])[0]
    if len(data) != 16 + REC * cnt:
        raise SystemExit(f"{path}: size does not match the record count")
    return data, cnt


def rows_of(rec):
    n, j = rec[0], rec[1]
    rows = struct.unpack("<4Q", rec[8:40])[:j]
    return n, j, rows


def main():
    if len(sys.argv) < 4:
        raise SystemExit(__doc__)
    src, prefix = sys.argv[1], sys.argv[2]
    data, cnt = read_class_file(src)
    idx = list(range(cnt)) if sys.argv[3] == "--all" else [int(a) for a in sys.argv[3:]]
    recs = []
    for i in idx:
        if not 0 <= i < cnt:
            raise SystemExit(f"index {i} out of range (file has {cnt} classes)")
        recs.append(data[16 + REC * i: 16 + REC * (i + 1)])
    with open(prefix + ".bin", "wb") as f:
        f.write(MAGIC + struct.pack("<Q", len(recs)) + b"".join(recs))
    with open(prefix + ".txt", "w") as f:
        for i, rec in zip(idx, recs):
            n, j, rows = rows_of(rec)
            f.write(f"{i} " + " ".join(f"{r:x}" for r in rows) + "\n")
    with open(prefix + ".idx", "w") as f:
        f.write("".join(f"{i}\n" for i in idx))
    print(f"{len(recs)} of {cnt} classes -> {prefix}.bin, {prefix}.txt, {prefix}.idx")


if __name__ == "__main__":
    main()
