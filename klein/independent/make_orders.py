"""Turn the bases chosen by klein_search -choose (r-bit vectors in the
coordinates of the default t'-basis) into t'-vectors of D.

Usage: python3 -I make_orders.py CLSDIR ORDDIR OUT.json
"""
import glob
import json
import os
import sys


def main():
    clsdir, orddir, out = sys.argv[1], sys.argv[2], sys.argv[3]
    res = {}
    for path in sorted(glob.glob(os.path.join(orddir, "*.ord"))):
        tag = os.path.basename(path)[:-4]
        side = json.load(open(os.path.join(clsdir, tag + ".json")))
        old = side["tprime"]
        basis = [int(t, 16) for t in open(path).read().split()]
        assert len(basis) == len(old)
        new = []
        for b in basis:
            v = 0
            for i in range(len(old)):
                if (b >> i) & 1:
                    v ^= old[i]
            new.append(v)
        res[tag] = new
    json.dump(res, open(out, "w"))
    print("orders for", len(res), "classes")


if __name__ == "__main__":
    main()
