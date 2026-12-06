"""Write the class files for the 119 classes (D, tau-bar) at length 72.

Usage: python3 -I write_classes.py data/classes36.json OUTDIR [code:class ...]
         [--order ORDERS.json]
Each class gets OUTDIR/c<code>_k<class>.cls (input of klein_search) and a
sidecar .json with D, tau, the t'-basis and Z, from which every check rebuilds
the same coordinates.  With --order, the t'-basis for a class is taken from
ORDERS.json (written by make_orders.py from klein_search -choose); otherwise
u_1..u_p, z_1..z_q.
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from klein_prep import CodeData, KleinClass, write_class_file  # noqa: E402


def main():
    src, outdir = sys.argv[1], sys.argv[2]
    rest = sys.argv[3:]
    orders = {}
    if "--order" in rest:
        i = rest.index("--order")
        orders = json.load(open(rest[i + 1]))
        rest = rest[:i] + rest[i + 2:]
    want = set(rest)
    os.makedirs(outdir, exist_ok=True)
    data = json.load(open(src))
    for code in data:
        sel = [cl for cl in code["classes"]
               if not want or "%d:%d" % (code["index"], cl["class_index"]) in want]
        if not sel:
            continue
        # Lemma 4.2: weights 8, 10, 12 (weight 14 is implied by double evenness)
        cd = CodeData(code["rows"], 36, 16, cond_weights=(8, 10, 12))
        for cl in sel:
            t0 = time.time()
            tag = "c%02d_k%d" % (code["index"], cl["class_index"])
            tprime = orders.get(tag)
            kc = KleinClass(cd, cl["tau"], tprime=tprime)
            Z = cl["Z"]
            nw = write_class_file(kc, os.path.join(outdir, tag + ".cls"), Z)
            side = {"tag": tag, "code": code["index"], "class_index": cl["class_index"],
                    "D_basis": code["rows"], "tau": cl["tau"], "tprime": kc.t,
                    "r": kc.r, "a": kc.a_dim, "one_pos": kc.one_pos, "dimN_S": kc.dimN_S,
                    "Z_order": len(Z), "words": nw}
            json.dump(side, open(os.path.join(outdir, tag + ".json"), "w"))
            print("%s r=%d a=%d one_pos=%d |Z|=%d words=%d (%.1fs)" % (
                tag, kc.r, kc.a_dim, kc.one_pos, len(Z), nw, time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
