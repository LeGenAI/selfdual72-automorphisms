"""Generic dimension count of the forms, without the (S, M) parametrisation.

For each class: unknowns = the 171 entries G_ij (i<=j) of a symmetric Gram
matrix in the basis of D read from the file.  Equations: tau-invariance
G(tau b_i, tau b_j) = G(b_i, b_j) and (de) at every basis vector.  Report the
dimension of the solution space, the rank of (de), dim N inside it, and the
affine dimension modulo N.  Also report whether 1 lies in (1+tau)D.

Usage: python3 -I dim_check.py data/classes36.json 36
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf2 import rank, solve, express, perm_apply, wt, Echelon  # noqa: E402


def analyse(basis, tau, n):
    k = len(basis)
    pairs = [(i, j) for i in range(k) for j in range(i, k)]
    pidx = {}
    for t, (i, j) in enumerate(pairs):
        pidx[(i, j)] = t
        pidx[(j, i)] = t
    nunk = len(pairs)
    # coordinates of tau b_i in the basis
    tb = [express(perm_apply(tau, b), basis) for b in basis]
    assert all(c is not None for c in tb)

    def bil_mask(cx, cy):
        """mask over unknowns of G(x, y) for coordinate masks cx, cy"""
        m = 0
        for i in range(k):
            if (cx >> i) & 1:
                for j in range(k):
                    if (cy >> j) & 1:
                        m ^= 1 << pidx[(i, j)]
        return m

    eqs_inv = []
    for (i, j) in pairs:
        m = bil_mask(tb[i], tb[j]) ^ (1 << pidx[(i, j)])
        eqs_inv.append((m, 0))
    one = (1 << n) - 1
    c1 = express(one, basis)
    eqs_de = []
    for i in range(k):
        m = (1 << pidx[(i, i)]) ^ bil_mask(1 << i, c1)
        eqs_de.append((m, (wt(basis[i]) // 2) & 1))
    sol_inv = solve(eqs_inv, nunk)
    dim_inv = len(sol_inv[1])
    sol_all = solve(eqs_inv + eqs_de, nunk)
    assert sol_all is not None, "(de) inconsistent"
    dim_all = len(sol_all[1])
    # N forms
    orbits = sorted({(min(i, tau[i]), max(i, tau[i])) for i in range(n)})
    Nvecs = []
    for (o1, o2) in orbits:
        m = 0
        for (i, j) in pairs:
            bi, bj = basis[i], basis[j]
            val = (((bi >> o1) & (bj >> o1)) ^ ((bi >> o2) & (bj >> o2))) & 1
            if val:
                m |= 1 << pidx[(i, j)]
        Nvecs.append(m)
    # N inside the homogeneous solution space? check each satisfies the equations
    for m in Nvecs:
        for (e, b) in eqs_inv:
            assert (e & m).bit_count() % 2 == 0
        for (e, b) in eqs_de:
            assert (e & m).bit_count() % 2 == 0
    dimN = rank(Nvecs)
    # 1 in wD?
    ech = Echelon()
    for b in basis:
        ech.add(b ^ perm_apply(tau, b))
    one_in_wD = ech.contains(one)
    return dim_inv, dim_inv - dim_all, dimN, dim_all - dimN, one_in_wD


def main():
    data = json.load(open(sys.argv[1]))
    n = int(sys.argv[2])
    table = {}
    for code in data:
        for cl in code["classes"]:
            res = analyse(code["rows"], cl["tau"], n)
            key = (cl["r"],) + res
            table.setdefault(key, []).append((code["index"], cl["class_index"]))
            if not res[4]:
                print("code %d class %d: r=%d, 1 not in (1+tau)D, affine dim mod N = %d"
                      % (code["index"], cl["class_index"], cl["r"], res[3]))
    print("(r, dim tau-inv forms, rank (de), dim N, affine dim mod N, 1 in wD): #classes")
    for key in sorted(table):
        print(key, len(table[key]))


if __name__ == "__main__":
    main()
