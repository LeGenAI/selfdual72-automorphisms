"""Rebuild the binary code C of length 2n from a solver solution (beta = sum x_t B_t) and check it."""
import json, sys
import numpy as np
_T = np.array([bin(i).count("1") for i in range(256)], dtype=np.int64)
def popcnt(a):
    return _T[a.astype(np.uint64).view(np.uint8).reshape(-1, 8)].sum(axis=1)
def popc(x): return bin(x).count("1")

def code_from_solution(side, x):
    n, K, F, Bs = side["n"], side["K"], side["F"], side["B"]
    beta = [0] * K
    for t, B in enumerate(Bs):
        if x[t]:
            beta = [a ^ b for a, b in zip(beta, B)]
    # lambda(f_i): s with s.f_j = beta_ij for all j. F systematic [I|M]: take s supported on the first K coords? s.f_j = s_j + s_rest.M_j.
    # simplest: s = sum_j beta_ij e_j on the first K coordinates (s.f_j = beta_ij since f_j has identity part e_j and s has no other support)
    gens = []
    for i in range(K):
        s = beta[i]                              # bits j < K
        gens.append(s | ((s ^ F[i]) << n))       # (s, s + f_i)
        gens.append(F[i] | (F[i] << n))          # (f_i, f_i)
    return gens

def check(gens, N2, d):
    piv = []
    for g in gens:
        for p, b in piv:
            if g >> p & 1: g ^= b
        if g: piv.append((g.bit_length() - 1, g))
    dim = len(piv)
    so = all(popc(a & b) % 2 == 0 for a in gens for b in gens)
    de = all(popc(a) % 4 == 0 for a in gens)
    words = np.zeros(1, dtype=np.uint64)
    for g in gens if N2 <= 64 else []:
        pass
    mind = None
    if dim <= 26 and N2 <= 64:
        basis = [b for _, b in piv]
        words = np.zeros(1, dtype=np.uint64)
        for b in basis:
            words = np.concatenate([words, words ^ np.uint64(b)])
        mind = int(popcnt(words[1:]).min())
    return dim, so, de, mind

if __name__ == "__main__":
    side = json.load(open(sys.argv[1]))
    d = int(sys.argv[3])
    sols = [list(map(int, l.split()[1:])) for l in open(sys.argv[2]) if l.startswith("SOLUTION")]
    res = {}
    for x in sols:
        r = check(code_from_solution(side, x), 2 * side["n"], d)
        res[r] = res.get(r, 0) + 1
    print("solutions:", len(sols), "-> (dim, self-orth, doubly-even, min dist):", res)
