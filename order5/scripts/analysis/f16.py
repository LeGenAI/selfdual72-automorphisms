"""F_16 = F_2[x]/(x^4+x^3+x^2+x+1), elements as 4-bit ints; vectors packed as in the engine (coordinate i at bits 4i)."""
def _mul(a, b):
    r = 0
    for i in range(4):
        if (b >> i) & 1: r ^= a << i
    for d in range(7, 3, -1):
        if (r >> d) & 1: r ^= 0x1F << (d - 4)
    return r
MUL = [[_mul(a, b) for b in range(16)] for a in range(16)]
INV = [0] + [next(b for b in range(1, 16) if MUL[a][b] == 1) for a in range(1, 16)]
def unpack(w, n): return [(w >> (4 * i)) & 15 for i in range(n)]
def rref_key(rows, n):
    """reduced row echelon form of the F_16-span of the packed rows: a canonical key of the subspace"""
    R = [unpack(r, n) for r in rows]
    out, piv_r = [], 0
    for c in range(n):
        p = next((i for i in range(piv_r, len(R)) if R[i][c]), None)
        if p is None: continue
        R[piv_r], R[p] = R[p], R[piv_r]
        iv = INV[R[piv_r][c]]
        R[piv_r] = [MUL[iv][v] for v in R[piv_r]]
        for i in range(len(R)):
            if i != piv_r and R[i][c]:
                f = R[i][c]; R[i] = [R[i][k] ^ MUL[f][R[piv_r][k]] for k in range(n)]
        piv_r += 1
    return tuple(tuple(r) for r in R[:piv_r])
