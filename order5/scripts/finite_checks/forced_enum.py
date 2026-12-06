"""Exact checks for the order-5 reduction note.
(a) weight enumerator of an extremal Type II [72,36,16] code (Gleason), A16 mod 5;
(b) the weight enumerator of the residual D = {x in C : x_S = 0}|_T for a weight-16 word c with support S:
    D is doubly even, contains 1, and D^perp has minimum weight >= 8; these conditions alone determine W_D;
(c) cross-check A16(D), A20(D) with the block-intersection equations of the 5-(72,16,lambda) design."""
from fractions import Fraction as Fr
from math import comb
import sympy as sp

# (a) Gleason: W = sum_j a_j g8^(9-3j) d24^j, g8 = x^8+14x^4y^4+y^8, d24 = x^4y^4(x^4-y^4)^4; choose a_j so A4..A12 = 0
x, y = sp.symbols('x y')
g8 = x**8 + 14*x**4*y**4 + y**8
d24 = x**4*y**4*(x**4 - y**4)**4
a = sp.symbols('a0:4')
W = sum(a[j]*g8**(9-3*j)*d24**j for j in range(4))
P = sp.Poly(sp.expand(W.subs(x, 1)), y)
co = lambda k: P.coeff_monomial(y**k)
sol = sp.solve([co(0)-1, co(4), co(8), co(12)], a)
Wc = sp.Poly(sp.expand(W.subs(sol).subs(x, 1)), y)
A72 = {k: int(Wc.coeff_monomial(y**k)) for k in range(0, 73) if Wc.coeff_monomial(y**k) != 0}
print("extremal [72,36,16] enumerator:", A72)
assert sum(A72.values()) == 2**36
print("A16 =", A72[16], " A16 mod 5 =", A72[16] % 5)

# (b) W_D from: A_0 = 1, symmetry A_w = A_{56-w}, support {0,16,20,...,40,56}, sum 2^21, B_2 = B_4 = B_6 = 0
n, k = 56, 21
def kraw(j, w, n=n):
    return sum((-1)**i * comb(w, i) * comb(n - w, j - i) for i in range(j + 1))
u = sp.symbols('u16 u20 u24 u28')
A = {0: 1, 56: 1, 16: u[0], 40: u[0], 20: u[1], 36: u[1], 24: u[2], 32: u[2], 28: u[3]}
eqs = [sum(A.values()) - 2**k] + [sum(A[w]*kraw(j, w) for w in A) for j in (2, 4, 6)]
s = sp.solve(eqs, u, dict=True)
print("W_D solution(s):", s)
M = sp.Matrix([[sp.diff(e, v) for v in u] for e in eqs]); print("Jacobian det:", M.det())
AD = {w: int(sp.sympify(A[w]).subs(s[0])) for w in A}
print("D enumerator:", dict(sorted(AD.items())))
B = {j: sp.Rational(sum(AD[w]*kraw(j, w) for w in AD), 2**k) for j in range(0, 57)}
print("D^perp enumerator (nonzero):", {j: int(B[j]) for j in B if B[j] != 0})
assert all(B[j] >= 0 and B[j] == int(B[j]) for j in B)

# (c) design equations for blocks of weight w meeting S in i points; lambda_j(w) = A_w C(w,j)/C(72,j)
def intersections(w, imax):
    unknowns = list(range(0, imax + 1, 2))
    ns = sp.symbols('n0:%d' % len(unknowns))
    rows = []
    for j in range(6):
        lam = Fr(A72[w] * comb(w, j), comb(72, j))
        rhs = comb(16, j) * lam - (1 if w == 16 else 0) * comb(16, j)   # remove S itself for w = 16
        rows.append(sum(comb(i, j) * ns[t] for t, i in enumerate(unknowns)) - sp.Rational(rhs.numerator, rhs.denominator))
    return unknowns, sp.solve(rows, ns, dict=True)
for w, imax in ((16, 8), (20, 10)):
    un, so = intersections(w, imax)
    print(f"weight {w}: intersections i in {un}: {so}")
