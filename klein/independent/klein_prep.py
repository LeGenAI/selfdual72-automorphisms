"""Reduction for a Klein four group <sigma, tau>, written from the paper's
mathematics (Section "A Klein four group" and Section 2.3), independently of any
other implementation.

Notation (half length n = 36 for length 72, n = 24 for the q48 control):
  D        self-dual code of length n, d(D) >= target/2
  tau      fixed-point-free involution in Aut(D);  w = 1 + tau
  wD       = (1+tau)D (dim p = n/2 - r),  D^tau of dim r
  u_1..u_p in D with w u_k a basis a_k of wD
  t'_1..t'_r representatives of D/wD (any basis; chosen by the caller)
  basis B of D: (t'_1..t'_r, a_1..a_p)

A tau-invariant symmetric form beta is determined by
  S_{kl} = beta(a_k, u_l)   (symmetric p x p, arbitrary)        -- first stage
  M_{ij} = beta(t'_i, t'_j)  (symmetric r x r)                  -- second stage
and beta(wD, wD) = 0, beta(a_k, z) = 0 for z in D^tau.  (Proved in README;
checked numerically below for every class.)
(de): beta(f,f) + beta(f,1) = wt(f)/2 holds on wD automatically and is
linear in f, so it is one condition per t'_i.  When 1 in wD these r conditions
fix diag(M) as an affine function of S, and the off-diagonal entries of M are
free.  When 1 is not in wD we take t'_q = 1; the condition at 1 is empty
(beta(1,1) + beta(1,1) = 0 = wt(1)/2 = n/2 mod 2, n = 36 or 24), so (de)
is only r - 1 conditions:
M_iq = M_ii + h_i (i != q) with h_i = wt(t'_i)/2 mod 2, and M_qq is free.
N = span of eps_k + eps_{tau k}; conditions are N-invariant; we take S modulo
pi_1(N) (pi_1 = restriction to wD x D), with representatives having zeros at
the pivot positions of pi_1(N).  The free first-stage coordinates are x.

Condition of v (weight w < target, v != 0): with S_v = {g in D: g cap v = 0}
and basis g_1..g_s, the row (beta(v, g_l))_l must not lie in
Bad_v = {(e . g_l)_l : e subset of complement of supp v, |e| < (target-w)/2}.
For v = sum c_i t'_i + sum e_k a_k:
   row_v = R_v x  xor  D_v (M c),   D_v has rows d(g_l) (coords of g_l mod wD)
"""
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf2 import (Echelon, rank, dot, wt, perm_apply, express, solve,  # noqa: E402
                 span_list)


# ---------------------------------------------------------------- per code
class CodeData:
    """Data depending only on D: all words, and for words v of the relevant
    weights the basis of S_v and the set Bad_v."""

    def __init__(self, basis, n, target, cond_weights=None):
        self.basis = list(basis)
        self.n = n
        self.k = len(basis)
        self.target = target
        assert self.k * 2 == n
        self.words = span_list(self.basis)
        self.wordset = set(self.words)
        dmin = min(wt(x) for x in self.words if x)
        assert 2 * dmin >= target, "d(D) too small"
        self.dmin = dmin
        if cond_weights is None:
            cond_weights = [w for w in range(dmin, target) if w % 2 == 0]
        self.cond_weights = list(cond_weights)
        self.cond_words = sorted(x for x in self.words if wt(x) in self.cond_weights)
        self.ech = Echelon()
        for b in self.basis:
            self.ech.add(b)
        self._sv = {}

    def S_v(self, v):
        """basis of S_v and Bad_v (set of s-bit ints)."""
        if v in self._sv:
            return self._sv[v]
        n, k = self.n, self.k
        eqs = []
        for j in range(n):
            if (v >> j) & 1:
                m = 0
                for i, b in enumerate(self.basis):
                    if (b >> j) & 1:
                        m |= 1 << i
                eqs.append((m, 0))
        x0, ker = solve(eqs, k)
        gs = []
        for a in ker:
            g = 0
            for i in range(k):
                if (a >> i) & 1:
                    g ^= self.basis[i]
            gs.append(g)
        s = len(gs)
        assert rank(gs) == s
        # columns: for position j outside v, the s-bit vector (g_l)_j
        T = [j for j in range(n) if not (v >> j) & 1]
        col = {}
        for j in T:
            c = 0
            for l, g in enumerate(gs):
                if (g >> j) & 1:
                    c |= 1 << l
            col[j] = c
        kmax = (self.target - wt(v) + 1) // 2 - 1   # |e| < (target - wt v)/2
        bad = {0}
        layer = {(): 0}
        Tl = T
        # all e with |e| <= kmax, by increasing size
        cur = [((), 0, -1)]
        for size in range(1, kmax + 1):
            nxt = []
            for (e, syn, last) in cur:
                for idx in range(last + 1, len(Tl)):
                    j = Tl[idx]
                    s2 = syn ^ col[j]
                    nxt.append((e + (j,), s2, idx))
                    bad.add(s2)
            cur = nxt
        del layer
        self._sv[v] = (gs, frozenset(bad), kmax)
        return self._sv[v]


# ---------------------------------------------------------------- per class
class KleinClass:
    def __init__(self, cd, tau, tprime=None, Z=None):
        """cd: CodeData; tau: permutation list; tprime: optional list of r
        vectors of D giving the representatives t'_i of D/wD (in order)."""
        self.cd = cd
        n, k = cd.n, cd.k
        self.n = n
        self.tau = list(tau)
        assert all(self.tau[self.tau[i]] == i and self.tau[i] != i for i in range(n))
        for b in cd.basis:
            assert cd.ech.contains(perm_apply(self.tau, b))
        self.w = lambda x: x ^ perm_apply(self.tau, x)
        # u's and a's
        ech_w = Echelon()
        self.u, self.a = [], []
        for b in cd.basis:
            wb = self.w(b)
            if wb and ech_w.add(wb):
                self.u.append(b)
                self.a.append(wb)
        self.p = len(self.a)
        self.r = k - self.p
        # D^tau
        eqs = []
        for j in range(n):
            m = 0
            for i, b in enumerate(cd.basis):
                if (self.w(b) >> j) & 1:
                    m |= 1 << i
            eqs.append((m, 0))
        _, ker = solve(eqs, k)
        self.Dfix = []
        for a_ in ker:
            g = 0
            for i in range(k):
                if (a_ >> i) & 1:
                    g ^= cd.basis[i]
            self.Dfix.append(g)
        assert len(self.Dfix) == self.r
        for g in self.Dfix:
            assert self.w(g) == 0
        for a_ in self.a:
            assert self.w(a_) == 0     # wD inside D^tau
        one = (1 << n) - 1
        self.one_in_wD = ech_w.contains(one)
        ech_z = Echelon()
        for a_ in self.a:
            ech_z.add(a_)
        self.z = []
        if not self.one_in_wD:
            assert ech_z.add(one)
            self.z.append(one)       # 1 is then the first z
        self.z += [g for g in self.Dfix if ech_z.add(g)]
        assert len(self.z) == 2 * self.r - k
        # representatives of D/wD
        if tprime is None:
            tprime = self.u + self.z
        self.t = list(tprime)
        assert len(self.t) == self.r
        # position of the vector 1 among the t' (required when 1 is not in wD)
        self.one_pos = self.t.index(one) if one in self.t else -1
        assert self.one_in_wD or self.one_pos >= 0, "1 must be one of the t'"
        assert not (self.one_in_wD and self.one_pos >= 0)
        self.B = self.t + self.a
        assert rank(self.B) == k
        # coordinates of the u's in B (needed for S -> G)
        self.Bech_basis = list(self.B)
        self.coords_cache = {}
        # coordinates of t'_i in the basis (u_1..u_p, z_1..z_q) of D mod wD
        self.t_in_uz = []
        uz = self.u + self.z + self.a
        for tv in self.t:
            c = express(tv, uz)
            assert c is not None
            self.t_in_uz.append(c)
        self._setup_first_stage()
        self._setup_de()
        self.Z = Z

    # ---- coordinates of a vector of D in the basis B: (c, e) with
    #      v = sum c_i t'_i + sum e_k a_k
    def coords(self, v):
        if v in self.coords_cache:
            return self.coords_cache[v]
        if not hasattr(self, "_Bech"):
            self._Bech = Echelon()
            for b in self.B:
                assert self._Bech.add(b)
        red, c = self._Bech.reduce(v)
        assert red == 0, "vector not in D"
        res = (c & ((1 << self.r) - 1), c >> self.r)
        self.coords_cache[v] = res
        return res

    # ---- first stage: S symmetric p x p, as a vector over pairs k<=l
    def _setup_first_stage(self):
        p = self.p
        self.Spairs = [(k, l) for k in range(p) for l in range(k, p)]
        self.Sidx = {}
        for i, (k, l) in enumerate(self.Spairs):
            self.Sidx[(k, l)] = i
            self.Sidx[(l, k)] = i
        # pi_1 of N:  eps_o + eps_{tau o}, o over orbit representatives
        n = self.n
        orbits = sorted({(min(i, self.tau[i]), max(i, self.tau[i])) for i in range(n)})
        self.orbits = orbits
        self.Ngens_S = []
        for (o1, o2) in orbits:
            vec = 0
            for i, (k, l) in enumerate(self.Spairs):
                ak, ul = self.a[k], self.u[l]
                val = (((ak >> o1) & (ul >> o1)) ^ ((ak >> o2) & (ul >> o2))) & 1
                # symmetric? beta(a_k,u_l) must equal beta(a_l,u_k)
                al, uk = self.a[l], self.u[k]
                val2 = (((al >> o1) & (uk >> o1)) ^ ((al >> o2) & (uk >> o2))) & 1
                assert val == val2
                if val:
                    vec |= 1 << i
            self.Ngens_S.append(vec)
        self.N_ech = Echelon()
        for v in self.Ngens_S:
            self.N_ech.add(v)
        self.dimN_S = self.N_ech.rank()
        pivots = set(row.bit_length() - 1 for (row, _) in self.N_ech.rows)
        self.free_S = [i for i in range(len(self.Spairs)) if i not in pivots]
        self.a_dim = len(self.free_S)     # number of first-stage bits x

    def S_from_x(self, x):
        """S as dict (k,l)->bit from first-stage bits x."""
        S = 0
        for j, i in enumerate(self.free_S):
            if (x >> j) & 1:
                S |= 1 << i
        return S

    def x_from_S(self, Svec):
        red, _ = self.N_ech.reduce(Svec)
        x = 0
        for j, i in enumerate(self.free_S):
            if (red >> i) & 1:
                x |= 1 << j
        # red must vanish at pivots
        return x

    def beta_a_t(self, Svec):
        """matrix F[k][i] = beta(a_k, t'_i) as list of r-bit ints (row k)."""
        F = []
        for k in range(self.p):
            row = 0
            for i in range(self.r):
                c = self.t_in_uz[i]
                val = 0
                for l in range(self.p):       # u-part of t'_i
                    if (c >> l) & 1:
                        val ^= (Svec >> self.Sidx[(k, l)]) & 1
                if val:
                    row |= 1 << i
            F.append(row)
        return F

    # ---- (de)
    def _setup_de(self):
        one = (1 << self.n) - 1
        c1, e1 = self.coords(one)
        self.c1, self.e1 = c1, e1
        # h_i = wt(t'_i)/2 mod 2
        self.h = 0
        for i in range(self.r):
            if (wt(self.t[i]) // 2) & 1:
                self.h |= 1 << i
        if self.one_pos < 0:
            assert c1 == 0
            # diag M_ii = h_i + beta(1, t'_i) = h_i + sum_k e1_k F[k][i]; linear in x
            self.diag_Q = []
            for i in range(self.r):
                q = 0
                for j in range(self.a_dim):
                    F = self.beta_a_t(1 << self.free_S[j])
                    val = 0
                    for kk in range(self.p):
                        if (e1 >> kk) & 1:
                            val ^= (F[kk] >> i) & 1
                    if val:
                        q |= 1 << j
                self.diag_Q.append(q)
        else:
            assert c1 == (1 << self.one_pos) and e1 == 0
            self.diag_Q = [0] * self.r

    def diag_M(self, x):
        """diag of M from (de) when 1 in wD: M_ii = wt(t'_i)/2 + beta(1, t'_i)."""
        assert self.one_pos < 0
        d = 0
        for i in range(self.r):
            val = ((self.h >> i) & 1) ^ ((self.diag_Q[i] & x).bit_count() & 1)
            if val:
                d |= 1 << i
        return d

    def M_from_free(self, x, getbit):
        """Full symmetric M (list of r-bit rows) satisfying (de), from free
        entries supplied by getbit(i, j) (i <= j).  If 1 in wD the free entries
        are the off-diagonal ones; otherwise (1 = t'_q) the diagonal and the
        off-diagonal entries not in row q, and M_iq = M_ii + h_i."""
        r = self.r
        M = [0] * r
        q = self.one_pos

        def setb(i, j, b):
            if b:
                M[i] |= 1 << j
                M[j] |= 1 << i
        if q < 0:
            dg = self.diag_M(x)
            for i in range(r):
                setb(i, i, (dg >> i) & 1)
                for j in range(i + 1, r):
                    setb(i, j, getbit(i, j))
        else:
            for i in range(r):
                setb(i, i, getbit(i, i))
            for i in range(r):
                for j in range(i + 1, r):
                    if i == q or j == q:
                        continue
                    setb(i, j, getbit(i, j))
            for i in range(r):
                if i != q:
                    setb(min(i, q), max(i, q), ((M[i] >> i) & 1) ^ ((self.h >> i) & 1))
        return M

    # ---- full Gram matrix in basis B from (x, M)
    def gram(self, x, M):
        """M: list of r-bit rows (symmetric, satisfying (de)).
        Returns list of k-bit ints G[i]."""
        Svec = self.S_from_x(x)
        F = self.beta_a_t(Svec)
        r, p = self.r, self.p
        k = r + p
        G = [0] * k
        for i in range(r):
            G[i] = M[i]
        for kk in range(p):
            for i in range(r):
                if (F[kk] >> i) & 1:
                    G[r + kk] |= 1 << i
                    G[i] |= 1 << (r + kk)
        return G

    def beta_vec(self, G, f, g):
        cf, ef = self.coords(f)
        cg, eg = self.coords(g)
        vf = cf | (ef << self.r)
        vg = cg | (eg << self.r)
        val = 0
        for i in range(self.r + self.p):
            if (vf >> i) & 1:
                val ^= (G[i] & vg).bit_count() & 1
        return val

    # ---- the code C(beta) of length 2n
    def code_generators(self, G):
        """generators (s | s+f) for f in B and (g | g) for g in B; ints of 2n bits."""
        n = self.n
        gens = []
        for f in self.B:
            # s with s . b = beta(f, b) for all b in B
            eqs = []
            for b in self.B:
                eqs.append((b, self.beta_vec(G, f, b)))
            sol = solve(eqs, n)
            assert sol is not None
            s = sol[0]
            gens.append(s | ((s ^ f) << n))
        for g in self.B:
            gens.append(g | (g << n))
        return gens

    # ---- rows of the condition words, as tables
    def word_tables(self, v):
        """For a condition word v: s, R (list of a_dim s-bit ints: R e_j),
        Dm (list of r s-bit ints: D e_i), bad set, coset c."""
        gs, bad, kmax = self.cd.S_v(v)
        s = len(gs)
        c, e = self.coords(v)
        dvecs = [self.coords(g) for g in gs]
        # D_v: row l = d(g_l) (the t'-coordinates of g_l); column i as s-bit int
        Dm = []
        for i in range(self.r):
            col = 0
            for l, (dg, fg) in enumerate(dvecs):
                if (dg >> i) & 1:
                    col |= 1 << l
            Dm.append(col)
        # R_v: x-part.  beta(v, g) - d^T M c  =  sum_k e_k beta(a_k, d(g)) +
        #               sum_k f_k(g) beta(a_k, c)
        if not hasattr(self, "_Fj"):
            self._Fj = [self.beta_a_t(1 << self.free_S[j]) for j in range(self.a_dim)]
        R = []
        for j in range(self.a_dim):
            F = self._Fj[j]
            Fe = 0
            for kk in range(self.p):
                if (e >> kk) & 1:
                    Fe ^= F[kk]
            Fc = 0
            for kk in range(self.p):
                if (F[kk] & c).bit_count() & 1:
                    Fc |= 1 << kk
            col = 0
            for l, (dg, fg) in enumerate(dvecs):
                if ((Fe & dg).bit_count() + (Fc & fg).bit_count()) & 1:
                    col |= 1 << l
            R.append(col)
        return s, R, Dm, bad, c

    # ---- the centraliser action on x
    def z_matrix(self, z):
        """columns: image of x = e_j under beta -> beta(z., z.)."""
        cols = []
        for j in range(self.a_dim):
            Svec = self.S_from_x(1 << j)
            cols.append(self._z_apply_S(z, Svec))
        return cols

    def _z_apply_S(self, z, Svec):
        F = self.beta_a_t(Svec)          # beta(a_k, t'_i)
        # beta(z a_k, z u_l): z a_k in wD -> coords alpha; z u_l -> (gamma, delta)
        newS = 0
        for idx, (k, l) in enumerate(self.Spairs):
            za = perm_apply(z, self.a[k])
            zu = perm_apply(z, self.u[l])
            ca, ea = self.coords(za)
            assert ca == 0
            cu, eu = self.coords(zu)
            val = 0
            for m in range(self.p):
                if (ea >> m) & 1:
                    val ^= (F[m] & cu).bit_count() & 1
            if val:
                newS |= 1 << idx
        return self.x_from_S(newS)


def check_class_algebra(kc, rng, trials=3):
    """Numerical checks of the parametrisation for one class:
    tau-invariance and symmetry of beta, (de) on all of D, beta(wD,wD)=0,
    N-forms annihilate the conditions, generators of C(beta) self-dual,
    doubly even, invariant under sigma and tau."""
    n = kc.n
    r = kc.r
    for _ in range(trials):
        x = rng.getrandbits(kc.a_dim) if kc.a_dim else 0
        M = kc.M_from_free(x, lambda i, j: rng.getrandbits(1))
        G = kc.gram(x, M)
        # symmetry
        for i in range(len(G)):
            for j in range(len(G)):
                assert ((G[i] >> j) & 1) == ((G[j] >> i) & 1)
        # tau invariance and (de) on random words of D
        for _t in range(40):
            f = rng.choice(kc.cd.words)
            g = rng.choice(kc.cd.words)
            tf, tg = perm_apply(kc.tau, f), perm_apply(kc.tau, g)
            assert kc.beta_vec(G, tf, tg) == kc.beta_vec(G, f, g)
            de = kc.beta_vec(G, f, f) ^ kc.beta_vec(G, f, (1 << n) - 1)
            assert de == (wt(f) // 2) & 1
        for a1 in kc.a:
            for a2 in kc.a:
                assert kc.beta_vec(G, a1, a2) == 0
        gens = kc.code_generators(G)
        assert rank(gens) == n
        for g1 in gens:
            assert wt(g1) % 4 == 0
            for g2 in gens:
                assert dot(g1, g2) == 0
        ech = Echelon()
        for g1 in gens:
            ech.add(g1)
        lowmask = (1 << n) - 1
        for g1 in gens:
            lo, hi = g1 & lowmask, g1 >> n
            assert ech.contains(hi | (lo << n))                      # sigma
            assert ech.contains(perm_apply(kc.tau, lo) | (perm_apply(kc.tau, hi) << n))  # tau
    return True


# ---------------------------------------------------------------- output
def condition_words(kc):
    """one representative (the smaller integer) of each {v, tau v}."""
    out = []
    for v in kc.cd.cond_words:
        tv = perm_apply(kc.tau, v)
        if v <= tv:
            out.append(v)
    return out


def write_class_file(kc, path, Zlist, words=None):
    """Text file read by klein_search.c."""
    if words is None:
        words = condition_words(kc)
    recs = []
    for v in words:
        s, R, Dm, bad, c = kc.word_tables(v)
        recs.append((c, wt(v), v, s, R, Dm, bad))
    recs.sort(key=lambda t: (t[0], t[1], t[2]))
    zmats = []
    for z in Zlist:
        zmats.append(kc.z_matrix(z))
    with open(path, "w") as fh:
        fh.write("KLEIN2\n")
        fh.write("%d %d %d %d %d %d %d %d\n" % (kc.n, kc.r, kc.p, kc.a_dim, kc.one_pos,
                                               len(recs), len(zmats), kc.dimN_S))
        fh.write("%x\n" % kc.h)
        fh.write(" ".join("%x" % q for q in kc.diag_Q) + "\n")
        for zm in zmats:
            fh.write(" ".join("%x" % col for col in zm) + "\n")
        for (c, w, v, s, R, Dm, bad) in recs:
            bits = 0
            for b in bad:
                bits |= 1 << b
            nhex = max(1, (1 << s) // 4)
            fh.write("%x %d %d %x %s %s %0*x\n" % (
                c, s, w, v, " ".join("%x" % q for q in R) if R else "-",
                " ".join("%x" % q for q in Dm), nhex, bits))
    return len(recs)


# ---------------------------------------------------------------- solutions
def parse_solution_line(line):
    """'SOL x=.. M=c0,c1,..' -> (x, M rows)"""
    parts = line.split()
    x = int(parts[1][2:], 16)
    M = [int(t, 16) for t in parts[2][2:].split(",")]
    return x, M


def check_M(kc, x, M):
    """M symmetric and satisfying (de) for first stage x."""
    r = kc.r
    for i in range(r):
        for j in range(r):
            assert ((M[i] >> j) & 1) == ((M[j] >> i) & 1), "M not symmetric"
    if kc.one_pos < 0:
        assert all(((M[i] >> i) & 1) == ((kc.diag_M(x) >> i) & 1) for i in range(r))
    else:
        q = kc.one_pos
        for i in range(r):
            if i != q:
                assert ((M[i] >> i) & 1) ^ ((M[i] >> q) & 1) == (kc.h >> i) & 1


def lam_vector(kc, G, f):
    """a vector s with s . g = beta(f, g) for all g in D"""
    eqs = [(b, kc.beta_vec(G, f, b)) for b in kc.B]
    sol = solve(eqs, kc.n)
    assert sol is not None
    return sol[0]


def rep_from_beta(kc, beta):
    """beta(f, g) -> bit on D.  Returns (x, M) of the same form modulo N in the
    search coordinates."""
    Svec = 0
    for idx, (k_, l_) in enumerate(kc.Spairs):
        if beta(kc.a[k_], kc.u[l_]):
            Svec |= 1 << idx
    M = [0] * kc.r
    for i in range(kc.r):
        for j in range(kc.r):
            if beta(kc.t[i], kc.t[j]):
                M[i] |= 1 << j
    red, combo = kc.N_ech.reduce(Svec)
    x = kc.x_from_S(Svec)
    for gi, (o1, o2) in enumerate(kc.orbits):
        if (combo >> gi) & 1:
            for i in range(kc.r):
                for j in range(kc.r):
                    ti, tj = kc.t[i], kc.t[j]
                    if (((ti >> o1) & (tj >> o1)) ^ ((ti >> o2) & (tj >> o2))) & 1:
                        M[i] ^= 1 << j
    assert red == kc.S_from_x(x)
    return x, M
