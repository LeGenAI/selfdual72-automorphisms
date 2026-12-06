"""Small GF(2) linear algebra on Python integers (bit i = coordinate i).

Written for this independent check; shares no code with any other program.
"""


def wt(x):
    return x.bit_count()


def dot(x, y):
    return (x & y).bit_count() & 1


class Echelon:
    """Incremental echelon form.  Each stored row remembers which input
    vectors (bit mask over insertion indices) it is the sum of."""

    def __init__(self):
        self.rows = []      # list of (vec, combo), pivot = highest bit of vec
        self.n_inserted = 0

    def reduce(self, v):
        combo = 0
        for (r, c) in self.rows:
            if (v >> (r.bit_length() - 1)) & 1:
                v ^= r
                combo ^= c
        return v, combo

    def add(self, v):
        """Insert v; return True if independent of the previous ones."""
        idx = self.n_inserted
        self.n_inserted += 1
        red, combo = self.reduce(v)
        if red == 0:
            return False
        combo ^= (1 << idx)
        # keep rows sorted by decreasing pivot; reduce is order sensitive only
        # through the pivots, which are distinct.
        p = red.bit_length()
        pos = 0
        while pos < len(self.rows) and self.rows[pos][0].bit_length() > p:
            pos += 1
        self.rows.insert(pos, (red, combo))
        return True

    def rank(self):
        return len(self.rows)

    def contains(self, v):
        return self.reduce(v)[0] == 0


def rank(vectors):
    e = Echelon()
    for v in vectors:
        e.add(v)
    return e.rank()


def independent_subset(vectors):
    e = Echelon()
    out = []
    for v in vectors:
        if e.add(v):
            out.append(v)
    return out


def express(v, basis):
    """Coefficient mask c with sum_{i in c} basis[i] = v, or None.
    basis must be linearly independent."""
    e = Echelon()
    for b in basis:
        if not e.add(b):
            raise ValueError("basis not independent")
    red, combo = e.reduce(v)
    if red != 0:
        return None
    return combo


def solve(equations, n):
    """Solve a system over GF(2) in n unknowns.
    equations: list of (mask, rhs) meaning parity(mask & x) = rhs.
    Returns (x0, kernel_basis) or None if inconsistent."""
    rows = []   # (mask, rhs) in reduced form with pivot = lowest set bit
    for (m, b) in equations:
        for (rm, rb) in rows:
            p = rm & (-rm)
            if m & p:
                m ^= rm
                b ^= rb
        if m == 0:
            if b:
                return None
            continue
        p = m & (-m)
        # eliminate p from existing rows (full reduction)
        new_rows = []
        for (rm, rb) in rows:
            if rm & p:
                rm ^= m
                rb ^= b
            new_rows.append((rm, rb))
        new_rows.append((m, b))
        rows = new_rows
    pivots = 0
    for (rm, rb) in rows:
        pivots |= rm & (-rm)
    x0 = 0
    for (rm, rb) in rows:
        if rb:
            x0 |= rm & (-rm)
    kernel = []
    for j in range(n):
        if (pivots >> j) & 1:
            continue
        v = 1 << j
        for (rm, rb) in rows:
            if (rm >> j) & 1:
                v |= rm & (-rm)
        kernel.append(v)
    return x0, kernel


def span_list(basis):
    """All 2^k elements of the span (Gray code order)."""
    out = [0]
    cur = 0
    k = len(basis)
    for i in range(1, 1 << k):
        j = (i & -i).bit_length() - 1
        cur ^= basis[j]
        out.append(cur)
    return out


def vec_from_list(lst):
    v = 0
    for i, b in enumerate(lst):
        if b:
            v |= 1 << i
    return v


def perm_apply(perm, x):
    """Apply a coordinate permutation: position i goes to perm[i]."""
    y = 0
    while x:
        low = x & (-x)
        i = low.bit_length() - 1
        y |= 1 << perm[i]
        x ^= low
    return y


def dual_basis_check_selfdual(basis, n):
    """True if span(basis) is self-orthogonal of dimension n/2."""
    if rank(basis) * 2 != n:
        return False
    for a in basis:
        for b in basis:
            if dot(a, b):
                return False
    return True
