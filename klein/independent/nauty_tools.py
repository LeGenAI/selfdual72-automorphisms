"""Automorphism groups of binary codes with dreadnaut (nauty).

The code is encoded by a bipartite graph: the n coordinates (one colour) and a
set of codewords that generates the code and is invariant under Aut (all words
of the smallest weights, enough weights to span), joined by incidence.  The
automorphisms of the graph restricted to the coordinates are exactly Aut(code).
"""
import re
import subprocess

from gf2 import rank, span_list, wt


def generating_word_set(basis, n):
    words = span_list(basis)
    by_w = {}
    for w in words:
        if w:
            by_w.setdefault(wt(w), []).append(w)
    chosen = []
    for weight in sorted(by_w):
        if weight == n:
            continue
        chosen += by_w[weight]
        if rank(chosen) == len(basis):
            return chosen
    raise RuntimeError("words do not span")


def run_dreadnaut(n, words, want_canon_hash=True):
    """Return (generators as lists of length n, group order string, hash)."""
    N = n + len(words)
    lines = ["l=0", "$=0", "n=%d g" % N]
    adj = [[] for _ in range(N)]
    for k, w in enumerate(words):
        v = n + k
        x = w
        while x:
            low = x & -x
            i = low.bit_length() - 1
            adj[i].append(v)
            x ^= low
    for i in range(N):
        lines.append(" ".join(str(j) for j in adj[i] if j > i) + ";")
    lines[-1] = lines[-1][:-1] + "."
    lines.append("f=[0:%d]" % (n - 1))
    lines.append("+a")
    if want_canon_hash:
        lines.append("c")
    lines.append("x")
    if want_canon_hash:
        lines.append("z")
    lines.append("q")
    inp = "\n".join(lines) + "\n"
    res = subprocess.run(["dreadnaut"], input=inp, capture_output=True, text=True, check=True)
    out = res.stdout
    gens = []
    order = None
    hashv = None
    for line in out.splitlines():
        s = line.strip()
        if s.startswith("("):
            perm = list(range(N))
            for cyc in re.findall(r"\(([^)]*)\)", s):
                pts = [int(t) for t in cyc.split()]
                for a, b in zip(pts, pts[1:] + pts[:1]):
                    perm[a] = b
            gens.append(perm[:n])
        m = re.search(r"grpsize=([0-9.e+]+)", s)
        if m:
            order = m.group(1)
        m = re.match(r"^\[(.*)\]$", s)
        if m:
            hashv = m.group(1)
    return gens, order, hashv, out
