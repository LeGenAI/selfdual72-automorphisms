// c5_chain_engine.cpp
//
// Complete classification engine for the order-5 stratum (cycle type 5-(11,1)) of forced [56,21,16] residuals of
// a putative extremal Type II [72,36,16] code.
//
// Setting.  F_2[C_5] = F_2 (+) F_16 with F_16 = F_2[x]/(Phi_5), Phi_5 = x^4+x^3+x^2+x+1, conj(a) = a^4,
// N(a) = a conj(a) = a^5 in F_4.  A sigma-invariant residual is D = FIXED (+) e(L) where FIXED = e8 (+) <1111> is
// arranged on the 11 blocks + point (e8 on the point and 7 blocks carrying a Fano plane, <1111> on the other 4
// blocks) and L is a 4-dimensional Hermitian self-orthogonal subspace of F_16^11; e lifts each coordinate to the
// even-weight representative in F_2^5.  With nu(0) = 0, nu(a) = 2 if N(a) = 1 (the five monomials), nu(a) = 1
// otherwise, the binary weight of e(x) is 2 nu(x), nu(x) = sum_i nu(x_i).  A fixed word f with block set S and
// point bit p gives wt(f + e(x)) = p + 5|S| + 2 nu(x) - 4 nu_S(x).
//
// Admissible code: every nonzero word has 8 <= nu <= 20 (weights of e(x) and of 1 + e(x) at least 16).
// Admissibility is hereditary under shortening, and a code without an identically-zero coordinate is a single-row
// border [[G, 0], [x, 1]] over its shortening at any coordinate.  Hence every admissible L is reached by the chain
//     [8,1] -> [9,2] -> [10,3] -> [11,4]
// (dual distance 8 of D forbids proportional columns of L, so the [10,3] shortenings have no zero column).
// Equivalence: G0 = mu_5^n x| S_n (block rotations = multiplication by fifth roots of unity, block permutations)
// together with the diagonal Frobenius a -> a^2 (the permutation i -> 2i inside every block).  Canonical forms:
// nauty on the binary image with a directed 5-cycle gadget per block (its automorphisms are exactly the block
// rotations), using the smallest nu-layers that span the code; the canonical labelling relabels the F_2-basis
// whose reduced row echelon form is hashed (128 bit); minimum over the four Frobenius images.
//
// Modes
//   level1 OUT                         the admissible isotropic vectors of length 8 up to equivalence
//   extend IN OUT [i/N] [--limit K] [--keep-zero-cols]
//                                      border step level j -> j+1 (j <= 2) with isomorph rejection; shard i of N
//   merge OUT IN...                    union of class files by canonical hash
//   final IN OUT.jsonl [i/N] [--limit K]
//                                      level 3 -> 4: admissibility, dual distance and arrangement inequalities,
//                                      full weight enumerator of D for the survivors; hits as JSON lines
//   canon ROWHEX...                    canonical hash of a code given as hex rows (debug)
//   selftest                           table, canonical-form and inequality cross-checks
//
// Build: clang++ -O3 -std=c++17 -I/opt/homebrew/include/nauty c5_chain_engine.cpp
//        /opt/homebrew/lib/libnauty.a -o c5_chain_engine   (or: make, see the Makefile)
//
// nauty's dense routines keep static work arrays, so each process is single-threaded; parallelism = shards.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <random>
#include <set>
#include <string>
#include <tuple>
#include <unordered_set>
#include <vector>

extern "C" {
#include "nauty.h"
#if __has_include("nautinv.h")
#include "nautinv.h"
#else   // Debian's libnauty-dev omits nautinv.h; DEFAULTOPTIONS_DIGRAPH only needs this declaration
extern void adjacencies(graph*, int*, int*, int, int, int, int*, int, boolean, int, int);
#endif
}

// ------------------------------------------------------------------------------------------------- field tables
static uint8_t MUL[16][16], INV[16], CONJ[16], NORM[16], NU[16], LIFT[16], FROB[16];
static uint8_t MUL2[16][256];          // scaling of two packed nibbles
static uint8_t NU16[65536];            // nu summed over 4 nibbles
static uint8_t NS16[65536];            // norm (F_4 element) xor-summed over 4 nibbles
static uint8_t MZ16[65536], M1_16[65536];   // nonzero / norm-1 nibble masks of 4 nibbles
static int LAMBDA[3];                  // one element of each norm class 1, w, w^2
static const int PHI5 = 0b11111;

static int pmod(int p, int m) {
    int dm = 31 - __builtin_clz(m);
    while (p && (31 - __builtin_clz(p)) >= dm) p ^= m << ((31 - __builtin_clz(p)) - dm);
    return p;
}
static int pmul(int a, int b) {
    int r = 0;
    while (b) { if (b & 1) r ^= a; a <<= 1; b >>= 1; }
    return r;
}
static void init_tables() {
    for (int a = 0; a < 16; a++) for (int b = 0; b < 16; b++) MUL[a][b] = (uint8_t)pmod(pmul(a, b), PHI5);
    for (int a = 1; a < 16; a++) for (int b = 1; b < 16; b++) if (MUL[a][b] == 1) INV[a] = (uint8_t)b;
    for (int a = 0; a < 16; a++) {
        int r = 1; for (int e = 0; e < 4; e++) r = MUL[r][a];
        CONJ[a] = (uint8_t)r;
        NORM[a] = MUL[a][CONJ[a]];
        FROB[a] = MUL[a][a];
        NU[a] = a == 0 ? 0 : (NORM[a] == 1 ? 2 : 1);
        LIFT[a] = (__builtin_popcount(a) % 2 == 0) ? (uint8_t)a : (uint8_t)(a ^ PHI5);
    }
    for (int l = 0; l < 16; l++) for (int b = 0; b < 256; b++) MUL2[l][b] = (uint8_t)(MUL[l][b & 15] | (MUL[l][b >> 4] << 4));
    for (int w = 0; w < 65536; w++) {
        int n0 = w & 15, n1 = (w >> 4) & 15, n2 = (w >> 8) & 15, n3 = (w >> 12) & 15;
        NU16[w] = (uint8_t)(NU[n0] + NU[n1] + NU[n2] + NU[n3]);
        NS16[w] = (uint8_t)(NORM[n0] ^ NORM[n1] ^ NORM[n2] ^ NORM[n3]);
        MZ16[w] = (uint8_t)((n0 != 0) | ((n1 != 0) << 1) | ((n2 != 0) << 2) | ((n3 != 0) << 3));
        M1_16[w] = (uint8_t)((NORM[n0] == 1) | ((NORM[n1] == 1) << 1) | ((NORM[n2] == 1) << 2) | ((NORM[n3] == 1) << 3));
    }
    // norm classes: F_4^* = {1, w, w2} as elements of F_16
    std::vector<int> f4;
    for (int a = 1; a < 16; a++) if (std::find(f4.begin(), f4.end(), NORM[a]) == f4.end()) f4.push_back(NORM[a]);
    std::sort(f4.begin(), f4.end());
    if (f4.size() != 3 || f4[0] != 1) { fprintf(stderr, "bad F_4\n"); exit(1); }
    for (int t = 0; t < 3; t++) { LAMBDA[t] = -1; for (int a = 1; a < 16; a++) if (NORM[a] == f4[t]) { LAMBDA[t] = a; break; } }
}

typedef uint64_t Word;   // n <= 11 coordinates, 4 bits each (coordinate i at bits 4i..4i+3)

static inline int coord(Word w, int i) { return (int)((w >> (4 * i)) & 15); }
static inline Word setcoord(Word w, int i, int v) { return (w & ~((Word)15 << (4 * i))) | ((Word)v << (4 * i)); }
static inline int nu(Word w) { return NU16[w & 0xFFFF] + NU16[(w >> 16) & 0xFFFF] + NU16[(w >> 32) & 0xFFFF]; }
static inline int normsum(Word w) { return NS16[w & 0xFFFF] ^ NS16[(w >> 16) & 0xFFFF] ^ NS16[(w >> 32) & 0xFFFF]; }
static inline int mask_nz(Word w) { return MZ16[w & 0xFFFF] | (MZ16[(w >> 16) & 0xFFFF] << 4) | (MZ16[(w >> 32) & 0xFFFF] << 8); }
static inline int mask_n1(Word w) { return M1_16[w & 0xFFFF] | (M1_16[(w >> 16) & 0xFFFF] << 4) | (M1_16[(w >> 32) & 0xFFFF] << 8); }
static inline Word scale(int l, Word w) {
    Word r = 0;
    for (int k = 0; k < 6; k++) r |= (Word)MUL2[l][(w >> (8 * k)) & 255] << (8 * k);
    return r;
}
static inline Word frob(Word w, int n) {
    Word r = 0;
    for (int i = 0; i < n; i++) r |= (Word)FROB[coord(w, i)] << (4 * i);
    return r;
}
static inline uint64_t binimg(Word w, int n) {        // even lift, block i at bits 5i..5i+4
    uint64_t r = 0;
    for (int i = 0; i < n; i++) r |= (uint64_t)LIFT[coord(w, i)] << (5 * i);
    return r;
}
static inline int herm(Word u, Word v, int n) {
    int r = 0;
    for (int i = 0; i < n; i++) r ^= MUL[coord(u, i)][CONJ[coord(v, i)]];
    return r;
}

// ------------------------------------------------------------------------------------------ F_16 linear algebra
// vectors as std::vector<uint8_t> of length n
typedef std::vector<uint8_t> Vec;
static Vec unpack(Word w, int n) { Vec v(n); for (int i = 0; i < n; i++) v[i] = (uint8_t)coord(w, i); return v; }
static Word pack(const Vec& v) { Word w = 0; for (size_t i = 0; i < v.size(); i++) w |= (Word)v[i] << (4 * i); return w; }

static int rank16(std::vector<Vec> rows) {
    int n = rows.empty() ? 0 : (int)rows[0].size(), r = 0;
    for (int c = 0; c < n && r < (int)rows.size(); c++) {
        int p = -1;
        for (int i = r; i < (int)rows.size(); i++) if (rows[i][c]) { p = i; break; }
        if (p < 0) continue;
        std::swap(rows[p], rows[r]);
        int inv = INV[rows[r][c]];
        for (int k = 0; k < n; k++) rows[r][k] = MUL[inv][rows[r][k]];
        for (int i = 0; i < (int)rows.size(); i++) if (i != r && rows[i][c]) {
            int f = rows[i][c];
            for (int k = 0; k < n; k++) rows[i][k] ^= MUL[f][rows[r][k]];
        }
        r++;
    }
    return r;
}
// nullspace basis of the matrix with the given rows (over F_16): all x with sum_k x_k rows[i][k] = 0
static std::vector<Vec> nullspace16(std::vector<Vec> rows, int n) {
    std::vector<int> pivcol;
    int r = 0;
    for (int c = 0; c < n && r < (int)rows.size(); c++) {
        int p = -1;
        for (int i = r; i < (int)rows.size(); i++) if (rows[i][c]) { p = i; break; }
        if (p < 0) continue;
        std::swap(rows[p], rows[r]);
        int inv = INV[rows[r][c]];
        for (int k = 0; k < n; k++) rows[r][k] = MUL[inv][rows[r][k]];
        for (int i = 0; i < (int)rows.size(); i++) if (i != r && rows[i][c]) {
            int f = rows[i][c];
            for (int k = 0; k < n; k++) rows[i][k] ^= MUL[f][rows[r][k]];
        }
        pivcol.push_back(c);
        r++;
    }
    std::vector<char> ispiv(n, 0);
    for (int c : pivcol) ispiv[c] = 1;
    std::vector<Vec> out;
    for (int f = 0; f < n; f++) if (!ispiv[f]) {
        Vec x(n, 0);
        x[f] = 1;
        for (int i = 0; i < r; i++) x[pivcol[i]] = rows[i][f];   // -rows[i][f] = rows[i][f] in char 2
        out.push_back(x);
    }
    return out;
}
// Hermitian dual of the code with basis rows (length n): x with sum_k x_k conj(rows[i][k]) = 0
static std::vector<Vec> herm_dual(const std::vector<Word>& rows, int n) {
    std::vector<Vec> m;
    for (Word r : rows) { Vec v = unpack(r, n); for (auto& a : v) a = CONJ[a]; m.push_back(v); }
    return nullspace16(m, n);
}
// basis of herm_dual / code: dual vectors extending the code basis
static std::vector<Word> quotient_basis(const std::vector<Word>& rows, int n) {
    std::vector<Vec> cur;
    for (Word r : rows) cur.push_back(unpack(r, n));
    std::vector<Word> q;
    for (const Vec& d : herm_dual(rows, n)) {
        std::vector<Vec> t = cur; t.push_back(d);
        if (rank16(t) > (int)cur.size()) { cur.push_back(d); q.push_back(pack(d)); }
    }
    return q;
}
// all 16^j codewords
static std::vector<Word> codewords(const std::vector<Word>& rows) {
    int j = (int)rows.size();
    std::vector<Word> out(1, 0);
    for (int i = 0; i < j; i++) {
        std::vector<Word> nxt;
        nxt.reserve(out.size() * 16);
        Word mult[16];
        for (int a = 0; a < 16; a++) mult[a] = scale(a, rows[i]);
        for (Word w : out) for (int a = 0; a < 16; a++) nxt.push_back(w ^ mult[a]);
        out.swap(nxt);
    }
    return out;
}

// ---------------------------------------------------------------------------------------------- 128-bit hashing
struct Key { uint64_t a, b; bool operator==(const Key& o) const { return a == o.a && b == o.b; } bool operator<(const Key& o) const { return a != o.a ? a < o.a : b < o.b; } };
struct KeyHash { size_t operator()(const Key& k) const { return (size_t)(k.a ^ (k.b * 0x9E3779B97F4A7C15ULL)); } };
static inline uint64_t mix64(uint64_t z) {
    z += 0x9E3779B97F4A7C15ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static Key hash_seq(const std::vector<uint64_t>& s) {
    uint64_t a = 0x243F6A8885A308D3ULL, b = 0x13198A2E03707344ULL;
    for (uint64_t x : s) { a = mix64(a ^ x); b = mix64(b + x * 0xA54FF53A5F1D36F1ULL + a); }
    return {a, b};
}

// ------------------------------------------------------------------------------------------ binary linear algebra
static std::vector<uint64_t> rref2(std::vector<uint64_t> rows) {
    std::vector<uint64_t> out;
    size_t r = 0;
    for (int c = 63; c >= 0 && r < rows.size(); c--) {
        size_t p = r;
        while (p < rows.size() && !((rows[p] >> c) & 1)) p++;
        if (p == rows.size()) continue;
        std::swap(rows[p], rows[r]);
        for (size_t i = 0; i < rows.size(); i++) if (i != r && ((rows[i] >> c) & 1)) rows[i] ^= rows[r];
        r++;
    }
    rows.resize(r);
    return rows;
}
static int rank2(std::vector<uint64_t> rows) { return (int)rref2(std::move(rows)).size(); }

// --------------------------------------------------------------------------------------------- canonical form
// F_2-basis of e(code): e(x^s r_i), s = 0..3
static std::vector<uint64_t> f2_generators(const std::vector<Word>& rows, int n) {
    std::vector<uint64_t> g;
    for (Word r : rows) { Word w = r; for (int s = 0; s < 4; s++) { g.push_back(binimg(w, n)); w = scale(2, w); } }
    return g;
}
static long long g_canon_calls = 0, g_canon_words = 0;

static Key canon_once(const std::vector<Word>& rows, int n, double* grpsize = nullptr) {
    int j = (int)rows.size();
    std::vector<Word> cw = codewords(rows);
    // nu-layers of the nonzero words
    std::vector<std::pair<int, uint64_t>> lw;
    lw.reserve(cw.size());
    for (Word w : cw) if (w) lw.push_back({nu(w), binimg(w, n)});
    std::sort(lw.begin(), lw.end());
    std::vector<uint64_t> W;
    size_t pos = 0;
    while (pos < lw.size()) {
        int lev = lw[pos].first;
        while (pos < lw.size() && lw[pos].first == lev) W.push_back(lw[pos++].second);
        if (rank2(W) == 4 * j) break;
    }
    int nc = 5 * n, nv = nc + (int)W.size();
    int m = SETWORDSNEEDED(nv);
    static std::vector<setword> g, cg;
    static std::vector<int> lab, ptn, orbits;
    g.assign((size_t)m * nv, 0); cg.assign((size_t)m * nv, 0);
    lab.resize(nv); ptn.resize(nv); orbits.resize(nv);
    for (int b = 0; b < n; b++) for (int k = 0; k < 5; k++) ADDONEARC(g.data(), 5 * b + k, 5 * b + (k + 1) % 5, m);
    for (size_t t = 0; t < W.size(); t++) {
        uint64_t w = W[t];
        int v = nc + (int)t;
        while (w) { int i = __builtin_ctzll(w); w &= w - 1; ADDONEARC(g.data(), v, i, m); ADDONEARC(g.data(), i, v, m); }
    }
    for (int v = 0; v < nv; v++) { lab[v] = v; ptn[v] = 1; }
    ptn[nc - 1] = 0; ptn[nv - 1] = 0;
    DEFAULTOPTIONS_DIGRAPH(options);
    options.getcanon = TRUE;
    options.defaultptn = FALSE;
    statsblk stats;
    densenauty(g.data(), lab.data(), ptn.data(), orbits.data(), &options, &stats, m, nv, cg.data());
    g_canon_calls++; g_canon_words += (long long)W.size();
    // the graph automorphisms are the block permutations and rotations fixing the code (G0-stabilizer)
    if (grpsize) *grpsize = std::round((double)(stats.grpsize1 * std::pow(10.0L, (long double)stats.grpsize2)));
    // relabel: coordinate lab[i] gets canonical position i
    int inv[64];
    for (int i = 0; i < nc; i++) inv[lab[i]] = i;
    std::vector<uint64_t> gens = f2_generators(rows, n);
    for (auto& w : gens) {
        uint64_t r = 0, x = w;
        while (x) { int i = __builtin_ctzll(x); x &= x - 1; r |= 1ULL << inv[i]; }
        w = r;
    }
    std::vector<uint64_t> seq = rref2(gens);
    seq.insert(seq.begin(), ((uint64_t)n << 8) | (uint64_t)j);
    seq.push_back((uint64_t)W.size());
    return hash_seq(seq);
}
// Frobenius orientation: the multiset of (nu(w), nu(w1 w), nu(w2 w)) over the codewords (w1, w2 the elements LAMBDA[1],
// LAMBDA[2] of norms w, w^2) is mapped by Frobenius to the multiset with the last two entries swapped and is fixed by
// Frob^2 = conj.  If it is asymmetric, only the two Frobenius images with the lexicographically smaller multiset need
// a nauty call.
static int frob_orientation(const std::vector<Word>& rows) {
    std::vector<uint32_t> a, b;
    for (Word w : codewords(rows)) {
        if (!w) continue;
        int n0 = nu(w), n1 = nu(scale(LAMBDA[1], w)), n2 = nu(scale(LAMBDA[2], w));
        a.push_back((uint32_t)((n0 << 16) | (n1 << 8) | n2));
        b.push_back((uint32_t)((n0 << 16) | (n2 << 8) | n1));
    }
    std::sort(a.begin(), a.end()); std::sort(b.begin(), b.end());
    if (a == b) return 0;          // symmetric: all four images needed
    return a < b ? 1 : 2;          // 1: this orientation is the smaller one; 2: the Frobenius image is
}
static Key canon_code(const std::vector<Word>& rows, int n) {
    Key best{~0ULL, ~0ULL};
    std::vector<Word> r = rows;
    int ori = frob_orientation(rows);
    for (int f = 0; f < 4; f++) {
        bool need = (ori == 0) || (ori == 1 && (f % 2 == 0)) || (ori == 2 && (f % 2 == 1));
        if (need) { Key k = canon_once(r, n); if (k < best) best = k; }
        for (auto& w : r) w = frob(w, n);
    }
    return best;
}

// block invariant for the orderly criterion: histogram of (nu(w), nu(w_b)) over the nonzero codewords (G0- and
// Frobenius-invariant).  A child code is accepted only if the new block has the lexicographically smallest histogram
// among the nonzero blocks; every class is still reached (shorten a representative at such a block).
struct BlockHist { std::array<uint16_t, 23 * 3> h{}; bool nonzero = false; };
static void block_hists(const std::vector<Word>& cw, int n, std::vector<BlockHist>& out) {
    out.assign(n, BlockHist());
    for (Word w : cw) {
        if (!w) continue;
        int v = nu(w);
        for (int b = 0; b < n; b++) { int nb = NU[coord(w, b)]; out[b].h[v * 3 + nb]++; if (nb) out[b].nonzero = true; }
    }
}
static bool orderly_accept(const std::vector<Word>& rows, int n) {
    std::vector<BlockHist> bh;
    block_hists(codewords(rows), n, bh);
    const auto& hn = bh[n - 1].h;
    for (int b = 0; b < n - 1; b++) if (bh[b].nonzero && bh[b].h < hn) return false;
    return true;
}

// ---------------------------------------------------------------------------------------------------- class files
struct Rec { uint8_t n, j, pad[6]; Word rows[4]; Key h; };
static const char MAGIC[8] = {'C', '5', 'C', 'H', 'A', 'I', 'N', '1'};

static std::vector<Rec> read_classes(const char* path) {
    FILE* f = fopen(path, "rb");
    if (!f) { fprintf(stderr, "cannot open %s\n", path); exit(1); }
    char magic[8]; uint64_t cnt;
    if (fread(magic, 1, 8, f) != 8 || memcmp(magic, MAGIC, 8) || fread(&cnt, 8, 1, f) != 1) { fprintf(stderr, "bad class file %s\n", path); exit(1); }
    std::vector<Rec> v(cnt);
    if (cnt && fread(v.data(), sizeof(Rec), cnt, f) != cnt) { fprintf(stderr, "truncated class file %s\n", path); exit(1); }
    fclose(f);
    return v;
}
static void write_classes(const char* path, const std::vector<Rec>& v) {
    FILE* f = fopen(path, "wb");
    if (!f) { fprintf(stderr, "cannot write %s\n", path); exit(1); }
    uint64_t cnt = v.size();
    fwrite(MAGIC, 1, 8, f); fwrite(&cnt, 8, 1, f);
    if (cnt) fwrite(v.data(), sizeof(Rec), cnt, f);
    fclose(f);
}
static std::vector<Word> rec_rows(const Rec& r) { return std::vector<Word>(r.rows, r.rows + r.j); }
static Rec make_rec(const std::vector<Word>& rows, int n, Key h) {
    Rec r; memset(&r, 0, sizeof r);
    r.n = (uint8_t)n; r.j = (uint8_t)rows.size();
    for (size_t i = 0; i < rows.size(); i++) r.rows[i] = rows[i];
    r.h = h;
    return r;
}
static std::string rowhex(Word w, int n) { char b[32]; snprintf(b, sizeof b, "%0*llx", (n + 1) / 2 * 2, (unsigned long long)w); return b; }

// ----------------------------------------------------------------------------------------------------- level 1
static int cmd_level1(const char* out) {
    // norm patterns (n1, nw, nw2) with k = n1+nw+nw2 in {6,7,8}, min >= 8-k (admissibility of all scalings),
    // equal parities (isotropy), up to cyclic rotation (global scalar) and the swap w <-> w2 (Frobenius)
    int rep[3];
    for (int t = 0; t < 3; t++) rep[t] = LAMBDA[t];
    std::vector<Rec> recs;
    std::unordered_set<Key, KeyHash> seen;
    for (int n1 = 0; n1 <= 8; n1++) for (int nw = 0; nw <= 8; nw++) for (int nw2 = 0; nw2 <= 8; nw2++) {
        int k = n1 + nw + nw2;
        if (k < 6 || k > 8) continue;
        if (std::min({n1, nw, nw2}) < 8 - k) continue;
        if ((n1 & 1) != (nw & 1) || (n1 & 1) != (nw2 & 1)) continue;
        Vec s;
        for (int i = 0; i < n1; i++) s.push_back((uint8_t)rep[0]);
        for (int i = 0; i < nw; i++) s.push_back((uint8_t)rep[1]);
        for (int i = 0; i < nw2; i++) s.push_back((uint8_t)rep[2]);
        while (s.size() < 8) s.push_back(0);
        Word w = pack(s);
        if (herm(w, w, 8) != 0) { fprintf(stderr, "level1: not isotropic?\n"); exit(1); }
        std::vector<Word> rows{w};
        Key h = canon_code(rows, 8);
        if (seen.insert(h).second) {
            recs.push_back(make_rec(rows, 8, h));
            printf("level1 class %zu: pattern (%d,%d,%d) row %s\n", recs.size() - 1, n1, nw, nw2, rowhex(w, 8).c_str());
        }
    }
    write_classes(out, recs);
    printf("level1: %zu classes -> %s\n", recs.size(), out);
    return 0;
}

// RREF of a small F_16 code G (rows over n coordinates) and reduction of vectors to the unique representative of their
// coset v + G that vanishes on the pivot columns.
struct RrefG {
    std::vector<Word> R; std::vector<int> piv;
    RrefG(const std::vector<Word>& G, int n) : R(G) {
        int rank = 0, k = (int)R.size();
        for (int col = 0; col < n && rank < k; col++) {
            int r = -1;
            for (int i = rank; i < k; i++) if (coord(R[i], col)) { r = i; break; }
            if (r < 0) continue;
            std::swap(R[r], R[rank]);
            R[rank] = scale(INV[coord(R[rank], col)], R[rank]);
            for (int i = 0; i < k; i++) if (i != rank && coord(R[i], col)) R[i] ^= scale(coord(R[i], col), R[rank]);
            piv.push_back(col); rank++;
        }
        R.resize(rank);
    }
    inline Word reduce(Word v) const {
        for (size_t k = 0; k < piv.size(); k++) { int c = coord(v, piv[k]); if (c) v ^= scale(c, R[k]); }
        return v;
    }
};
// The four nontrivial fifth roots of unity in F_16 (norm-1 elements other than 1): multiplying the new coordinate by one
// of them is a cyclic shift of its 5 binary coordinates.
static std::vector<int> fifth_roots_nontrivial() { std::vector<int> v; for (int a = 2; a < 16; a++) if (NORM[a] == 1) v.push_back(a); return v; }

// ------------------------------------------------------------------------------------- border step (extend)
struct Border {
    // enumeration of x in herm_dual/C with normsum 1, admissibility of the new code
    std::vector<Word> rows; int n, j;
    std::vector<Word> q;                   // quotient basis
    std::vector<std::pair<int, Word>> cw;  // codewords (nu, word) sorted by nu
    int maxnu;
    void init(const std::vector<Word>& r, int n_) {
        rows = r; n = n_; j = (int)r.size();
        q = quotient_basis(rows, n);
        if ((int)q.size() != n - 2 * j) { fprintf(stderr, "quotient dim %zu != %d\n", q.size(), n - 2 * j); exit(1); }
        cw.clear();
        for (Word w : codewords(rows)) cw.push_back({nu(w), w});
        std::sort(cw.begin(), cw.end());
        maxnu = (n + 1 == 11) ? 20 : 1000;
    }
    // returns true if admissible; fills nus/masks of the 3 * |C| new words (norm-class representatives) if buf
    inline bool admissible(Word y, std::vector<std::array<int, 3>>* buf) const {
        Word z[3] = {scale(LAMBDA[0], y), scale(LAMBDA[1], y), scale(LAMBDA[2], y)};
        if (buf) buf->clear();
        for (const auto& pc : cw) {
            for (int t = 0; t < 3; t++) {
                Word w = z[t] ^ pc.second;
                int v = nu(w);
                if (v < 8 || v > maxnu) return false;
                if (buf) buf->push_back({v, mask_n1(w), mask_nz(w)});
            }
        }
        return true;
    }
    // one pass: admissibility plus the partial (nu <= 12) block histograms of the new words, each norm-class
    // representative standing for its 5 multiples by fifth roots of unity (same nu, same per-block categories)
    inline bool admissible_hist(Word y, std::array<std::array<uint32_t, 13 * 3>, 11>& hist) const {
        Word z[3] = {scale(LAMBDA[0], y), scale(LAMBDA[1], y), scale(LAMBDA[2], y)};
        for (const auto& pc : cw) {
            for (int t = 0; t < 3; t++) {
                Word w = z[t] ^ pc.second;
                int v = nu(w);
                if (v < 8 || v > maxnu) return false;
                if (v <= 12) {
                    int m1 = mask_n1(w), mz = mask_nz(w);
                    for (int b = 0; b < 11; b++) hist[b][v * 3 + (((m1 >> b) & 1) ? 2 : ((mz >> b) & 1))] += 5;
                }
            }
        }
        return true;
    }
};

static int cmd_extend(int argc, char** argv) {
    if (argc < 4) { fprintf(stderr, "usage: extend IN OUT [i/N] [--limit K] [--keep-zero-cols]\n"); return 1; }
    const char* in = argv[2]; const char* out = argv[3];
    int shard = 0, nshard = 1; long limit = -1; bool keep_zero = false, orderly = true; long long cand_limit = -1;
    for (int a = 4; a < argc; a++) {
        if (!strcmp(argv[a], "--limit") && a + 1 < argc) limit = atol(argv[++a]);
        else if (!strcmp(argv[a], "--cand-limit") && a + 1 < argc) cand_limit = atoll(argv[++a]);
        else if (!strcmp(argv[a], "--keep-zero-cols")) keep_zero = true;
        else if (!strcmp(argv[a], "--no-orderly")) orderly = false;
        else if (sscanf(argv[a], "%d/%d", &shard, &nshard) == 2) {}
        else { fprintf(stderr, "bad arg %s\n", argv[a]); return 1; }
    }
    std::vector<Rec> classes = read_classes(in);
    if (classes.empty()) { fprintf(stderr, "empty input\n"); return 1; }
    int n = classes[0].n, j = classes[0].j;
    // a border over the shortening has no zero column at the new coordinate; zero columns of the result are
    // only allowed when the result is not a level-3 code (valid L has no proportional columns, so its
    // shortenings have no zero column)
    bool prune_zero = (n + 1 == 10) && !keep_zero;
    std::unordered_set<Key, KeyHash> seen;
    std::vector<Rec> outrecs;
    long long cand = 0, iso = 0, adm = 0, zerocol = 0, nonorderly = 0;
    auto t0 = std::chrono::steady_clock::now();
    long done = 0;
    for (size_t ci = 0; ci < classes.size(); ci++) {
        if ((int)(ci % nshard) != shard) continue;
        if (limit >= 0 && done >= limit) break;
        done++;
        Border B; B.init(rec_rows(classes[ci]), n);
        int m = (int)B.q.size();
        std::vector<std::array<Word, 16>> T(m);
        for (int i = 0; i < m; i++) for (int a = 0; a < 16; a++) T[i][a] = scale(a, B.q[i]);
        std::vector<int> ctr(m, 0);
        Word x = 0;
        long long total = 1; for (int i = 0; i < m; i++) total *= 16;
        if (cand_limit > 0 && total > cand_limit) total = cand_limit;
        Word newbit = (Word)1 << (4 * n);
        for (long long it = 0; it < total; it++) {
            cand++;
            if ((it & ((1 << 22) - 1)) == (1 << 22) - 1) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                fprintf(stderr, "[extend %d/%d]   class %zu: %lld/%lld candidates, adm=%lld nonorderly=%lld classes=%zu canon=%lld (%.0fs)\n",
                        shard, nshard, ci, it + 1, total, adm, nonorderly, outrecs.size(), g_canon_calls, el);
            }
            if (normsum(x) == 1) {
                iso++;
                Word y = x | newbit;
                if (B.admissible(y, nullptr)) {
                    adm++;
                    std::vector<Word> rows = B.rows; rows.push_back(y);
                    bool skip = false;
                    if (prune_zero) {
                        int nzmask = 0;
                        for (Word r : rows) nzmask |= mask_nz(r);
                        if (nzmask != (1 << (n + 1)) - 1) { zerocol++; skip = true; }
                    }
                    if (!skip && orderly && !orderly_accept(rows, n + 1)) { nonorderly++; skip = true; }
                    if (!skip) {
                        Key h = canon_code(rows, n + 1);
                        if (seen.insert(h).second) outrecs.push_back(make_rec(rows, n + 1, h));
                    }
                }
            }
            // odometer step
            for (int i = 0; i < m; i++) {
                x ^= T[i][ctr[i]];
                ctr[i] = (ctr[i] + 1) & 15;
                x ^= T[i][ctr[i]];
                if (ctr[i]) break;
            }
        }
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        fprintf(stderr, "[extend %d/%d] class %zu/%zu done=%ld cand=%lld iso=%lld adm=%lld zerocol=%lld nonorderly=%lld classes=%zu canon=%lld (%.0fs)\n",
                shard, nshard, ci, classes.size(), done, cand, iso, adm, zerocol, nonorderly, outrecs.size(), g_canon_calls, el);
    }
    write_classes(out, outrecs);
    printf("extend %d/%d: level %d -> %d: input classes %ld, candidates %lld, isotropic %lld, admissible %lld, zero-col pruned %lld, non-orderly %lld, canon calls %lld, classes %zu -> %s\n",
           shard, nshard, j, j + 1, done, cand, iso, adm, zerocol, nonorderly, g_canon_calls, outrecs.size(), out);
    return 0;
}

static int cmd_merge(int argc, char** argv) {
    if (argc < 4) { fprintf(stderr, "usage: merge OUT IN...\n"); return 1; }
    std::unordered_set<Key, KeyHash> seen;
    std::vector<Rec> out;
    for (int a = 3; a < argc; a++) {
        std::vector<Rec> v = read_classes(argv[a]);
        size_t before = out.size();
        for (const Rec& r : v) if (seen.insert(r.h).second) out.push_back(r);
        printf("merge: %s: %zu records, %zu new\n", argv[a], v.size(), out.size() - before);
    }
    write_classes(argv[2], out);
    printf("merge: %zu classes -> %s\n", out.size(), argv[2]);
    return 0;
}

// --------------------------------------------------------------------------------------------- final level
// arrangement combinatorics on the 11 blocks
static int TID[11][11][11];
static std::array<int, 3> TRI[165];
static std::vector<std::array<std::array<int, 3>, 7>> FANO;    // 30 planes on points 0..6
// block subsets by bitmask: SETID[mask] = index within its size class (sizes 3, 4, 7, 8 used), SUBSETS[M][t] = sub-masks
// of M with t bits.  Fixed-code words have block sets of size 3 (+pt), 4, 7 (+pt), 8 and 11 (+pt) with bounds on the
// excess 2 nu_S(x) - nu(x) of 0, 2, 10, 12, 20 respectively (wt(f + e(x)) = p + 5|S| + 2 nu - 4 nu_S >= 16).
static int SETID[2048];
static std::vector<uint16_t> SUBSETS[2048][12];
struct Arr { int F, plane, Q; uint64_t tri[3], quad[6], s7[6], s8[3]; };
static std::vector<Arr> ARRS;
struct BadMasks {
    uint64_t A[3], B[6], C[6], D[3];
    void clear() { memset(this, 0, sizeof *this); }
    void or_with(const BadMasks& o) { for (int i = 0; i < 3; i++) { A[i] |= o.A[i]; D[i] |= o.D[i]; } for (int i = 0; i < 6; i++) { B[i] |= o.B[i]; C[i] |= o.C[i]; } }
};
static inline void setbit_mask(uint64_t* arr, int mask) { int id = SETID[mask]; arr[id >> 6] |= 1ULL << (id & 63); }
static inline bool arr_bad(const Arr& A, const BadMasks& bm) {
    uint64_t r = 0;
    for (int i = 0; i < 3; i++) r |= (A.tri[i] & bm.A[i]) | (A.s8[i] & bm.D[i]);
    for (int i = 0; i < 6; i++) r |= (A.quad[i] & bm.B[i]) | (A.s7[i] & bm.C[i]);
    return r != 0;
}
// all block sets S (of the four sizes) on which the word (nu = v, norm-1 mask m1, nonzero mask mz) violates its bound
static void add_bad(int v, int m1, int mz, BadMasks& bm) {
    static const int SIZES[4] = {3, 4, 7, 8}, BOUND[4] = {0, 2, 10, 12};
    int O = mz & ~m1, Z = (~mz) & 0x7FF;
    int n1 = __builtin_popcount(m1), no = __builtin_popcount(O), nz = __builtin_popcount(Z);
    for (int ty = 0; ty < 4; ty++) {
        int s = SIZES[ty], bound = BOUND[ty];
        int amax = std::min(n1, s);
        if (4 * amax + 2 * std::min(no, s - amax) <= v + bound) continue;     // no subset can be bad
        uint64_t* arr = ty == 0 ? bm.A : ty == 1 ? bm.B : ty == 2 ? bm.C : bm.D;
        for (int a = 0; a <= amax; a++) for (int b = 0; b <= std::min(no, s - a); b++) {
            int c = s - a - b;
            if (c > nz || 4 * a + 2 * b <= v + bound) continue;
            for (uint16_t SA : SUBSETS[m1][a]) for (uint16_t SB : SUBSETS[O][b]) for (uint16_t SC : SUBSETS[Z][c]) setbit_mask(arr, SA | SB | SC);
        }
    }
}

static void init_arrangements() {
    int t = 0;
    for (int a = 0; a < 11; a++) for (int b = a + 1; b < 11; b++) for (int c = b + 1; c < 11; c++) { TRI[t] = {a, b, c}; TID[a][b][c] = TID[a][c][b] = TID[b][a][c] = TID[b][c][a] = TID[c][a][b] = TID[c][b][a] = t; t++; }
    int cnt[12] = {0};
    for (int M = 0; M < 2048; M++) {
        int pc = __builtin_popcount(M);
        SETID[M] = (pc == 3 || pc == 4 || pc == 7 || pc == 8) ? cnt[pc]++ : -1;
        for (int sub = M;; sub = (sub - 1) & M) { SUBSETS[M][__builtin_popcount(sub)].push_back((uint16_t)sub); if (!sub) break; }
    }
    if (cnt[3] != 165 || cnt[4] != 330 || cnt[7] != 330 || cnt[8] != 165) { fprintf(stderr, "set index counts wrong\n"); exit(1); }
    const int std_lines[7][3] = {{0, 1, 2}, {0, 3, 4}, {0, 5, 6}, {1, 3, 5}, {1, 4, 6}, {2, 3, 6}, {2, 4, 5}};
    std::vector<int> perm{0, 1, 2, 3, 4, 5, 6};
    std::vector<std::array<std::array<int, 3>, 7>> planes;
    do {
        std::array<std::array<int, 3>, 7> p;
        for (int l = 0; l < 7; l++) { std::array<int, 3> L{perm[std_lines[l][0]], perm[std_lines[l][1]], perm[std_lines[l][2]]}; std::sort(L.begin(), L.end()); p[l] = L; }
        std::sort(p.begin(), p.end());
        planes.push_back(p);
    } while (std::next_permutation(perm.begin(), perm.end()));
    std::sort(planes.begin(), planes.end());
    planes.erase(std::unique(planes.begin(), planes.end()), planes.end());
    FANO = planes;
    if (FANO.size() != 30) { fprintf(stderr, "Fano count %zu\n", FANO.size()); exit(1); }
    for (int F = 0; F < (1 << 11); F++) {
        if (__builtin_popcount(F) != 7) continue;
        int blocks[7], nb = 0;
        for (int i = 0; i < 11; i++) if ((F >> i) & 1) blocks[nb++] = i;
        for (int p = 0; p < 30; p++) {
            Arr A; memset(&A, 0, sizeof A);
            A.F = F; A.plane = p; A.Q = ((1 << 11) - 1) ^ F;
            setbit_mask(A.quad, A.Q);          // the <1111> word
            setbit_mask(A.s7, A.F);            // all seven e8 blocks + point
            for (int l = 0; l < 7; l++) {
                int line = (1 << blocks[FANO[p][l][0]]) | (1 << blocks[FANO[p][l][1]]) | (1 << blocks[FANO[p][l][2]]);
                int comp = F ^ line;
                setbit_mask(A.tri, line);          // line + point (weight 16)
                setbit_mask(A.quad, comp);         // line complement (weight 20)
                setbit_mask(A.s7, line | A.Q);     // line + point + <1111> (weight 36)
                setbit_mask(A.s8, comp | A.Q);     // complement + <1111> (weight 40)
            }
            ARRS.push_back(A);
        }
    }
    if (ARRS.size() != 9900) { fprintf(stderr, "arrangements %zu\n", ARRS.size()); exit(1); }
}

static const long long FORCED[57] = {1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 5082, 0, 0, 0, 91168, 0, 0, 0, 507045, 0, 0, 0, 890560,
                                     0, 0, 0, 507045, 0, 0, 0, 91168, 0, 0, 0, 5082, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1};

static uint64_t blocks_word(int bmask, bool point) {
    uint64_t w = 0;
    for (int i = 0; i < 11; i++) if ((bmask >> i) & 1) w |= 0x1FULL << (5 * i);
    if (point) w |= 1ULL << 55;
    return w;
}
// generators of D for arrangement A and code L
static std::vector<uint64_t> residual_generators(const std::vector<Word>& L, const Arr& A) {
    std::vector<uint64_t> fixed;
    int blocks[7], nb = 0;
    for (int i = 0; i < 11; i++) if ((A.F >> i) & 1) blocks[nb++] = i;
    for (int l = 0; l < 7; l++) {
        int bm = (1 << blocks[FANO[A.plane][l][0]]) | (1 << blocks[FANO[A.plane][l][1]]) | (1 << blocks[FANO[A.plane][l][2]]);
        fixed.push_back(blocks_word(bm, true));
    }
    fixed.push_back(blocks_word(A.Q, false));
    std::vector<uint64_t> gens = rref2(fixed);
    if (gens.size() != 5) { fprintf(stderr, "fixed code rank %zu\n", gens.size()); exit(1); }
    for (uint64_t g : f2_generators(L, 11)) gens.push_back(g);
    return gens;
}
static void weight_distribution(const std::vector<uint64_t>& gens, long long* cnt) {
    for (int i = 0; i <= 56; i++) cnt[i] = 0;
    uint64_t w = 0; size_t k = gens.size();
    cnt[0]++;
    for (uint64_t i = 1; i < (1ULL << k); i++) { w ^= gens[__builtin_ctzll(i)]; cnt[__builtin_popcountll(w)]++; }
}

struct FinalStats { long long cls = 0, cand = 0, iso = 0, rot_skipped = 0, adm = 0, nonorderly = 0, dual_ok = 0, plane_ok = 0, d16 = 0, forced = 0, arr_ineq = 0; };

// dual-distance pruning: no zero / proportional columns; weight-3 Euclidean-dual words have 3 distinct norms
static bool dual_ok(const std::vector<Word>& L) {
    // columns as 16-bit (4 nibbles)
    int col[11];
    for (int i = 0; i < 11; i++) { int c = 0; for (int r = 0; r < 4; r++) c |= coord(L[r], i) << (4 * r); col[i] = c; }
    int ncol[11];   // projectively normalised
    for (int i = 0; i < 11; i++) {
        if (!col[i]) return false;
        int lead = 0; for (int r = 0; r < 4; r++) if ((col[i] >> (4 * r)) & 15) { lead = (col[i] >> (4 * r)) & 15; break; }
        int inv = INV[lead], c = 0;
        for (int r = 0; r < 4; r++) c |= MUL[inv][(col[i] >> (4 * r)) & 15] << (4 * r);
        ncol[i] = c;
    }
    for (int i = 0; i < 11; i++) for (int k = i + 1; k < 11; k++) if (ncol[i] == ncol[k]) return false;
    // dependent triples: col_k in span(col_i, col_j): col_k = a col_i + b col_j (a, b nonzero since no two proportional)
    for (int t = 0; t < 165; t++) {
        int i = TRI[t][0], jj = TRI[t][1], k = TRI[t][2];
        // solve over the 4 rows: find a, b with a col_i + b col_j = col_k  (brute force 225 pairs)
        for (int a = 1; a < 16 && true; a++) for (int b = 1; b < 16; b++) {
            bool ok = true;
            for (int r = 0; r < 4 && ok; r++) {
                int ci = (col[i] >> (4 * r)) & 15, cj = (col[jj] >> (4 * r)) & 15, ck = (col[k] >> (4 * r)) & 15;
                if ((MUL[a][ci] ^ MUL[b][cj]) != ck) ok = false;
            }
            if (ok) {
                // dual word (a, b, 1) on (i, j, k): norms must be pairwise distinct
                int na = NORM[a], nb = NORM[b];
                if (na == nb || na == 1 || nb == 1) return false;
                a = 16; break;
            }
        }
    }
    return true;
}

static int cmd_final(int argc, char** argv) {
    if (argc < 4) { fprintf(stderr, "usage: final IN OUT.jsonl [i/N] [--limit K] [--all-d16]\n"); return 1; }
    const char* in = argv[2]; const char* out = argv[3];
    int shard = 0, nshard = 1; long limit = -1; bool all_d16 = false, orderly = true, full = false, check_hist = false, rot = true;
    for (int a = 4; a < argc; a++) {
        if (!strcmp(argv[a], "--limit") && a + 1 < argc) limit = atol(argv[++a]);
        else if (!strcmp(argv[a], "--all-d16")) all_d16 = true;
        else if (!strcmp(argv[a], "--no-rot")) rot = false;               // keep all 5 rotations of the new block
        else if (!strcmp(argv[a], "--no-orderly")) orderly = false;
        else if (!strcmp(argv[a], "--full")) full = true;                 // include generators + enumerator in hits
        else if (!strcmp(argv[a], "--check-hist")) check_hist = true;     // debug: verify incremental block histograms
        else if (sscanf(argv[a], "%d/%d", &shard, &nshard) == 2) {}
        else { fprintf(stderr, "bad arg %s\n", argv[a]); return 1; }
    }
    long long hist_checks = 0, hist_bad = 0;
    init_arrangements();
    std::vector<Rec> classes = read_classes(in);
    if (classes.empty() || classes[0].n != 10 || classes[0].j != 3) { fprintf(stderr, "final needs level-3 classes ([10,3])\n"); return 1; }
    FILE* fo = fopen(out, "a");
    if (!fo) { fprintf(stderr, "cannot open %s\n", out); return 1; }
    FinalStats S;
    auto t0 = std::chrono::steady_clock::now();
    std::vector<std::array<int, 3>> buf;
    buf.reserve(3 * 4096);
    long long cnt[57];
    for (size_t ci = 0; ci < classes.size(); ci++) {
        if ((int)(ci % nshard) != shard) continue;
        if (limit >= 0 && S.cls >= limit) break;
        S.cls++;
        Border B; B.init(rec_rows(classes[ci]), 10);
        // x -> zeta x (mod G) is a fixed-point-free action of the nontrivial fifth roots on the isotropic candidates
        // (zeta x = x mod G forces x in G); <G,[zeta x,1]> is the image of <G,[x,1]> under a cyclic shift of the new
        // block, which fixes the arrangements and every test below, so one representative per orbit (the smallest
        // reduced coset label) suffices
        RrefG RG(B.rows, 10);
        static const std::vector<int> ZETA = fifth_roots_nontrivial();
        // old words (coordinates 0..9, zero at the new coordinate 10): their bad-set masks and block histograms are fixed
        BadMasks old; old.clear();
        std::array<std::array<uint32_t, 13 * 3>, 11> hist_old{};     // partial (nu <= 12) block histograms, old words once
        for (const auto& pc : B.cw) {
            if (!pc.second) continue;
            int v = pc.first, m1 = mask_n1(pc.second), mz = mask_nz(pc.second);
            add_bad(v, m1, mz, old);
            if (v <= 12) for (int b = 0; b < 11; b++) hist_old[b][v * 3 + (((m1 >> b) & 1) ? 2 : ((mz >> b) & 1))]++;
        }
        long long nonorderly = 0;
        int m = (int)B.q.size();   // 4
        std::vector<std::array<Word, 16>> T(m);
        for (int i = 0; i < m; i++) for (int a = 0; a < 16; a++) T[i][a] = scale(a, B.q[i]);
        std::vector<int> ctr(m, 0);
        Word x = 0;
        long long total = 1; for (int i = 0; i < m; i++) total *= 16;
        Word newbit = (Word)1 << 40;
        for (long long it = 0; it < total; it++) {
            S.cand++;
            if (normsum(x) == 1) {
                S.iso++;
                if (rot) {
                    Word kx = RG.reduce(x);
                    bool rep = true;
                    for (int a : ZETA) if (RG.reduce(scale(a, x)) < kx) { rep = false; break; }
                    if (!rep) { S.rot_skipped++; goto next_candidate; }
                }
                Word y = x | newbit;
                std::array<std::array<uint32_t, 13 * 3>, 11> hist = hist_old;
                if (B.admissible_hist(y, hist)) {
                    S.adm++;
                    // orderly criterion at the last level: the new block (10) must have the lexicographically smallest
                    // partial histogram (nu <= 12) of (nu(w), nu(w_b)) over the words of L = old words + 5 multiples of
                    // the new norm-class representatives (accumulated by admissible_hist in the same pass)
                    if (orderly) {
                        if (check_hist && hist_checks < 200) {
                            // direct histogram from all 65535 words of L
                            std::vector<Word> Lc = B.rows; Lc.push_back(y);
                            std::array<std::array<uint32_t, 13 * 3>, 11> direct{};
                            for (Word w : codewords(Lc)) { if (!w) continue; int v = nu(w); if (v > 12) continue; for (int b = 0; b < 11; b++) direct[b][v * 3 + NU[coord(w, b)]]++; }
                            hist_checks++;
                            if (direct != hist) { hist_bad++; fprintf(stderr, "HIST MISMATCH at class %zu\n", ci); }
                        }
                        bool acc = true;
                        for (int b = 0; b < 10 && acc; b++) if (hist[b] < hist[10]) acc = false;
                        if (!acc) { nonorderly++; S.nonorderly++; goto next_candidate; }
                    }
                    B.admissible(y, &buf);   // second pass (orderly survivors only) fills (nu, norm-1 mask, nonzero mask)
                    {
                    std::vector<Word> L = B.rows; L.push_back(y);
                    if (dual_ok(L)) {
                        S.dual_ok++;
                        BadMasks bm = old;
                        for (const auto& w : buf) add_bad(w[0], w[1], w[2], bm);
                        bool any = false;
                        for (const Arr& A : ARRS) {
                            if (arr_bad(A, bm)) continue;
                            if (!any) { any = true; S.plane_ok++; }
                            S.arr_ineq++;
                            // all inequalities hold: every word of D has weight >= 16; full enumerator decides "forced"
                            std::vector<uint64_t> gens = residual_generators(L, A);
                            weight_distribution(gens, cnt);
                            bool forced = true;
                            for (int i = 0; i <= 56; i++) if (cnt[i] != FORCED[i]) forced = false;
                            if (cnt[16] == 0 || cnt[4] || cnt[8] || cnt[12]) { fprintf(stderr, "inequalities claimed d>=16 but enumerator disagrees\n"); }
                            S.d16++;
                            if (forced) S.forced++;
                            if (forced || all_d16) {
                                fprintf(fo, "{\"class\":%zu,\"forced\":%s,\"L\":[", ci, forced ? "true" : "false");
                                for (int r = 0; r < 4; r++) fprintf(fo, "%s\"%s\"", r ? "," : "", rowhex(L[r], 11).c_str());
                                fprintf(fo, "],\"F\":%d,\"plane\":%d,\"Q\":%d", A.F, A.plane, A.Q);
                                if (full) {
                                    fprintf(fo, ",\"gens\":[");
                                    for (size_t g = 0; g < gens.size(); g++) fprintf(fo, "%s\"%014llx\"", g ? "," : "", (unsigned long long)gens[g]);
                                    fprintf(fo, "],\"enum\":{");
                                    bool first = true;
                                    for (int i = 0; i <= 56; i++) if (cnt[i]) { fprintf(fo, "%s\"%d\":%lld", first ? "" : ",", i, cnt[i]); first = false; }
                                    fprintf(fo, "}");
                                }
                                fprintf(fo, "}\n");
                                fflush(fo);
                            }
                        }
                    }
                    }
                }
            }
            next_candidate:
            for (int i = 0; i < m; i++) {
                x ^= T[i][ctr[i]];
                ctr[i] = (ctr[i] + 1) & 15;
                x ^= T[i][ctr[i]];
                if (ctr[i]) break;
            }
        }
        if (S.cls % 10 == 0 || S.cls <= 5) {
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            fprintf(stderr, "[final %d/%d] class %zu/%zu done=%lld cand=%lld iso=%lld adm=%lld nonorderly=%lld dual=%lld arr_ok=%lld d16=%lld forced=%lld (%.0fs)\n",
                    shard, nshard, ci, classes.size(), S.cls, S.cand, S.iso, S.adm, S.nonorderly, S.dual_ok, S.arr_ineq, S.d16, S.forced, el);
        }
        (void)nonorderly;
    }
    fclose(fo);
    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("final %d/%d: classes %lld, candidates %lld, isotropic %lld, admissible %lld, non-orderly %lld, dual_ok %lld, L with some arrangement %lld, arrangements passing all inequalities %lld, d16 %lld, forced %lld (%.0fs) -> %s; rotation-skipped %lld\n",
           shard, nshard, S.cls, S.cand, S.iso, S.adm, S.nonorderly, S.dual_ok, S.plane_ok, S.arr_ineq, S.d16, S.forced, el, out, S.rot_skipped);
    if (check_hist) printf("hist checks %lld, mismatches %lld\n", hist_checks, hist_bad);
    return 0;
}

// ------------------------------------------------------------------------------------------------ gates mode
// Parent count gate: Q = D^perp / D (dim 14, quadratic form q = wt/2 mod 2), the 8128 classes with q = 1, and the
// classes hit by weight-10 words of D^perp (found by the 5+5 syndrome census over the C(56,5) coordinate 5-subsets:
// y = T u T' with equal D-syndromes and disjoint supports; every weight-10 dual word arises 126 times).  G14 = the
// unhit q=1 classes; a parent needs |G14| >= 120 (its 120 weight-2 frame images) and a 15-clique in the XOR graph.
struct GateResult { int g14, edges, omega; long long npairs; uint64_t prof; };
static std::vector<uint32_t> g_cnt;     // 2^21 bucket counts / offsets
static std::vector<uint16_t> g_labs;
static std::vector<uint64_t> g_masks;

static GateResult residual_gates(const std::vector<uint64_t>& gens) {
    const int n = 56, K = (int)gens.size();
    // D^perp basis (35 vectors) by column elimination
    uint32_t col[56];
    for (int j = 0; j < n; j++) { uint32_t c = 0; for (int i = 0; i < K; i++) c |= (uint32_t)((gens[i] >> j) & 1) << i; col[j] = c; }
    std::vector<std::pair<uint32_t, uint64_t>> piv;    // (image, combination) with distinct leading bits
    std::vector<uint64_t> perp;
    for (int j = 0; j < n; j++) {
        uint32_t img = col[j]; uint64_t combo = 1ULL << j;
        bool placed = false;
        while (img) {
            int h = 31 - __builtin_clz(img);
            bool found = false;
            for (auto& p : piv) if ((31 - __builtin_clz(p.first)) == h) { img ^= p.first; combo ^= p.second; found = true; break; }
            if (!found) { piv.push_back({img, combo}); placed = true; break; }
        }
        if (!placed && !img) perp.push_back(combo);
    }
    if ((int)perp.size() != n - K) { fprintf(stderr, "perp dim %zu\n", perp.size()); exit(1); }
    // Y: perp vectors independent modulo D
    std::vector<uint64_t> ech = rref2(gens);
    std::vector<std::pair<int, uint64_t>> pv;   // (leading bit, vector)
    for (uint64_t r : ech) pv.push_back({63 - __builtin_clzll(r), r});
    std::vector<uint64_t> Y;
    for (uint64_t v : perp) {
        uint64_t w = v;
        while (w) {
            int h = 63 - __builtin_clzll(w);
            bool found = false;
            for (auto& p : pv) if (p.first == h) { w ^= p.second; found = true; break; }
            if (!found) { pv.push_back({h, w}); Y.push_back(v); break; }
        }
    }
    if (Y.size() != 14) { fprintf(stderr, "Q dim %zu\n", Y.size()); exit(1); }
    uint16_t lam[56];
    for (int j = 0; j < n; j++) { uint16_t l = 0; for (int k = 0; k < 14; k++) l |= (uint16_t)((Y[k] >> j) & 1) << k; lam[j] = l; }
    // q on labels
    static std::vector<uint8_t> qlab; qlab.assign(1 << 14, 0);
    {
        std::vector<uint64_t> reps(1 << 14, 0); std::vector<uint16_t> labs(1 << 14, 0);
        for (int i = 0; i < 14; i++) {
            int h = 1 << i; uint16_t L = 0;
            for (int j = 0; j < n; j++) if ((Y[i] >> j) & 1) L ^= lam[j];
            for (int t = 0; t < h; t++) { reps[h + t] = reps[t] ^ Y[i]; labs[h + t] = labs[t] ^ L; }
        }
        for (int t = 0; t < (1 << 14); t++) qlab[labs[t]] = (uint8_t)((__builtin_popcountll(reps[t]) / 2) & 1);
    }
    // census
    const uint32_t NS = 1u << K;
    g_cnt.assign(NS + 1, 0);
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) { uint32_t s2 = col[a] ^ col[b];
        for (int c = b + 1; c < n; c++) { uint32_t s3 = s2 ^ col[c];
            for (int d = c + 1; d < n; d++) { uint32_t s4 = s3 ^ col[d];
                for (int e = d + 1; e < n; e++) g_cnt[(s4 ^ col[e]) + 1]++; } } }
    for (uint32_t s = 0; s < NS; s++) g_cnt[s + 1] += g_cnt[s];
    size_t total = g_cnt[NS];
    g_labs.resize(total); g_masks.resize(total);
    std::vector<uint32_t> pos(g_cnt.begin(), g_cnt.end() - 1);
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) { uint32_t s2 = col[a] ^ col[b]; uint16_t l2 = lam[a] ^ lam[b]; uint64_t m2 = (1ULL << a) | (1ULL << b);
        for (int c = b + 1; c < n; c++) { uint32_t s3 = s2 ^ col[c]; uint16_t l3 = l2 ^ lam[c]; uint64_t m3 = m2 | (1ULL << c);
            for (int d = c + 1; d < n; d++) { uint32_t s4 = s3 ^ col[d]; uint16_t l4 = l3 ^ lam[d]; uint64_t m4 = m3 | (1ULL << d);
                for (int e = d + 1; e < n; e++) { uint32_t s = s4 ^ col[e]; uint32_t p = pos[s]++; g_labs[p] = l4 ^ lam[e]; g_masks[p] = m4 | (1ULL << e); } } } }
    static std::vector<uint8_t> hit; hit.assign(1 << 14, 0);
    long long npairs = 0;
    for (uint32_t s = 0; s < NS; s++) {
        uint32_t lo = g_cnt[s], hi = g_cnt[s + 1];
        for (uint32_t i = lo; i < hi; i++) for (uint32_t j = i + 1; j < hi; j++) if (!(g_masks[i] & g_masks[j])) { npairs++; hit[g_labs[i] ^ g_labs[j]] = 1; }
    }
    std::vector<int> G;
    for (int l = 0; l < (1 << 14); l++) if (qlab[l] && !hit[l]) G.push_back(l);
    int edges = 0;
    std::vector<std::vector<int>> adj(G.size());
    for (size_t i = 0; i < G.size(); i++) for (size_t j = i + 1; j < G.size(); j++)
        if (qlab[G[i] ^ G[j]] && !hit[G[i] ^ G[j]]) { edges++; adj[i].push_back((int)j); adj[j].push_back((int)i); }
    // clique number of the XOR graph (a parent frame needs a 15-clique)
    int omega = G.empty() ? 0 : 1;
    {
        std::vector<char> in(G.size(), 0);
        std::function<void(std::vector<int>&, int)> grow = [&](std::vector<int>& cand, int size) {
            if (size > omega) omega = size;
            if (size + (int)cand.size() <= omega) return;
            for (size_t k = 0; k < cand.size(); k++) {
                if (size + (int)(cand.size() - k) <= omega) return;
                int v = cand[k];
                std::vector<int> nxt;
                for (size_t t = k + 1; t < cand.size(); t++) {
                    int u = cand[t];
                    for (int z : adj[v]) if (z == u) { nxt.push_back(u); break; }
                }
                grow(nxt, size + 1);
            }
        };
        for (size_t v = 0; v < G.size(); v++) {
            std::vector<int> cand;
            for (int u : adj[v]) if (u > (int)v) cand.push_back(u);
            grow(cand, 1);
        }
        (void)in;
    }
    // cheap residual invariant: sorted per-coordinate counts of weight-16 words
    long long prof[56] = {0};
    { uint64_t w = 0; for (uint64_t i = 1; i < (1ULL << K); i++) { w ^= gens[__builtin_ctzll(i)]; if (__builtin_popcountll(w) == 16) { uint64_t x = w; while (x) { prof[__builtin_ctzll(x)]++; x &= x - 1; } } } }
    std::vector<uint64_t> pr(prof, prof + 56); std::sort(pr.begin(), pr.end());
    GateResult R; R.g14 = (int)G.size(); R.edges = edges; R.omega = omega; R.npairs = npairs; R.prof = hash_seq(pr).a;
    return R;
}

// The five rotations of the new block 10 (multiplication of coordinate 10 by a fifth root of unity, i.e. a cyclic shift
// of its 5 binary coordinates) map L = <G, [x,1]> to <G, [zeta x, 1]> and fix the arrangement (fixed-code words are
// constant on blocks), so the five hits share one residual up to a coordinate permutation.  Key = the smallest
// representative of {zeta x mod G}, reduced against the RREF of G.
static Word mu5_key(const std::vector<Word>& L) {
    RrefG RG(std::vector<Word>(L.begin(), L.begin() + 3), 11);
    Word x = L[3] & (((Word)1 << 40) - 1);
    Word best = RG.reduce(x);
    for (int a : fifth_roots_nontrivial()) { Word v = RG.reduce(scale(a, x)); if (v < best) best = v; }
    return best;
}

static bool parse_hit(const std::string& line, std::vector<Word>& L, int& F, int& plane, int& Q, size_t& cls) {
    size_t p = line.find("\"L\":[");
    if (p == std::string::npos) return false;
    L.clear();
    size_t q = p + 5;
    for (int r = 0; r < 4; r++) {
        size_t a = line.find('"', q); if (a == std::string::npos) return false;
        size_t b = line.find('"', a + 1); if (b == std::string::npos) return false;
        L.push_back(strtoull(line.substr(a + 1, b - a - 1).c_str(), nullptr, 16));
        q = b + 1;
    }
    auto getint = [&](const char* key, int& v) { size_t k = line.find(key); if (k == std::string::npos) return false; v = atoi(line.c_str() + k + strlen(key)); return true; };
    int c = 0;
    if (!getint("\"F\":", F) || !getint("\"plane\":", plane) || !getint("\"Q\":", Q)) return false;
    getint("\"class\":", c); cls = (size_t)c;
    return true;
}

static int cmd_gates(int argc, char** argv) {
    if (argc < 4) { fprintf(stderr, "usage: gates HITS.jsonl OUT.jsonl [--limit K] [--mu5]\n"); return 1; }
    long limit = -1; bool mu5 = false;
    for (int a = 4; a < argc; a++) {
        if (!strcmp(argv[a], "--limit") && a + 1 < argc) limit = atol(argv[++a]);
        else if (!strcmp(argv[a], "--mu5")) mu5 = true;      // skip hits equivalent to an earlier one by a block-10 rotation
        else { fprintf(stderr, "bad arg %s\n", argv[a]); return 1; }
    }
    std::set<std::tuple<size_t, int, int, int, Word>> seen;
    long dups = 0;
    init_arrangements();
    std::vector<int> arr_index(2048 * 30, -1);
    for (size_t i = 0; i < ARRS.size(); i++) arr_index[ARRS[i].F * 30 + ARRS[i].plane] = (int)i;
    FILE* fi = fopen(argv[2], "r"); if (!fi) { fprintf(stderr, "cannot open %s\n", argv[2]); return 1; }
    FILE* fo = fopen(argv[3], "a"); if (!fo) { fprintf(stderr, "cannot open %s\n", argv[3]); return 1; }
    char* buf = nullptr; size_t cap = 0; ssize_t len;
    long done = 0, bad = 0; int maxg = 0;
    auto t0 = std::chrono::steady_clock::now();
    while ((len = getline(&buf, &cap, fi)) > 0) {
        if (limit >= 0 && done >= limit) break;
        std::string line(buf, len);
        std::vector<Word> L; int F, plane, Q; size_t cls;
        if (!parse_hit(line, L, F, plane, Q, cls)) { bad++; continue; }
        if (mu5 && !seen.insert(std::make_tuple(cls, F, plane, Q, mu5_key(L))).second) { dups++; continue; }
        const Arr& A = ARRS[arr_index[F * 30 + plane]];
        std::vector<uint64_t> gens = residual_generators(L, A);
        GateResult R = residual_gates(gens);
        done++;
        if (R.g14 > maxg) maxg = R.g14;
        fprintf(fo, "{\"class\":%zu,\"L\":[", cls);
        for (int r = 0; r < 4; r++) fprintf(fo, "%s\"%s\"", r ? "," : "", rowhex(L[r], 11).c_str());
        fprintf(fo, "],\"F\":%d,\"plane\":%d,\"Q\":%d,\"G14\":%d,\"edges\":%d,\"omega\":%d,\"B10_ok\":%s,\"prof\":\"%016llx\"}\n", F, plane, Q, R.g14, R.edges,
                R.omega, R.npairs == 126LL * 34496 ? "true" : "false", (unsigned long long)R.prof);
        if (done % 200 == 0) { fflush(fo); fprintf(stderr, "[gates] %ld hits, max G14 %d (%.0fs)\n", done, maxg, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); }
    }
    free(buf); fclose(fi); fclose(fo);
    printf("gates: %ld hits processed, %ld rotation duplicates skipped, %ld unparsable, max |G14| %d (%.0fs) -> %s\n", done, dups, bad, maxg, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(), argv[3]);
    return 0;
}

// ---------------------------------------------------------------------------------------------------- selftest
static Word random_g0_image(const std::vector<Word>& rows, int n, std::mt19937_64& rng, std::vector<Word>& out) {
    // random block permutation, block rotations (mu_5 scalars), F_16 change of basis
    std::vector<int> perm(n); for (int i = 0; i < n; i++) perm[i] = i;
    std::shuffle(perm.begin(), perm.end(), rng);
    std::vector<int> mu(n);
    std::vector<int> fifth; for (int a = 1; a < 16; a++) if (NORM[a] == 1) fifth.push_back(a);
    for (int i = 0; i < n; i++) mu[i] = fifth[rng() % 5];
    out.clear();
    for (Word r : rows) { Word w = 0; for (int i = 0; i < n; i++) w |= (Word)MUL[mu[i]][coord(r, i)] << (4 * perm[i]); out.push_back(w); }
    // random invertible combination
    int j = (int)out.size();
    for (int it = 0; it < 20; it++) {
        int a = rng() % j, b = rng() % j; int c = 1 + rng() % 15;
        if (a != b) out[a] ^= scale(c, out[b]);
        else { int s = 1 + rng() % 15; out[a] = scale(s, out[a]); }
    }
    return 0;
}

static int cmd_selftest() {
    // tables
    printf("MUL[2][*]:"); for (int b = 0; b < 16; b++) printf(" %d", MUL[2][b]); printf("\n");
    printf("CONJ:"); for (int a = 0; a < 16; a++) printf(" %d", CONJ[a]); printf("\n");
    printf("NORM:"); for (int a = 0; a < 16; a++) printf(" %d", NORM[a]); printf("\n");
    printf("LIFT:"); for (int a = 0; a < 16; a++) printf(" %d", LIFT[a]); printf("\n");
    printf("LAMBDA: %d %d %d\n", LAMBDA[0], LAMBDA[1], LAMBDA[2]);
    std::mt19937_64 rng(12345);
    // canonical form invariance on random HSO codes
    init_arrangements();
    int bad = 0, tests = 0;
    for (int trial = 0; trial < 30; trial++) {
        int n = 8 + trial % 4, j = 1 + trial % 3;
        if (n - 2 * j < 0) continue;
        // random totally isotropic j-space: greedy
        std::vector<Word> rows;
        int guard = 0;
        while ((int)rows.size() < j && guard++ < 10000) {
            std::vector<Word> q = quotient_basis(rows, n);
            Word x = 0; for (Word v : q) x ^= scale(rng() % 16, v);
            if (!x || normsum(x) != 0) continue;
            std::vector<Word> t = rows; t.push_back(x);
            std::vector<Vec> tv; for (Word w : t) tv.push_back(unpack(w, n));
            if (rank16(tv) != (int)t.size()) continue;
            rows = t;
        }
        if ((int)rows.size() < j) continue;
        for (Word u : rows) for (Word v : rows) if (herm(u, v, n)) { printf("not isotropic!\n"); return 1; }
        Key h0 = canon_code(rows, n);
        for (int rep = 0; rep < 5; rep++) {
            std::vector<Word> img; random_g0_image(rows, n, rng, img);
            if (rep == 4) for (auto& w : img) w = frob(w, n);
            Key h1 = canon_code(img, n);
            tests++;
            if (!(h1 == h0)) { bad++; printf("canon mismatch trial %d rep %d (n=%d j=%d)\n", trial, rep, n, j); }
        }
        // a different code (perturb one coordinate's scalar outside mu_5 when it changes norms): hash differs
        std::vector<Word> other = rows;
        int c0 = coord(other[0], 0);
        if (c0) {   // scale one coordinate by an element of norm != 1 (not a block rotation): the hash must change
            other[0] = setcoord(other[0], 0, MUL[LAMBDA[1]][c0]);
            if (canon_code(other, n) == h0) printf("warning: perturbed code has equal hash (n=%d j=%d)\n", n, j);
        }
    }
    printf("canonical form: %d/%d invariance tests passed\n", tests - bad, tests);
    // inequality family vs direct weight computation on random (L, arrangement) pairs
    int mism = 0, pairs = 0, d16 = 0;
    for (int trial = 0; trial < 300; trial++) {
        std::vector<Word> L;
        int guard = 0;
        while ((int)L.size() < 4 && guard++ < 10000) {
            std::vector<Word> q = quotient_basis(L, 11);
            Word x = 0; for (Word v : q) x ^= scale(rng() % 16, v);
            if (!x || normsum(x) != 0) continue;
            std::vector<Word> t = L; t.push_back(x);
            std::vector<Vec> tv; for (Word w : t) tv.push_back(unpack(w, 11));
            if (rank16(tv) != (int)t.size()) continue;
            L = t;
        }
        if ((int)L.size() < 4) continue;
        const Arr& A = ARRS[rng() % ARRS.size()];
        // direct: minimum weight of D over all words via enumerator
        std::vector<uint64_t> gens = residual_generators(L, A);
        long long cnt[57]; weight_distribution(gens, cnt);
        int dmin = 57; for (int i = 1; i <= 56; i++) if (cnt[i]) { dmin = i; break; }
        // inequalities over all nonzero words of L (direct, unoptimised)
        std::vector<Word> cw = codewords(L);
        bool ineq = true;
        int blocks[7], nb = 0;
        for (int i = 0; i < 11; i++) if ((A.F >> i) & 1) blocks[nb++] = i;
        std::vector<std::pair<int, int>> sets;   // (mask, bound) ; point handled in bound
        sets.push_back({A.Q, 2}); sets.push_back({A.F, 10}); sets.push_back({(1 << 11) - 1, 20});
        for (int l = 0; l < 7; l++) {
            int line = (1 << blocks[FANO[A.plane][l][0]]) | (1 << blocks[FANO[A.plane][l][1]]) | (1 << blocks[FANO[A.plane][l][2]]);
            int comp = A.F ^ line;
            sets.push_back({line, 0}); sets.push_back({comp, 2}); sets.push_back({line | A.Q, 10}); sets.push_back({comp | A.Q, 12});
        }
        for (Word w : cw) {
            if (!w) continue;
            int v = nu(w), m1 = mask_n1(w), mz = mask_nz(w);
            if (v < 8) { ineq = false; break; }
            for (auto& s : sets) { int ex = 2 * (__builtin_popcount(mz & s.first) + __builtin_popcount(m1 & s.first)) - v; if (ex > s.second) { ineq = false; break; } }
            if (!ineq) break;
        }
        pairs++;
        if (ineq != (dmin >= 16)) { mism++; printf("inequality mismatch: ineq=%d dmin=%d\n", (int)ineq, dmin); }
        // word-level check of wt(f + e(x)) = p + 5|S| + 2 nu(x) - 4 nu_S(x) for all 32 fixed words and 50 random x
        std::vector<uint64_t> fixedgens(gens.begin(), gens.begin() + 5);
        for (int fi = 0; fi < 32; fi++) {
            uint64_t f = 0; for (int b = 0; b < 5; b++) if ((fi >> b) & 1) f ^= fixedgens[b];
            int Smask = 0; for (int i = 0; i < 11; i++) if ((f >> (5 * i)) & 1) Smask |= 1 << i;
            int p = (int)((f >> 55) & 1);
            for (int r = 0; r < 50; r++) {
                Word x = cw[rng() % cw.size()];
                int v = nu(x), m1 = mask_n1(x), mz = mask_nz(x);
                int nuS = __builtin_popcount(mz & Smask) + __builtin_popcount(m1 & Smask);
                int formula = p + 5 * __builtin_popcount(Smask) + 2 * v - 4 * nuS;
                int direct = __builtin_popcountll(f ^ binimg(x, 11));
                if (formula != direct) { mism++; printf("weight formula mismatch: %d vs %d\n", formula, direct); }
            }
        }
        if (dmin >= 16) d16++;
        // sanity: self-orthogonality and doubly-evenness of D
        for (size_t a = 0; a < gens.size(); a++) { if (__builtin_popcountll(gens[a]) % 4) { printf("generator not doubly even\n"); break; } for (size_t b = 0; b < gens.size(); b++) if (__builtin_popcountll(gens[a] & gens[b]) % 2) { printf("not self-orthogonal\n"); break; } }
    }
    printf("inequalities vs enumerator: %d pairs, %d mismatches, %d with d>=16\n", pairs, mism, d16);
    return (bad || mism) ? 1 : 0;
}

static int cmd_canon(int argc, char** argv) {
    std::vector<Word> rows;
    int n = 0;
    for (int a = 2; a < argc; a++) { rows.push_back(strtoull(argv[a], nullptr, 16)); n = std::max(n, (int)strlen(argv[a])); }
    // n = number of coordinates: hex digits = coordinates (one nibble each), possibly padded to even
    if (argc > 2) { int len = (int)strlen(argv[2]); n = len; }
    Key h = canon_code(rows, n);
    printf("%016llx%016llx\n", (unsigned long long)h.a, (unsigned long long)h.b);
    return 0;
}

// mass IN OUT.txt [i/N]: per class "index n j |Stab_G0| frobenius_factor nonzero_columns hash_ok" for the mass formula
// sum over classes of |G0 x| <Frob>| / (|Stab_G0| * factor) = number of labelled codes; the factor counts the
// Frobenius powers f with Frob^f(X) G0-equivalent to X, and hash_ok checks the stored hash against the minimum over
// all four Frobenius images
static int cmd_mass(int argc, char** argv) {
    if (argc < 4) { fprintf(stderr, "usage: mass IN OUT.txt [i/N]\n"); return 1; }
    int shard = 0, nshard = 1;
    if (argc > 4 && sscanf(argv[4], "%d/%d", &shard, &nshard) != 2) { fprintf(stderr, "bad shard\n"); return 1; }
    std::vector<Rec> classes = read_classes(argv[2]);
    FILE* fo = fopen(argv[3], "w");
    if (!fo) { fprintf(stderr, "cannot write %s\n", argv[3]); return 1; }
    auto t0 = std::chrono::steady_clock::now();
    long long done = 0, bad = 0;
    for (size_t ci = 0; ci < classes.size(); ci++) {
        if ((int)(ci % nshard) != shard) continue;
        std::vector<Word> r = rec_rows(classes[ci]);
        int n = classes[ci].n, j = classes[ci].j;
        double g0 = 0;
        Key k[4];
        for (int f = 0; f < 4; f++) {
            k[f] = canon_once(r, n, f == 0 ? &g0 : nullptr);
            for (auto& w : r) w = frob(w, n);
        }
        // the stored hash is the minimum over the Frobenius images that canon_code selects by orientation
        int ori = frob_orientation(rec_rows(classes[ci]));
        int factor = 0;
        Key best{~0ULL, ~0ULL};
        for (int f = 0; f < 4; f++) {
            if (k[f] == k[0]) factor++;
            bool need = (ori == 0) || (ori == 1 && (f % 2 == 0)) || (ori == 2 && (f % 2 == 1));
            if (need && k[f] < best) best = k[f];
        }
        int nz = 0;
        for (Word w : rec_rows(classes[ci])) nz |= mask_nz(w);
        bool ok = best == classes[ci].h;
        bad += !ok;
        fprintf(fo, "%zu %d %d %.0f %d %d %d\n", ci, n, j, g0, factor, __builtin_popcount(nz), ok ? 1 : 0);
        if (++done % 20000 == 0) {
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            fprintf(stderr, "[mass %d/%d] %lld classes (%.0fs)\n", shard, nshard, done, el);
        }
    }
    fclose(fo);
    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("mass %d/%d: %lld classes, hash mismatches %lld (%.0fs) -> %s\n", shard, nshard, done, bad, el, argv[3]);
    return 0;
}

// dgens HITS.jsonl OUT.txt: the 21 generators of D (56-bit hex, one line per hit) for every hit line of `final`
static bool parse_hit(const std::string& line, std::vector<Word>& L, int& F, int& plane, int& Q, size_t& cls);
static int cmd_dgens(int argc, char** argv) {
    if (argc < 4) { fprintf(stderr, "usage: dgens HITS.jsonl OUT.txt\n"); return 1; }
    init_arrangements();
    std::vector<int> index_of(1 << 11, -1);
    FILE* fi = fopen(argv[2], "r");
    FILE* fo = fopen(argv[3], "w");
    if (!fi || !fo) { fprintf(stderr, "cannot open files\n"); return 1; }
    char buf[4096];
    long long cnt = 0;
    while (fgets(buf, sizeof buf, fi)) {
        std::vector<Word> L; int F, plane, Q; size_t cls;
        if (!parse_hit(buf, L, F, plane, Q, cls)) continue;
        const Arr* A = nullptr;
        for (const Arr& a : ARRS) if (a.F == F && a.plane == plane) { A = &a; break; }
        if (!A || A->Q != Q) { fprintf(stderr, "arrangement not found\n"); return 1; }
        std::vector<uint64_t> gens = residual_generators(L, *A);
        if (rank2(gens) != 21) { fprintf(stderr, "rank != 21\n"); return 1; }
        fprintf(fo, "%zu", cls);
        for (uint64_t g : gens) fprintf(fo, " %014llx", (unsigned long long)g);
        fprintf(fo, "\n");
        cnt++;
    }
    fclose(fi); fclose(fo);
    printf("dgens: %lld hits -> %s\n", cnt, argv[3]);
    return 0;
}

static int cmd_stats(int argc, char** argv) {
    if (argc < 3) return 1;
    std::vector<Rec> v = read_classes(argv[2]);
    printf("%s: %zu classes", argv[2], v.size());
    if (!v.empty()) printf(" (n=%d, j=%d)", v[0].n, v[0].j);
    printf("\n");
    int show = argc > 3 ? atoi(argv[3]) : 0;
    for (int i = 0; i < show && i < (int)v.size(); i++) { printf("  "); for (int r = 0; r < v[i].j; r++) printf("%s ", rowhex(v[i].rows[r], v[i].n).c_str()); printf(" %016llx%016llx\n", (unsigned long long)v[i].h.a, (unsigned long long)v[i].h.b); }
    return 0;
}

int main(int argc, char** argv) {
    init_tables();
    if (argc < 2) { fprintf(stderr, "modes: level1 | extend | merge | final | canon | stats | selftest\n"); return 1; }
    std::string mode = argv[1];
    if (mode == "level1") return argc >= 3 ? cmd_level1(argv[2]) : 1;
    if (mode == "extend") return cmd_extend(argc, argv);
    if (mode == "merge") return cmd_merge(argc, argv);
    if (mode == "final") return cmd_final(argc, argv);
    if (mode == "gates") return cmd_gates(argc, argv);
    if (mode == "canon") return cmd_canon(argc, argv);
    if (mode == "stats") return cmd_stats(argc, argv);
    if (mode == "mass") return cmd_mass(argc, argv);
    if (mode == "dgens") return cmd_dgens(argc, argv);
    if (mode == "selftest") return cmd_selftest();
    fprintf(stderr, "unknown mode %s\n", mode.c_str());
    return 1;
}
