// Recursive classification of Hermitian self-dual codes over GF(q^2) by the
// literal universal building-up step, with distance-graded parent census.
//
// Child of a parent D (self-dual, length n' = 2m, basis rows g_1..g_m):
//     H_c(delta; D) = [ 1        0        delta ]
//                     [ -gamma_i c*gamma_i g_i  ],  gamma_i = <g_i, delta>,
// with c c^q = -1 and <delta, delta> = -1.  With the pair and c fixed, the
// distinct literal children of D are indexed by (e, v): e != 0 in a fixed
// complement E of D (the functional <., delta>|_D) and v = <d, e> where
// delta = e + d, d in D, subject to v + v^q = -1 - <e,e>; there are
// q (Q^m - 1) of them.  A child has d >= d0 iff (D has d >= d0-2 and)
//   (i)  <w, delta> != 0 for every word w of D of weight d0-2 or d0-1, and
//   (ii) every word y = delta + r (r in D) has wt(y) >= d0-2, and
//        wt(y) = d0-2 implies <r, delta> not in {0, 1}.
// Since every labelled code with d >= 3 has rank two on the fixed pair, the
// census identity  sum_U |Mon_n|/|Aut U| = sum_P |Mon_{n-2}|/|Aut P| N_{d0}(P)
// certifies a distance-restricted level; full levels close the mass formula.
//
// Equivalence: unitary monomial (permutations, norm-one scalings), no
// Frobenius.  Canonical form: the pipeline's unitary-equivalence graph
// (magma/hermitian_prime_square_graph.m): per coordinate Q-1 symbol vertices
// w^(c + (q-1)p) with directed gadget edges p -> p+1 and c -> c+1 (directed
// edges subdivided into tail/head colour cells, as cpp/gf4_graph_input.cpp),
// and one vertex per nonzero codeword of weight <= L (L least such that these
// words span the code).  Canonical labelling and automorphisms: Traces.
//
// Modes (I/O lines, space separated):
//   step  --q Q --in P --d0 D --shard i --nshards N --out F
//     parent line : P idx n k aut d ngens G[k*n] (perm[n] u[n])*ngens
//     output      : C key n k aut d ngens G (perm u)* ; N idx heads orbits Nd0 Nge3
//   final --q Q --in P --d0 D --shard i --nshards N --out F   (sieve, no canonicalization)
//     output      : F idx projective_functionals sieve_survivors heads_tested Nd0
//   canon --q Q --in codes --out F   (code line: n k G[k*n]) -> C lines
//
// Build: c++ -O3 -std=c++17 -I/opt/homebrew/include/nauty hermitian_universal_census.cpp
//        -L/opt/homebrew/lib -lnauty -o hucensus
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <unistd.h>
#include <functional>
#include <map>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include <CommonCrypto/CommonDigest.h>

extern "C" {
#include "traces.h"
}

typedef unsigned char u8;

// ---------------------------------------------------------------- field
static int P_, E_, Q, QB;
static u8 ADD[64][64], SUB[64][64], MUL[64][64], NEG[64], INV[64], CONJ[64], NRM[64], TR[64];
static u8 PRIM;            // primitive element w
static int LOGW[64];       // log_w
static u8 POWW[128];
static u8 CPAIR;           // c with c c^q = -1

static void field_init(int q) {
    std::vector<int> red;
    QB = q;
    if (q == 2) { P_ = 2; E_ = 2; red = {1, 1}; }
    else if (q == 3) { P_ = 3; E_ = 2; red = {1, 0}; }
    else if (q == 4) { P_ = 2; E_ = 4; red = {1, 1, 0, 0}; }
    else if (q == 5) { P_ = 5; E_ = 2; red = {2, 0}; }
    else if (q == 7) { P_ = 7; E_ = 2; red = {1, 0}; }
    else { fprintf(stderr, "unsupported q\n"); exit(2); }
    Q = 1;
    for (int i = 0; i < E_; i++) Q *= P_;
    auto dig = [&](int a, int *d) { for (int i = 0; i < E_; i++) { d[i] = a % P_; a /= P_; } };
    auto und = [&](const int *d) { int a = 0; for (int i = E_ - 1; i >= 0; i--) a = a * P_ + d[i]; return a; };
    for (int a = 0; a < Q; a++)
        for (int b = 0; b < Q; b++) {
            int da[8], db[8], dc[8];
            dig(a, da); dig(b, db);
            for (int i = 0; i < E_; i++) dc[i] = (da[i] + db[i]) % P_;
            ADD[a][b] = (u8)und(dc);
            for (int i = 0; i < E_; i++) dc[i] = ((da[i] - db[i]) % P_ + P_) % P_;
            SUB[a][b] = (u8)und(dc);
            long long pr[16] = {0};
            for (int i = 0; i < E_; i++)
                for (int j = 0; j < E_; j++) pr[i + j] += da[i] * db[j];
            for (int deg = 2 * E_ - 2; deg >= E_; deg--) {
                long long c = pr[deg] % P_;
                pr[deg] = 0;
                if (c) for (int i = 0; i < E_; i++) pr[deg - E_ + i] -= c * red[i];
            }
            for (int i = 0; i < E_; i++) dc[i] = (int)(((pr[i] % P_) + P_) % P_);
            MUL[a][b] = (u8)und(dc);
        }
    for (int a = 0; a < Q; a++) {
        NEG[a] = SUB[0][a];
        INV[a] = 0;
        for (int b = 1; b < Q; b++) if (MUL[a][b] == 1) INV[a] = (u8)b;
        u8 c = 1;
        for (int i = 0; i < q; i++) c = MUL[c][a];
        CONJ[a] = a ? c : 0;
        NRM[a] = MUL[a][CONJ[a]];
        TR[a] = ADD[a][CONJ[a]];
    }
    PRIM = 0;
    for (int a = 2; a < Q && !PRIM; a++) {
        u8 c = (u8)a; int ord = 1;
        while (c != 1) { c = MUL[c][a]; ord++; }
        if (ord == Q - 1) PRIM = (u8)a;
    }
    u8 c = 1;
    for (int e = 0; e < Q - 1; e++) { POWW[e] = c; LOGW[c] = e; c = MUL[c][PRIM]; }
    CPAIR = 0;
    for (int a = 1; a < Q; a++) if (NRM[a] == NEG[1]) { CPAIR = (u8)a; break; }
}

static u8 herm(const u8 *x, const u8 *y, int n) {
    u8 s = 0;
    for (int i = 0; i < n; i++) s = ADD[s][MUL[x[i]][CONJ[y[i]]]];
    return s;
}

// ---------------------------------------------------------------- linear algebra
static int rank_of(std::vector<u8> M, int rows, int cols) {
    int r = 0;
    for (int c = 0; c < cols && r < rows; c++) {
        int piv = -1;
        for (int i = r; i < rows; i++) if (M[i * cols + c]) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != r) for (int j = 0; j < cols; j++) std::swap(M[piv * cols + j], M[r * cols + j]);
        u8 iv = INV[M[r * cols + c]];
        for (int j = 0; j < cols; j++) M[r * cols + j] = MUL[M[r * cols + j]][iv];
        for (int i = r + 1; i < rows; i++) {
            u8 f = M[i * cols + c];
            if (!f) continue;
            for (int j = c; j < cols; j++) M[i * cols + j] = SUB[M[i * cols + j]][MUL[f][M[r * cols + j]]];
        }
        r++;
    }
    return r;
}

// left kernel {a : a M = 0}, M rows x cols
static std::vector<std::vector<u8>> left_kernel(const std::vector<u8> &M, int rows, int cols) {
    std::vector<u8> T(cols * rows);
    for (int i = 0; i < rows; i++)
        for (int j = 0; j < cols; j++) T[j * rows + i] = M[i * cols + j];
    // right nullspace of T (cols x rows)
    std::vector<int> pivcol;
    int r = 0;
    for (int c = 0; c < rows && r < cols; c++) {
        int piv = -1;
        for (int i = r; i < cols; i++) if (T[i * rows + c]) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != r) for (int j = 0; j < rows; j++) std::swap(T[piv * rows + j], T[r * rows + j]);
        u8 iv = INV[T[r * rows + c]];
        for (int j = 0; j < rows; j++) T[r * rows + j] = MUL[T[r * rows + j]][iv];
        for (int i = 0; i < cols; i++) {
            if (i == r) continue;
            u8 f = T[i * rows + c];
            if (!f) continue;
            for (int j = 0; j < rows; j++) T[i * rows + j] = SUB[T[i * rows + j]][MUL[f][T[r * rows + j]]];
        }
        pivcol.push_back(c);
        r++;
    }
    std::vector<char> isp(rows, 0);
    for (int c : pivcol) isp[c] = 1;
    std::vector<std::vector<u8>> out;
    for (int f = 0; f < rows; f++) {
        if (isp[f]) continue;
        std::vector<u8> v(rows, 0);
        v[f] = 1;
        for (int i = 0; i < (int)pivcol.size(); i++) v[pivcol[i]] = NEG[T[i * rows + f]];
        out.push_back(v);
    }
    return out;
}

static bool invert(const std::vector<u8> &A, int k, std::vector<u8> &Ainv) {
    std::vector<u8> W(k * 2 * k);
    int w = 2 * k;
    for (int i = 0; i < k; i++)
        for (int j = 0; j < k; j++) { W[i * w + j] = A[i * k + j]; W[i * w + k + j] = (i == j); }
    for (int c = 0; c < k; c++) {
        int piv = -1;
        for (int i = c; i < k; i++) if (W[i * w + c]) { piv = i; break; }
        if (piv < 0) return false;
        if (piv != c) for (int j = 0; j < w; j++) std::swap(W[piv * w + j], W[c * w + j]);
        u8 iv = INV[W[c * w + c]];
        for (int j = 0; j < w; j++) W[c * w + j] = MUL[W[c * w + j]][iv];
        for (int i = 0; i < k; i++) {
            if (i == c) continue;
            u8 f = W[i * w + c];
            if (!f) continue;
            for (int j = 0; j < w; j++) W[i * w + j] = SUB[W[i * w + j]][MUL[f][W[c * w + j]]];
        }
    }
    Ainv.assign(k * k, 0);
    for (int i = 0; i < k; i++)
        for (int j = 0; j < k; j++) Ainv[i * k + j] = W[i * w + k + j];
    return true;
}

// ---------------------------------------------------------------- sha256
struct Sha256 {
    uint32_t h[8]; uint64_t len = 0; std::vector<u8> buf;
    Sha256() {
        const uint32_t init[8] = {0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19};
        memcpy(h, init, sizeof h);
    }
    static uint32_t rotr(uint32_t x, int n) { return (x >> n) | (x << (32 - n)); }
    void block(const u8 *p) {
        static const uint32_t k[64] = {
            0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
            0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
            0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
            0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2};
        uint32_t w[64];
        for (int i = 0; i < 16; i++) w[i] = (uint32_t)p[4 * i] << 24 | (uint32_t)p[4 * i + 1] << 16 | (uint32_t)p[4 * i + 2] << 8 | p[4 * i + 3];
        for (int i = 16; i < 64; i++) {
            uint32_t s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
            uint32_t s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16] + s0 + w[i - 7] + s1;
        }
        uint32_t a = h[0], b = h[1], c = h[2], d = h[3], e = h[4], f = h[5], g = h[6], hh = h[7];
        for (int i = 0; i < 64; i++) {
            uint32_t S1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25), ch = (e & f) ^ (~e & g);
            uint32_t t1 = hh + S1 + ch + k[i] + w[i];
            uint32_t S0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22), mj = (a & b) ^ (a & c) ^ (b & c);
            uint32_t t2 = S0 + mj;
            hh = g; g = f; f = e; e = d + t1; d = c; c = b; b = a; a = t1 + t2;
        }
        h[0] += a; h[1] += b; h[2] += c; h[3] += d; h[4] += e; h[5] += f; h[6] += g; h[7] += hh;
    }
    void update(const void *data, size_t n) {
        const u8 *p = (const u8 *)data;
        len += n;
        buf.insert(buf.end(), p, p + n);
        size_t off = 0;
        while (buf.size() - off >= 64) { block(&buf[off]); off += 64; }
        buf.erase(buf.begin(), buf.begin() + off);
    }
    std::string hex() {
        uint64_t bits = len * 8;
        u8 one = 0x80; update(&one, 1);
        u8 zero = 0;
        while (buf.size() != 56) update(&zero, 1);
        u8 lb[8];
        for (int i = 0; i < 8; i++) lb[i] = (u8)(bits >> (56 - 8 * i));
        update(lb, 8);
        char out[65];
        for (int i = 0; i < 8; i++) snprintf(out + 8 * i, 9, "%08x", h[i]);
        return std::string(out, 64);
    }
};

// ---------------------------------------------------------------- codes
struct Mono { std::vector<int> perm; std::vector<u8> u; };  // (phi x)[perm[j]] = u[j] x[j]

static int code_rank(const std::vector<u8> &G, int k, int n) { return rank_of(G, k, n); }

// all codewords vanishing on Z (as list), via left kernel of G restricted to Z
static void words_vanishing(const std::vector<u8> &G, int k, int n, const std::vector<int> &Z,
                            std::vector<std::vector<u8>> &out) {
    // left kernel of G_Z by eliminating the augmented rows [G_Z | I_k] (stack arrays)
    int z = (int)Z.size();
    u8 A[16][48];
    const int w = z + k;
    for (int i = 0; i < k; i++) {
        for (int t = 0; t < z; t++) A[i][t] = G[i * n + Z[t]];
        for (int t = 0; t < k; t++) A[i][z + t] = (i == t);
    }
    int r = 0;
    for (int c = 0; c < z && r < k; c++) {
        int piv = -1;
        for (int i = r; i < k; i++) if (A[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != r) for (int j = 0; j < w; j++) std::swap(A[piv][j], A[r][j]);
        u8 iv = INV[A[r][c]];
        for (int j = c; j < w; j++) A[r][j] = MUL[A[r][j]][iv];
        for (int i = 0; i < k; i++) {
            if (i == r || !A[i][c]) continue;
            u8 f = A[i][c];
            for (int j = c; j < w; j++) A[i][j] = SUB[A[i][j]][MUL[f][A[r][j]]];
        }
        r++;
    }
    std::vector<std::vector<u8>> K;
    for (int i = r; i < k; i++) K.push_back(std::vector<u8>(A[i] + z, A[i] + z + k));
    int dim = (int)K.size();
    if (!dim) return;
    long long total = 1;
    for (int i = 0; i < dim; i++) total *= Q;
    std::vector<int> coef(dim, 0);
    for (long long it = 1; it < total; it++) {
        long long t = it;
        for (int i = 0; i < dim; i++) { coef[i] = (int)(t % Q); t /= Q; }
        std::vector<u8> a(k, 0);
        for (int i = 0; i < dim; i++)
            if (coef[i])
                for (int r = 0; r < k; r++) a[r] = ADD[a[r]][MUL[(u8)coef[i]][K[i][r]]];
        std::vector<u8> w(n, 0);
        for (int r = 0; r < k; r++)
            if (a[r])
                for (int j = 0; j < n; j++) w[j] = ADD[w[j]][MUL[a[r]][G[r * n + j]]];
        out.push_back(w);
    }
}

static void for_subsets(int n, int s, const std::function<void(const std::vector<int> &)> &fn) {
    std::vector<int> c(s);
    for (int i = 0; i < s; i++) c[i] = i;
    if (s > n) return;
    while (true) {
        fn(c);
        int i = s - 1;
        while (i >= 0 && c[i] == n - s + i) i--;
        if (i < 0) break;
        c[i]++;
        for (int j = i + 1; j < s; j++) c[j] = c[j - 1] + 1;
    }
}

// minimum distance: least w such that some codeword of weight <= w exists
static int min_distance(const std::vector<u8> &G, int k, int n) {
    for (int w = 1; w <= n; w++) {
        bool found = false;
        for_subsets(n, n - w, [&](const std::vector<int> &Z) {
            if (found) return;
            int z = (int)Z.size();
            std::vector<u8> GZ(k * z);
            for (int i = 0; i < k; i++)
                for (int t = 0; t < z; t++) GZ[i * z + t] = G[i * n + Z[t]];
            if (rank_of(GZ, k, z) < k) found = true;
        });
        if (found) return w;
    }
    return n + 1;
}

static int weight(const u8 *x, int n) { int w = 0; for (int i = 0; i < n; i++) w += x[i] != 0; return w; }

// all nonzero words of weight exactly w (projective reps if proj)
static std::vector<std::vector<u8>> words_of_weight(const std::vector<u8> &G, int k, int n, int w, bool proj) {
    std::vector<std::vector<u8>> raw;
    std::unordered_set<std::string> seen;
    std::vector<std::vector<u8>> out;
    for_subsets(n, n - w, [&](const std::vector<int> &Z) {
        std::vector<std::vector<u8>> ws;
        words_vanishing(G, k, n, Z, ws);
        for (auto &x : ws) {
            if (weight(x.data(), n) != w) continue;
            std::vector<u8> y = x;
            if (proj) {
                int f = 0;
                while (!y[f]) f++;
                u8 iv = INV[y[f]];
                for (auto &v : y) v = MUL[v][iv];
            }
            std::string key((const char *)y.data(), n);
            if (seen.insert(key).second) out.push_back(y);
        }
    });
    return out;
}

// ---------------------------------------------------------------- canonical form via Traces
static std::vector<std::vector<int>> g_gens;
static void autom_cb(int, int *perm, int n) { g_gens.push_back(std::vector<int>(perm, perm + n)); }

struct Canon {
    std::string key;
    std::string aut;          // exact decimal
    std::vector<Mono> gens;
    int L = 0, nwords = 0, dmin = 0;
    bool fast = false;
};

static std::string u128_str(unsigned __int128 v) {
    if (!v) return "0";
    std::string s;
    while (v) { s.push_back('0' + (int)(v % 10)); v /= 10; }
    std::reverse(s.begin(), s.end());
    return s;
}

static Canon canonical_form_ref(const std::vector<u8> &G, int k, int n, int wstart = 1) {
    // word layer
    std::vector<std::vector<u8>> words;
    std::unordered_set<std::string> seen;
    int L = 0;
    for (int w = std::max(1, wstart); w <= n; w++) {
        for_subsets(n, n - w, [&](const std::vector<int> &Z) {
            std::vector<std::vector<u8>> ws;
            words_vanishing(G, k, n, Z, ws);
            for (auto &x : ws) {
                std::string key((const char *)x.data(), n);
                if (seen.insert(key).second) words.push_back(x);
            }
        });
        if (!words.empty()) {
            std::vector<u8> M;
            for (auto &x : words) M.insert(M.end(), x.begin(), x.end());
            if (rank_of(M, (int)words.size(), n) == k) { L = w; break; }
        }
    }
    const int q = QB, nsym = Q - 1;
    // gadget directed edges per coordinate
    std::vector<std::pair<int, int>> gad;  // within-coordinate symbol indices
    auto sidx = [&](int c, int p) { return c * (q + 1) + p; };
    for (int c = 0; c <= q - 2; c++)
        for (int p = 0; p <= q; p++) gad.push_back({sidx(c, p), sidx(c, (p + 1) % (q + 1))});
    for (int c = 0; c <= q - 3; c++)
        for (int p = 0; p <= q; p++) gad.push_back({sidx(c, p), sidx(c + 1, p)});
    const int W = (int)words.size(), ng = (int)gad.size();
    const int NS = n * nsym, NT = n * ng;
    const int N = NS + W + 2 * NT;
    auto symvert = [&](int j, u8 z) {
        int e = LOGW[z];
        int c = e % (q - 1 == 0 ? 1 : q - 1);
        int p = (q - 1 == 0) ? e : e / (q - 1);
        if (q == 2) { c = 0; p = e; }
        return j * nsym + sidx(c, p);
    };
    std::vector<std::vector<int>> adj(N);
    for (int j = 0; j < n; j++)
        for (int t = 0; t < ng; t++) {
            int s = j * nsym + gad[t].first, tt = j * nsym + gad[t].second;
            int tail = NS + W + j * ng + t, head = NS + W + NT + j * ng + t;
            adj[s].push_back(tail); adj[tail].push_back(s);
            adj[tail].push_back(head); adj[head].push_back(tail);
            adj[head].push_back(tt); adj[tt].push_back(head);
        }
    for (int wi = 0; wi < W; wi++)
        for (int j = 0; j < n; j++)
            if (words[wi][j]) {
                int s = symvert(j, words[wi][j]);
                adj[NS + wi].push_back(s); adj[s].push_back(NS + wi);
            }
    size_t nde = 0;
    for (auto &a : adj) nde += a.size();
    SG_DECL(sg); SG_DECL(cg);
    SG_ALLOC(sg, N, nde, "sg");
    sg.nv = N; sg.nde = nde;
    size_t pos = 0;
    for (int v = 0; v < N; v++) {
        sg.v[v] = pos; sg.d[v] = (int)adj[v].size();
        for (int x : adj[v]) sg.e[pos++] = x;
    }
    std::vector<int> lab(N), ptn(N), orbits(N);
    for (int v = 0; v < N; v++) lab[v] = v, ptn[v] = 1;
    int cells[4] = {NS, NS + W, NS + W + NT, N};
    for (int i = 0; i < 4; i++) if (cells[i] > 0) ptn[cells[i] - 1] = 0;
    DEFAULTOPTIONS_TRACES(opts);
    TracesStats stats;
    opts.getcanon = TRUE;
    opts.defaultptn = FALSE;
    opts.userautomproc = autom_cb;
    g_gens.clear();
    Traces(&sg, lab.data(), ptn.data(), orbits.data(), &opts, &stats, &cg);
    sortlists_sg(&cg);
    Sha256 h;
    int hdr[6] = {n, k, W, NS, NT, N};
    h.update(hdr, sizeof hdr);
    for (int v = 0; v < N; v++) {
        int d = cg.d[v];
        h.update(&d, sizeof d);
        h.update(cg.e + cg.v[v], sizeof(int) * d);
    }
    Canon out;
    out.key = h.hex();
    out.L = L; out.nwords = W;
    // decode generators to monomial maps; exact order on symbol points
    std::vector<std::vector<int>> symgens;
    for (auto &pm : g_gens) {
        Mono f; f.perm.resize(n); f.u.resize(n);
        for (int j = 0; j < n; j++) {
            int img = pm[j * nsym + symvert(j, 1) - j * nsym];
            int jj = img / nsym, si = img % nsym;
            int c = si / (q + 1), p = si % (q + 1);
            int e = (q == 2) ? p : c + (q - 1) * p;
            if (c != 0) { fprintf(stderr, "generator does not map 1 to mu_{q+1}\n"); exit(7); }
            f.perm[j] = jj; f.u[j] = POWW[e];
        }
        out.gens.push_back(f);
        std::vector<int> sp(NS);
        for (int v = 0; v < NS; v++) sp[v] = pm[v];
        symgens.push_back(sp);
    }
    long double gs = (long double)stats.grpsize1;
    for (int t = 0; t < stats.grpsize2; t++) gs *= 10.0L;
    if (gs > 1e15L) { fprintf(stderr, "group order too large for exact rounding\n"); exit(7); }
    out.aut = u128_str((unsigned __int128)llroundl(gs));
    SG_FREE(sg); SG_FREE(cg);
    return out;
}

// Projective words of weight <= n - zmin, bucketed by exact weight.  Depth-first search over
// zero sets Z (increasing columns) carrying a basis of the left kernel {a : a G_Z = 0}; a node
// with trivial kernel is pruned, and a projective word is emitted exactly once, at Z = its
// zero set.
struct LowWordSearch {
    const u8 *G = nullptr;
    int k = 0, n = 0, zmin = 0;
    u8 K[33][16][16];
    int dim[33];
    std::vector<std::vector<u8>> *byw = nullptr;
    void emit(const u8 *a, int w) {
        u8 x[32];
        int wt = 0;
        for (int j = 0; j < n; j++) {
            u8 s = 0;
            for (int r = 0; r < k; r++) if (a[r]) s = ADD[s][MUL[a[r]][G[r * n + j]]];
            x[j] = s;
            wt += s != 0;
        }
        if (wt != w) return;
        int f = 0;
        while (!x[f]) f++;
        u8 iv = INV[x[f]];
        for (int j = 0; j < n; j++) x[j] = MUL[x[j]][iv];
        (*byw)[w].insert((*byw)[w].end(), x, x + n);
    }
    void leaf(int depth) {
        const int d = dim[depth], w = n - depth;
        if (d == 1) { emit(K[depth][0], w); return; }
        u8 a[16];
        for (int lead = 0; lead < d; lead++) {
            long long cnt = 1;
            for (int i = lead + 1; i < d; i++) cnt *= Q;
            for (long long t = 0; t < cnt; t++) {
                memcpy(a, K[depth][lead], k);
                long long tt = t;
                for (int i = lead + 1; i < d; i++) {
                    u8 c = (u8)(tt % Q);
                    tt /= Q;
                    if (c) for (int r = 0; r < k; r++) a[r] = ADD[a[r]][MUL[c][K[depth][i][r]]];
                }
                emit(a, w);
            }
        }
    }
    void dfs(int depth, int start) {
        if (depth >= zmin) leaf(depth);
        const int d = dim[depth];
        for (int c = start; c < n; c++) {
            if (depth + (n - c) < zmin) break;
            u8 s[16];
            int piv = -1;
            for (int i = 0; i < d; i++) {
                u8 v = 0;
                for (int r = 0; r < k; r++) if (K[depth][i][r]) v = ADD[v][MUL[K[depth][i][r]][G[r * n + c]]];
                s[i] = v;
                if (v && piv < 0) piv = i;
            }
            int nd = 0;
            if (piv < 0) {
                for (int i = 0; i < d; i++) memcpy(K[depth + 1][i], K[depth][i], k);
                nd = d;
            } else {
                if (d == 1) continue;
                u8 ip = INV[s[piv]];
                for (int i = 0; i < d; i++) {
                    if (i == piv) continue;
                    u8 f = MUL[s[i]][ip];
                    for (int r = 0; r < k; r++)
                        K[depth + 1][nd][r] = f ? SUB[K[depth][i][r]][MUL[f][K[depth][piv][r]]] : K[depth][i][r];
                    nd++;
                }
            }
            dim[depth + 1] = nd;
            dfs(depth + 1, c + 1);
        }
    }
};

// Fast canonical key for codes whose coordinates are individualized by an invariant refinement.
// Pair invariant: for coordinates a != b, the histogram over words x of weight <= L with a, b in
// supp(x) of (wt x, log(x_a / x_b) mod (Q-1)/(q+1)); log ratios modulo the norm-one group are
// invariant under unitary monomial maps and under rescaling x.  Colour refinement with these
// edge colours; when it is discrete (every automorphism then fixes each coordinate) the code is
// put in RREF in colour order and its columns are rescaled by norm-one scalars along a canonical
// spanning tree of the row/column incidence graph.  A connected incidence graph forces
// |Aut| = q+1 (scalars only).  Otherwise the caller falls back to Traces.  The key is
// domain-separated from the Traces keys.
static bool g_fastkey = false;
static long long g_lift_minaut = 0;  // lift: skip children with |Aut| provably below this
static long long g_lift_full_below = 0;  // lift: no |Aut| filter on eigenspaces with fewer candidate heads
static int g_lift_prime = 0;  // lift: only cyclic subgroups of this prime order (0 = all)

static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33;
    return x;
}

// invariant colours of coordinates (c) and of ordered coordinate pairs (h); returns the number of
// coordinate colours after refinement
static int wl_colors(int n, const std::vector<std::vector<u8>> &byw, int L, std::vector<uint64_t> &c, std::vector<uint64_t> &h) {
    const int NC = (Q - 1) / (QB + 1);
    const int HS = (L + 1) * NC;
    std::vector<uint32_t> M((size_t)n * n * HS, 0);
    int sup[32], el[32];
    for (int w = 1; w <= L; w++)
        for (size_t o = 0; o < byw[w].size(); o += n) {
            int t = 0;
            for (int j = 0; j < n; j++) if (byw[w][o + j]) { sup[t] = j; el[t] = LOGW[byw[w][o + j]] % NC; t++; }
            for (int a = 0; a < t; a++)
                for (int b = 0; b < t; b++)
                    if (a != b) M[((size_t)(sup[a] * n + sup[b])) * HS + w * NC + ((el[a] - el[b]) % NC + NC) % NC]++;
        }
    h.assign((size_t)n * n, 0);
    for (int a = 0; a < n; a++)
        for (int b = 0; b < n; b++) {
            if (a == b) continue;
            uint64_t x = 0x9E3779B97F4A7C15ULL;
            for (int i = 0; i < HS; i++) x = mix64(x ^ (M[((size_t)(a * n + b)) * HS + i] + 0x51ULL * (i + 1)));
            h[a * n + b] = x;
        }
    c.assign(n, 0x1234567ULL);
    std::vector<uint64_t> nc(n);
    int ncol = 1;
    for (int round = 0; round < n + 1; round++) {
        std::vector<uint64_t> v;
        for (int j = 0; j < n; j++) {
            v.clear();
            for (int i = 0; i < n; i++)
                if (i != j) v.push_back(mix64(c[i] * 0x2545F4914F6CDD1DULL ^ mix64(h[i * n + j] + 3) ^ (mix64(h[j * n + i] + 7) << 1)));
            std::sort(v.begin(), v.end());
            uint64_t x = mix64(c[j] + 0xABCDEFULL);
            for (uint64_t y : v) x = mix64(x ^ y);
            nc[j] = x;
        }
        std::vector<uint64_t> srt(nc);
        std::sort(srt.begin(), srt.end());
        int cnt = (int)(std::unique(srt.begin(), srt.end()) - srt.begin());
        c = nc;
        if (cnt == n) { ncol = cnt; break; }
        if (cnt <= ncol) { ncol = cnt; break; }
        ncol = cnt;
    }
    return ncol;
}

static bool fast_canon(const std::vector<u8> &G, int k, int n, const std::vector<std::vector<u8>> &byw, int L, Canon &out) {
    if (k < 1 || k >= n || n > 32) return false;
    const int NC = (Q - 1) / (QB + 1);
    std::vector<uint64_t> c, h;
    if (wl_colors(n, byw, L, c, h) < n) return false;
    std::vector<int> ord(n);
    for (int j = 0; j < n; j++) ord[j] = j;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return c[a] < c[b]; });
    // RREF in colour order
    std::vector<u8> R((size_t)k * n);
    for (int i = 0; i < k; i++)
        for (int t = 0; t < n; t++) R[i * n + t] = G[i * n + ord[t]];
    std::vector<int> piv;
    int r = 0;
    for (int col = 0; col < n && r < k; col++) {
        int pr = -1;
        for (int i = r; i < k; i++) if (R[i * n + col]) { pr = i; break; }
        if (pr < 0) continue;
        if (pr != r) for (int j = 0; j < n; j++) std::swap(R[pr * n + j], R[r * n + j]);
        u8 iv = INV[R[r * n + col]];
        for (int j = 0; j < n; j++) R[r * n + j] = MUL[R[r * n + j]][iv];
        for (int i = 0; i < k; i++) {
            if (i == r || !R[i * n + col]) continue;
            u8 f = R[i * n + col];
            for (int j = 0; j < n; j++) R[i * n + j] = SUB[R[i * n + j]][MUL[f][R[r * n + j]]];
        }
        piv.push_back(col);
        r++;
    }
    if (r != k) return false;
    std::vector<char> ispiv(n, 0);
    for (int p : piv) ispiv[p] = 1;
    // norm-one column scalars along a BFS tree from row 0; rep(z) = w^(log z mod NC)
    auto rep = [&](u8 z) { return POWW[LOGW[z] % NC]; };
    std::vector<u8> sc(n, 0);
    std::vector<int> qrow, qcol;
    sc[piv[0]] = 1;
    qrow.push_back(0);
    size_t hr = 0, hc = 0;
    int reached = 1;
    while (hr < qrow.size() || hc < qcol.size()) {
        if (hr < qrow.size()) {
            int i = qrow[hr++];
            for (int t = 0; t < n; t++)
                if (!ispiv[t] && R[i * n + t] && !sc[t]) {
                    sc[t] = MUL[MUL[rep(R[i * n + t])][INV[R[i * n + t]]]][sc[piv[i]]];
                    qcol.push_back(t);
                    reached++;
                }
        } else {
            int t = qcol[hc++];
            for (int i = 0; i < k; i++)
                if (R[i * n + t] && !sc[piv[i]]) {
                    sc[piv[i]] = MUL[MUL[R[i * n + t]][sc[t]]][INV[rep(R[i * n + t])]];
                    qrow.push_back(i);
                    reached++;
                }
        }
    }
    if (reached != n) return false;
    std::vector<u8> N((size_t)k * n);
    for (int i = 0; i < k; i++)
        for (int t = 0; t < n; t++) {
            u8 x = R[i * n + t];
            N[i * n + t] = x ? MUL[MUL[x][sc[t]]][INV[sc[piv[i]]]] : 0;
            if (NRM[sc[t]] != 1) { fprintf(stderr, "fast canon: scalar not norm one\n"); exit(7); }
        }
    std::vector<u8> buf = {'F', 'A', 'S', 'T', 'v', '1', (u8)n, (u8)k};
    buf.insert(buf.end(), N.begin(), N.end());
    unsigned char dig[CC_SHA256_DIGEST_LENGTH];
    CC_SHA256(buf.data(), (CC_LONG)buf.size(), dig);
    char hex[65];
    for (int i = 0; i < 32; i++) snprintf(hex + 2 * i, 3, "%02x", dig[i]);
    out.key = std::string(hex, 64);
    out.aut = std::to_string(QB + 1);
    Mono g; g.perm.resize(n); g.u.assign(n, POWW[NC]);
    for (int j = 0; j < n; j++) g.perm[j] = j;
    out.gens = {g};
    return true;
}

// Same graph and key as canonical_form_ref (the word layer is the set of all nonzero words of
// weight <= L), built without per-word allocations.
// Q = 4, k = n/2, n <= 32: all projective words of weight <= wmax via two complementary information sets
// (for a Hermitian self-dual code the complement of an information set is one).  Returns false if the
// complement of the pivot set is not an information set.
static inline void gf4_scale(uint32_t lo, uint32_t hi, u8 c, uint32_t &ol, uint32_t &oh) {
    if (c == 1) { ol = lo; oh = hi; }
    else if (c == 2) { ol = hi; oh = lo ^ hi; }          // times w
    else { ol = lo ^ hi; oh = lo; }                      // times w^2 = w + 1
}
static bool gf4_rref_on(const std::vector<u8> &G, int k, int n, const std::vector<int> &cols, std::vector<uint32_t> &lo, std::vector<uint32_t> &hi) {
    std::vector<u8> M(G);
    for (int r = 0; r < k; r++) {
        int c = cols[r];
        int pr = -1;
        for (int i = r; i < k; i++) if (M[i * n + c]) { pr = i; break; }
        if (pr < 0) return false;
        if (pr != r) for (int j = 0; j < n; j++) std::swap(M[pr * n + j], M[r * n + j]);
        u8 iv = INV[M[r * n + c]];
        for (int j = 0; j < n; j++) M[r * n + j] = MUL[M[r * n + j]][iv];
        for (int i = 0; i < k; i++) {
            if (i == r || !M[i * n + c]) continue;
            u8 f = M[i * n + c];
            for (int j = 0; j < n; j++) M[i * n + j] = SUB[M[i * n + j]][MUL[f][M[r * n + j]]];
        }
    }
    lo.assign(k, 0); hi.assign(k, 0);
    for (int i = 0; i < k; i++)
        for (int j = 0; j < n; j++) { u8 x = M[i * n + j]; if (x & 1) lo[i] |= 1u << j; if (x & 2) hi[i] |= 1u << j; }
    return true;
}
static bool gf4_low_words(const std::vector<u8> &G, int k, int n, int wmax, std::vector<std::vector<u8>> &byw) {
    std::vector<int> c1, c2;
    {
        std::vector<u8> M(G);
        int r = 0;
        for (int c = 0; c < n && r < k; c++) {
            int pr = -1;
            for (int i = r; i < k; i++) if (M[i * n + c]) { pr = i; break; }
            if (pr < 0) continue;
            if (pr != r) for (int j = 0; j < n; j++) std::swap(M[pr * n + j], M[r * n + j]);
            u8 iv = INV[M[r * n + c]];
            for (int j = 0; j < n; j++) M[r * n + j] = MUL[M[r * n + j]][iv];
            for (int i = 0; i < k; i++) {
                if (i == r || !M[i * n + c]) continue;
                u8 f = M[i * n + c];
                for (int j = 0; j < n; j++) M[i * n + j] = SUB[M[i * n + j]][MUL[f][M[r * n + j]]];
            }
            c1.push_back(c);
            r++;
        }
        if (r != k) return false;
        std::vector<char> in1(n, 0);
        for (int c : c1) in1[c] = 1;
        for (int c = 0; c < n; c++) if (!in1[c]) c2.push_back(c);
        if ((int)c2.size() != k) return false;
    }
    std::vector<uint32_t> l1, h1, l2, h2;
    if (!gf4_rref_on(G, k, n, c1, l1, h1) || !gf4_rref_on(G, k, n, c2, l2, h2)) return false;
    uint32_t mask1 = 0;
    for (int c : c1) mask1 |= 1u << c;
    const int t1 = wmax / 2, t2 = wmax - t1 - 1;
    byw.assign(n + 1, {});
    auto emit = [&](uint32_t lo, uint32_t hi) {
        int w = __builtin_popcount(lo | hi);
        std::vector<u8> x(n);
        for (int j = 0; j < n; j++) x[j] = (u8)(((lo >> j) & 1) | (((hi >> j) & 1) << 1));
        int f = 0;
        while (!x[f]) f++;
        u8 iv = INV[x[f]];
        for (int j = 0; j < n; j++) x[j] = MUL[x[j]][iv];
        byw[w].insert(byw[w].end(), x.begin(), x.end());
    };
    // side: rows (L,H), message weight <= t, first nonzero coefficient 1; side 2 keeps words heavy on side 1
    std::function<void(const std::vector<uint32_t> &, const std::vector<uint32_t> &, int, int, int, uint32_t, uint32_t, bool)> rec =
        [&](const std::vector<uint32_t> &L, const std::vector<uint32_t> &H, int start, int left, int t, uint32_t lo, uint32_t hi, bool second) {
            for (int i = start; i < k; i++) {
                for (u8 c = 1; c <= 3; c++) {
                    if (left == t && c != 1) break;   // first nonzero coefficient is 1
                    uint32_t sl, sh;
                    gf4_scale(L[i], H[i], c, sl, sh);
                    uint32_t nl = lo ^ sl, nh = hi ^ sh;
                    int w = __builtin_popcount(nl | nh);
                    if (w <= wmax && (!second || __builtin_popcount((nl | nh) & mask1) > t1)) emit(nl, nh);
                    if (left > 1) rec(L, H, i + 1, left - 1, t, nl, nh, second);
                }
            }
        };
    if (t1 >= 1) rec(l1, h1, 0, t1, t1, 0, 0, false);
    if (t2 >= 1) rec(l2, h2, 0, t2, t2, 0, 0, true);
    return true;
}

static void word_layer(const std::vector<u8> &G, int k, int n, int wstart, std::vector<std::vector<u8>> &byw, int &L, int &dmin) {
    L = 0; dmin = n + 1;
    byw.assign(n + 1, {});
    if (Q == 4 && k > 0 && 2 * k == n && n >= 16 && n <= 32) {
        for (int wmax = std::max(wstart, 1); wmax <= n; wmax++) {
            if (!gf4_low_words(G, k, n, wmax, byw)) break;
            u8 B[16][32];
            int piv[16], r = 0;
            for (int w = 1; w <= wmax && r < k; w++)
                for (size_t o = 0; o < byw[w].size() && r < k; o += n) {
                    u8 x[32];
                    memcpy(x, &byw[w][o], n);
                    for (int i = 0; i < r; i++) {
                        u8 f = x[piv[i]];
                        if (f) for (int j = 0; j < n; j++) x[j] = SUB[x[j]][MUL[f][B[i][j]]];
                    }
                    int p = -1;
                    for (int j = 0; j < n; j++) if (x[j]) { p = j; break; }
                    if (p < 0) continue;
                    u8 iv = INV[x[p]];
                    for (int j = 0; j < n; j++) x[j] = MUL[x[j]][iv];
                    memcpy(B[r], x, n);
                    piv[r++] = p;
                }
            if (r == k) {
                L = wmax;
                for (int w = wmax + 1; w <= n; w++) byw[w].clear();
                for (int w = 1; w <= L; w++) if (!byw[w].empty()) { dmin = w; break; }
                return;
            }
        }
        byw.assign(n + 1, {});
        L = 0;
    }
    if (k > 0) {
        int wmax = std::max(wstart, std::min(n, n - k + 1));
        while (true) {
            byw.assign(n + 1, {});
            LowWordSearch S;
            S.G = G.data(); S.k = k; S.n = n; S.zmin = n - wmax; S.byw = &byw;
            S.dim[0] = k;
            memset(S.K[0], 0, sizeof S.K[0]);
            for (int i = 0; i < k; i++) S.K[0][i][i] = 1;
            S.dfs(0, 0);
            u8 B[16][32];
            int piv[16], r = 0;
            for (int w = 1; w <= wmax && !L; w++) {
                const auto &ws = byw[w];
                for (size_t o = 0; o < ws.size() && r < k; o += n) {
                    u8 x[32];
                    memcpy(x, &ws[o], n);
                    for (int i = 0; i < r; i++) {
                        u8 f = x[piv[i]];
                        if (f) for (int j = 0; j < n; j++) x[j] = SUB[x[j]][MUL[f][B[i][j]]];
                    }
                    int p = -1;
                    for (int j = 0; j < n; j++) if (x[j]) { p = j; break; }
                    if (p < 0) continue;
                    u8 iv = INV[x[p]];
                    for (int j = 0; j < n; j++) x[j] = MUL[x[j]][iv];
                    memcpy(B[r], x, n);
                    piv[r++] = p;
                }
                if (r == k && w >= wstart) L = w;
            }
            if (L) break;
            if (wmax == n) { fprintf(stderr, "word layer does not span\n"); exit(7); }
            wmax = n;
        }
        for (int w = 1; w <= L; w++) if (!byw[w].empty()) { dmin = w; break; }
    }
}

// number of permutations of the coordinates preserving the colours c and h (stops at limit); with a
// connected row/column incidence graph of the RREF, |Aut_U| <= (q+1) * this number
static long long perm_bound(int n, const std::vector<uint64_t> &c, const std::vector<uint64_t> &h, long long limit) {
    std::vector<int> img(n, -1);
    std::vector<char> used(n, 0);
    long long count = 0;
    std::function<void(int)> rec = [&](int v) {
        if (count >= limit) return;
        if (v == n) { count++; return; }
        for (int w = 0; w < n; w++) {
            if (used[w] || c[w] != c[v]) continue;
            bool ok = true;
            for (int u = 0; u < v && ok; u++)
                if (h[u * n + v] != h[img[u] * n + w] || h[v * n + u] != h[w * n + img[u]]) ok = false;
            if (!ok) continue;
            used[w] = 1; img[v] = w;
            rec(v + 1);
            used[w] = 0; img[v] = -1;
        }
    };
    rec(0);
    return count;
}

static bool rref_connected(const std::vector<u8> &G, int k, int n) {
    std::vector<u8> R(G);
    std::vector<int> piv;
    int r = 0;
    for (int col = 0; col < n && r < k; col++) {
        int pr = -1;
        for (int i = r; i < k; i++) if (R[i * n + col]) { pr = i; break; }
        if (pr < 0) continue;
        if (pr != r) for (int j = 0; j < n; j++) std::swap(R[pr * n + j], R[r * n + j]);
        u8 iv = INV[R[r * n + col]];
        for (int j = 0; j < n; j++) R[r * n + j] = MUL[R[r * n + j]][iv];
        for (int i = 0; i < k; i++) {
            if (i == r || !R[i * n + col]) continue;
            u8 f = R[i * n + col];
            for (int j = 0; j < n; j++) R[i * n + j] = SUB[R[i * n + j]][MUL[f][R[r * n + j]]];
        }
        piv.push_back(col);
        r++;
    }
    if (r != k) return false;
    std::vector<char> ispiv(n, 0), seenr(k, 0), seenc(n, 0);
    for (int p : piv) ispiv[p] = 1;
    std::vector<int> st{0};
    seenr[0] = 1;
    int reached = 1;
    while (!st.empty()) {
        int x = st.back();
        st.pop_back();
        if (x < k) {
            for (int t = 0; t < n; t++)
                if (!ispiv[t] && R[x * n + t] && !seenc[t]) { seenc[t] = 1; reached++; st.push_back(k + t); }
        } else {
            int t = x - k;
            for (int i = 0; i < k; i++)
                if (R[i * n + t] && !seenr[i]) { seenr[i] = 1; reached++; st.push_back(i); }
        }
    }
    return reached == n;
}

static Canon canonical_form(const std::vector<u8> &G, int k, int n, int wstart = 1) {
    if (n > 32 || k > 16) return canonical_form_ref(G, k, n, wstart);
    std::vector<std::vector<u8>> byw;
    int L = 0, dmin = n + 1;
    word_layer(G, k, n, wstart, byw, L, dmin);
    if (g_fastkey) {
        Canon fc;
        if (fast_canon(G, k, n, byw, L, fc)) {
            int P0 = 0;
            for (int w = 1; w <= L; w++) P0 += (int)(byw[w].size() / n);
            fc.L = L; fc.nwords = P0 * (Q - 1); fc.dmin = dmin; fc.fast = true;
            return fc;
        }
    }
    const int q = QB, nsym = Q - 1;
    std::vector<std::pair<int, int>> gad;
    auto sidx = [&](int c, int p) { return c * (q + 1) + p; };
    for (int c = 0; c <= q - 2; c++)
        for (int p = 0; p <= q; p++) gad.push_back({sidx(c, p), sidx(c, (p + 1) % (q + 1))});
    for (int c = 0; c <= q - 3; c++)
        for (int p = 0; p <= q; p++) gad.push_back({sidx(c, p), sidx(c + 1, p)});
    int P = 0;
    for (int w = 1; w <= L; w++) P += (int)(byw[w].size() / n);
    const int W = P * nsym, ng = (int)gad.size();
    const int NS = n * nsym, NT = n * ng;
    const int N = NS + W + 2 * NT;
    auto symvert = [&](int j, u8 z) {
        int e = LOGW[z];
        int c = e % (q - 1 == 0 ? 1 : q - 1);
        int p = (q - 1 == 0) ? e : e / (q - 1);
        if (q == 2) { c = 0; p = e; }
        return j * nsym + sidx(c, p);
    };
    std::vector<int> deg(N, 0);
    for (int j = 0; j < n; j++)
        for (int t = 0; t < ng; t++) {
            deg[j * nsym + gad[t].first]++;
            deg[j * nsym + gad[t].second]++;
            deg[NS + W + j * ng + t] = 2;
            deg[NS + W + NT + j * ng + t] = 2;
        }
    {
        int wi = 0;
        for (int w = 1; w <= L; w++)
            for (size_t o = 0; o < byw[w].size(); o += n)
                for (int lam = 0; lam < nsym; lam++, wi++) {
                    deg[NS + wi] = w;
                    for (int j = 0; j < n; j++) if (byw[w][o + j]) deg[symvert(j, MUL[POWW[lam]][byw[w][o + j]])]++;
                }
    }
    size_t nde = 0;
    for (int v = 0; v < N; v++) nde += deg[v];
    SG_DECL(sg); SG_DECL(cg);
    SG_ALLOC(sg, N, nde, "sg");
    sg.nv = N; sg.nde = nde;
    {
        size_t pos = 0;
        for (int v = 0; v < N; v++) { sg.v[v] = pos; sg.d[v] = 0; pos += deg[v]; }
    }
    auto add = [&](int a, int b) { sg.e[sg.v[a] + sg.d[a]++] = b; sg.e[sg.v[b] + sg.d[b]++] = a; };
    for (int j = 0; j < n; j++)
        for (int t = 0; t < ng; t++) {
            int s = j * nsym + gad[t].first, tt = j * nsym + gad[t].second;
            int tail = NS + W + j * ng + t, head = NS + W + NT + j * ng + t;
            add(s, tail); add(tail, head); add(head, tt);
        }
    {
        int wi = 0;
        for (int w = 1; w <= L; w++)
            for (size_t o = 0; o < byw[w].size(); o += n)
                for (int lam = 0; lam < nsym; lam++, wi++)
                    for (int j = 0; j < n; j++)
                        if (byw[w][o + j]) add(NS + wi, symvert(j, MUL[POWW[lam]][byw[w][o + j]]));
    }
    std::vector<int> lab(N), ptn(N), orbits(N);
    for (int v = 0; v < N; v++) lab[v] = v, ptn[v] = 1;
    int cells[4] = {NS, NS + W, NS + W + NT, N};
    for (int i = 0; i < 4; i++) if (cells[i] > 0) ptn[cells[i] - 1] = 0;
    DEFAULTOPTIONS_TRACES(opts);
    TracesStats stats;
    opts.getcanon = TRUE;
    opts.defaultptn = FALSE;
    opts.userautomproc = autom_cb;
    g_gens.clear();
    Traces(&sg, lab.data(), ptn.data(), orbits.data(), &opts, &stats, &cg);
    sortlists_sg(&cg);
    std::vector<int> buf;
    buf.reserve(6 + N + nde);
    int hdr[6] = {n, k, W, NS, NT, N};
    buf.insert(buf.end(), hdr, hdr + 6);
    for (int v = 0; v < N; v++) {
        int d = cg.d[v];
        buf.push_back(d);
        buf.insert(buf.end(), cg.e + cg.v[v], cg.e + cg.v[v] + d);
    }
    unsigned char dig[CC_SHA256_DIGEST_LENGTH];
    CC_SHA256(buf.data(), (CC_LONG)(buf.size() * sizeof(int)), dig);
    char hex[65];
    for (int i = 0; i < 32; i++) snprintf(hex + 2 * i, 3, "%02x", dig[i]);
    Canon out;
    out.key = std::string(hex, 64);
    out.L = L; out.nwords = W; out.dmin = dmin;
    for (auto &pm : g_gens) {
        Mono f; f.perm.resize(n); f.u.resize(n);
        for (int j = 0; j < n; j++) {
            int img = pm[j * nsym + symvert(j, 1) - j * nsym];
            int jj = img / nsym, si = img % nsym;
            int c = si / (q + 1), p = si % (q + 1);
            int e = (q == 2) ? p : c + (q - 1) * p;
            if (c != 0) { fprintf(stderr, "generator does not map 1 to mu_{q+1}\n"); exit(7); }
            f.perm[j] = jj; f.u[j] = POWW[e];
        }
        out.gens.push_back(f);
    }
    long double gs = (long double)stats.grpsize1;
    for (int t = 0; t < stats.grpsize2; t++) gs *= 10.0L;
    if (gs > 1e15L) { fprintf(stderr, "group order too large for exact rounding\n"); exit(7); }
    out.aut = u128_str((unsigned __int128)llroundl(gs));
    SG_FREE(sg); SG_FREE(cg);
    return out;
}

static bool check_mono(const std::vector<u8> &G, int k, int n, const Mono &f) {
    std::vector<u8> S(2 * k * n, 0);
    for (int i = 0; i < k; i++) {
        memcpy(&S[i * n], &G[i * n], n);
        for (int j = 0; j < n; j++) S[(k + i) * n + f.perm[j]] = MUL[f.u[j]][G[i * n + j]];
        for (int j = 0; j < n; j++) if (NRM[f.u[j]] != 1) return false;
    }
    return rank_of(S, 2 * k, n) == k;
}

// ---------------------------------------------------------------- I/O
struct CodeRec {
    long long idx = 0;
    int n = 0, k = 0, d = 0;
    std::string aut;
    std::vector<u8> G;
    std::vector<Mono> gens;
};

static bool read_parent(FILE *f, CodeRec &R) {
    char tag[8];
    if (fscanf(f, "%7s", tag) != 1) return false;
    char autbuf[64];
    int ngens;
    if (fscanf(f, "%lld %d %d %63s %d %d", &R.idx, &R.n, &R.k, autbuf, &R.d, &ngens) != 6) return false;
    R.aut = autbuf;
    R.G.resize(R.k * R.n);
    for (auto &x : R.G) { int v; if (fscanf(f, "%d", &v) != 1) return false; x = (u8)v; }
    R.gens.assign(ngens, Mono());
    for (auto &g : R.gens) {
        g.perm.resize(R.n); g.u.resize(R.n);
        for (auto &p : g.perm) if (fscanf(f, "%d", &p) != 1) return false;
        for (auto &u : g.u) { int v; if (fscanf(f, "%d", &v) != 1) return false; u = (u8)v; }
    }
    return true;
}

static void write_class(FILE *f, const std::string &key, int n, int k, const std::string &aut, int d,
                        const std::vector<u8> &G, const std::vector<Mono> &gens, long long hits) {
    fprintf(f, "C %s %d %d %s %d %zu", key.c_str(), n, k, aut.c_str(), d, gens.size());
    for (auto x : G) fprintf(f, " %d", x);
    for (auto &g : gens) {
        for (int p : g.perm) fprintf(f, " %d", p);
        for (auto u : g.u) fprintf(f, " %d", u);
    }
    fprintf(f, " %lld\n", hits);
}

// ---------------------------------------------------------------- parent context
struct Parent {
    CodeRec R;
    int n, m;
    std::vector<std::vector<u8>> E;          // complement basis (m vectors)
    std::vector<u8> Binv;                    // inverse of [E; G] (n x n)
    std::vector<int> lowpos;                 // unused
};

static void complement_basis(const std::vector<u8> &G, int m, int n, std::vector<std::vector<u8>> &E) {
    std::vector<u8> cur(G);
    int r = m;
    for (int j = 0; j < n && (int)E.size() < m; j++) {
        std::vector<u8> v(n, 0); v[j] = 1;
        std::vector<u8> T(cur); T.insert(T.end(), v.begin(), v.end());
        if (rank_of(T, r + 1, n) == r + 1) { cur = T; r++; E.push_back(v); }
    }
}

// child generator for head delta
static std::vector<u8> child_generator(const std::vector<u8> &G, int m, int n, const std::vector<u8> &delta) {
    int nc = n + 2, kc = m + 1;
    std::vector<u8> C(kc * nc, 0);
    C[0] = 1;
    for (int j = 0; j < n; j++) C[2 + j] = delta[j];
    for (int i = 0; i < m; i++) {
        u8 g = herm(&G[i * n], delta.data(), n);
        C[(1 + i) * nc + 0] = NEG[g];
        C[(1 + i) * nc + 1] = MUL[CPAIR][g];
        for (int j = 0; j < n; j++) C[(1 + i) * nc + 2 + j] = G[i * n + j];
    }
    return C;
}

// coset zero-set structure for test (ii)
struct ZInfo {
    std::vector<int> Z;
    std::vector<std::vector<u8>> rkern;  // right kernel of G_Z (solvability: delta_Z . x = 0)
    std::vector<int> pivrows;            // rows of G_Z forming an invertible block on pivot columns
    std::vector<int> pivcols;            // positions in Z
    std::vector<u8> inv;                 // inverse of G_Z[pivrows? no: rows all][pivcols] (r x r)
    std::vector<std::vector<u8>> lkern;  // left kernel of G_Z (words of D vanishing on Z), as coefficient vectors
    int rank = 0;
};

static ZInfo make_zinfo(const std::vector<u8> &G, int m, int n, const std::vector<int> &Z) {
    ZInfo zi; zi.Z = Z;
    int z = (int)Z.size();
    std::vector<u8> GZ(m * z);
    for (int i = 0; i < m; i++)
        for (int t = 0; t < z; t++) GZ[i * z + t] = G[i * n + Z[t]];
    // right kernel: x with GZ x = 0  <=> left kernel of GZ^T
    std::vector<u8> GT(z * m);
    for (int i = 0; i < m; i++)
        for (int t = 0; t < z; t++) GT[t * m + i] = GZ[i * z + t];
    zi.rkern = left_kernel(GT, z, m);  // a GT = 0 with a in F^z  <=> GZ a^T = 0
    zi.lkern = left_kernel(GZ, m, z);
    zi.rank = m - (int)zi.lkern.size();
    // choose rank-many rows and columns forming an invertible block (greedy on row-reduced form)
    // particular solution: solve a GZ = b for a (m unknowns): pick r independent columns of GZ
    std::vector<int> cols;
    std::vector<u8> curM;  // columns as rows (transposed) for independence test
    for (int t = 0; t < z && (int)cols.size() < zi.rank; t++) {
        std::vector<u8> T(curM);
        for (int i = 0; i < m; i++) T.push_back(GZ[i * z + t]);
        if (rank_of(T, (int)cols.size() + 1, m) == (int)cols.size() + 1) { curM = T; cols.push_back(t); }
    }
    zi.pivcols = cols;
    return zi;
}

// solve a GZ = b (b = -delta_Z) for all a; returns solutions as codewords r of D
static void solve_coset(const std::vector<u8> &G, int m, int n, const ZInfo &zi, const std::vector<u8> &bZ,
                        std::vector<std::vector<u8>> &sols) {
    int z = (int)zi.Z.size();
    // solvability: bZ . x = 0 for x in right kernel
    for (auto &x : zi.rkern) {
        u8 s = 0;
        for (int t = 0; t < z; t++) s = ADD[s][MUL[bZ[t]][x[t]]];
        if (s) return;
    }
    // particular solution via Gaussian elimination on the system a * GZ[:, pivcols] = bZ[pivcols]
    int r = zi.rank;
    // augmented system: unknowns a (m), equations over pivcols (r): sum_i a_i G[i][Z[c]] = b[c]
    std::vector<u8> A(r * (m + 1));
    for (int e = 0; e < r; e++) {
        int t = zi.pivcols[e];
        for (int i = 0; i < m; i++) A[e * (m + 1) + i] = G[i * n + zi.Z[t]];
        A[e * (m + 1) + m] = bZ[t];
    }
    // RREF
    std::vector<int> piv;
    int row = 0;
    for (int c = 0; c < m && row < r; c++) {
        int p = -1;
        for (int i = row; i < r; i++) if (A[i * (m + 1) + c]) { p = i; break; }
        if (p < 0) continue;
        if (p != row) for (int j = 0; j <= m; j++) std::swap(A[p * (m + 1) + j], A[row * (m + 1) + j]);
        u8 iv = INV[A[row * (m + 1) + c]];
        for (int j = 0; j <= m; j++) A[row * (m + 1) + j] = MUL[A[row * (m + 1) + j]][iv];
        for (int i = 0; i < r; i++) {
            if (i == row) continue;
            u8 f = A[i * (m + 1) + c];
            if (!f) continue;
            for (int j = 0; j <= m; j++) A[i * (m + 1) + j] = SUB[A[i * (m + 1) + j]][MUL[f][A[row * (m + 1) + j]]];
        }
        piv.push_back(c);
        row++;
    }
    std::vector<u8> a0(m, 0);
    for (int i = 0; i < (int)piv.size(); i++) a0[piv[i]] = A[i * (m + 1) + m];
    int kd = (int)zi.lkern.size();
    long long total = 1;
    for (int i = 0; i < kd; i++) total *= Q;
    for (long long it = 0; it < total; it++) {
        std::vector<u8> a(a0);
        long long t = it;
        for (int i = 0; i < kd; i++) {
            u8 c = (u8)(t % Q); t /= Q;
            if (c) for (int j = 0; j < m; j++) a[j] = ADD[a[j]][MUL[c][zi.lkern[i][j]]];
        }
        std::vector<u8> rr(n, 0);
        for (int i = 0; i < m; i++)
            if (a[i]) for (int j = 0; j < n; j++) rr[j] = ADD[rr[j]][MUL[a[i]][G[i * n + j]]];
        // sanity: (delta + r) vanishes on Z  <=> r_Z = -delta_Z = bZ
        for (int s = 0; s < z; s++) if (rr[zi.Z[s]] != bZ[s]) { fprintf(stderr, "coset solve error\n"); exit(8); }
        sols.push_back(rr);
    }
}

// exact test d(child) >= d0 (requires d(D) >= d0-2); lows = D words of weight d0-2, d0-1 (projective)
static bool child_ok(const std::vector<u8> &G, int m, int n, const std::vector<u8> &delta, int d0,
                     const std::vector<std::vector<u8>> &lows, const std::vector<ZInfo> &zinfos) {
    for (auto &w : lows) if (!herm(w.data(), delta.data(), n)) return false;
    for (auto &zi : zinfos) {
        int z = (int)zi.Z.size();
        std::vector<u8> bZ(z);
        for (int t = 0; t < z; t++) bZ[t] = NEG[delta[zi.Z[t]]];
        std::vector<std::vector<u8>> sols;
        solve_coset(G, m, n, zi, bZ, sols);
        for (auto &r : sols) {
            std::vector<u8> y(n);
            for (int j = 0; j < n; j++) y[j] = ADD[delta[j]][r[j]];
            int wy = weight(y.data(), n);
            if (wy < d0 - 2) return false;
            u8 fr = herm(r.data(), delta.data(), n);
            if (fr == 0 || fr == 1) return false;
        }
    }
    return true;
}

// ---------------------------------------------------------------- step mode
static void run_step(const char *inpath, int d0, int shard, int nshards, const char *outpath, bool final_mode) {
    FILE *fi = fopen(inpath, "r");
    FILE *fo = fopen(outpath, "w");
    if (!fi || !fo) { fprintf(stderr, "io error\n"); exit(2); }
    std::map<std::string, std::pair<CodeRec, long long>> found;  // key -> rep, hits
    CodeRec R;
    while (read_parent(fi, R)) {
        if (R.idx % nshards != shard) continue;
        const int n = R.n, m = R.k;
        const std::vector<u8> &G = R.G;
        bool eligible = (d0 <= 2) || (R.d >= d0 - 2);
        long long heads_total = 0, orbit_count = 0, Nd0 = 0, Nge3 = 0;
        if (!eligible) {
            fprintf(fo, "N %lld 0 0 0 0\n", R.idx);
            continue;
        }
        for (auto &g : R.gens)
            if (!check_mono(G, m, n, g)) { fprintf(stderr, "parent %lld: invalid generator\n", R.idx); exit(9); }
        std::vector<std::vector<u8>> E;
        complement_basis(G, m, n, E);
        std::vector<u8> B(n * n);
        for (int i = 0; i < m; i++) memcpy(&B[i * n], E[i].data(), n);
        for (int i = 0; i < m; i++) memcpy(&B[(m + i) * n], &G[i * n], n);
        std::vector<u8> Binv;
        if (!invert(B, n, Binv)) { fprintf(stderr, "basis not invertible\n"); exit(9); }
        // low words and zero-set structures for the distance test
        std::vector<std::vector<u8>> lows;
        std::vector<ZInfo> zinfos;
        if (d0 >= 3) {
            for (int w = std::max(1, d0 - 2); w <= d0 - 1; w++) {
                auto ws = words_of_weight(G, m, n, w, true);
                lows.insert(lows.end(), ws.begin(), ws.end());
            }
            for_subsets(n, n - (d0 - 2), [&](const std::vector<int> &Z) { zinfos.push_back(make_zinfo(G, m, n, Z)); });
        }
        long long QM = 1;
        for (int i = 0; i < m; i++) QM *= Q;

        if (final_mode) {
            // projective sieve on e (test (i) depends on e only), then full test on all heads
            long long proj = 0, surv = 0, tested = 0;
            std::vector<std::vector<u8>> cw(lows.size(), std::vector<u8>(m));
            for (size_t w = 0; w < lows.size(); w++)
                for (int i = 0; i < m; i++) cw[w][i] = herm(lows[w].data(), E[i].data(), n);
            std::vector<u8> beta(m), cb(m);
            for (long long code = 1; code < QM; code++) {
                long long t = code;
                for (int i = 0; i < m; i++) { beta[i] = (u8)(t % Q); t /= Q; }
                int f = 0;
                while (!beta[f]) f++;
                if (beta[f] != 1) continue;  // projective representative
                proj++;
                for (int i = 0; i < m; i++) cb[i] = CONJ[beta[i]];
                bool ok = true;
                for (size_t w = 0; w < lows.size() && ok; w++) {
                    u8 s = 0;
                    for (int i = 0; i < m; i++) s = ADD[s][MUL[cw[w][i]][cb[i]]];
                    if (!s) ok = false;
                }
                if (!ok) continue;
                surv++;
                for (int lam = 1; lam < Q; lam++) {
                    std::vector<u8> e(n, 0);
                    for (int i = 0; i < m; i++)
                        if (beta[i]) for (int j = 0; j < n; j++) e[j] = ADD[e[j]][MUL[MUL[(u8)lam][beta[i]]][E[i][j]]];
                    u8 ee = herm(e.data(), e.data(), n);
                    int gi = -1;
                    u8 ge = 0;
                    for (int i = 0; i < m; i++) { ge = herm(&G[i * n], e.data(), n); if (ge) { gi = i; break; } }
                    for (int v = 0; v < Q; v++) {
                        if (ADD[TR[v]][ee] != NEG[1]) continue;  // v + v^q = -1 - <e,e>
                        std::vector<u8> delta(e);
                        u8 coef = MUL[(u8)v][INV[ge]];
                        for (int j = 0; j < n; j++) delta[j] = ADD[delta[j]][MUL[coef][G[gi * n + j]]];
                        tested++;
                        if (child_ok(G, m, n, delta, d0, lows, zinfos)) {
                            Nd0++;
                            std::vector<u8> C = child_generator(G, m, n, delta);
                            int dc = min_distance(C, m + 1, n + 2);
                            fprintf(fo, "X %lld d=%d", R.idx, dc);
                            for (auto x : C) fprintf(fo, " %d", x);
                            fprintf(fo, "\n");
                        }
                    }
                }
            }
            fprintf(fo, "F %lld %lld %lld %lld %lld\n", R.idx, proj, surv, tested, Nd0);
            fflush(fo);
            continue;
        }

        // all heads (e, v) with v + v^q = -1 - <e,e>; index = ecode * Q + v
        std::vector<int> uf((size_t)QM * Q, -2);  // -2 = not a head
        std::vector<std::vector<u8>> ecache;
        auto e_of = [&](long long code, std::vector<u8> &e) {
            e.assign(n, 0);
            long long t = code;
            for (int i = 0; i < m; i++) {
                u8 b = (u8)(t % Q); t /= Q;
                if (b) for (int j = 0; j < n; j++) e[j] = ADD[e[j]][MUL[b][E[i][j]]];
            }
        };
        std::vector<u8> e;
        for (long long code = 1; code < QM; code++) {
            e_of(code, e);
            u8 ee = herm(e.data(), e.data(), n);
            for (int v = 0; v < Q; v++)
                if (ADD[TR[v]][ee] == NEG[1]) { uf[code * Q + v] = (int)(code * Q + v); heads_total++; }
        }
        std::function<int(int)> findp = [&](int a) {
            while (uf[a] != a) { uf[a] = uf[uf[a]]; a = uf[a]; }
            return a;
        };
        // head of index -> delta ; delta -> index
        auto delta_of = [&](long long idx, std::vector<u8> &delta) {
            long long code = idx / Q; int v = (int)(idx % Q);
            e_of(code, delta);
            int gi = -1; u8 ge = 0;
            for (int i = 0; i < m; i++) { ge = herm(&G[i * n], delta.data(), n); if (ge) { gi = i; break; } }
            if (gi < 0) { fprintf(stderr, "functional vanishes\n"); exit(9); }
            u8 coef = MUL[(u8)v][INV[ge]];
            std::vector<u8> d(n);
            for (int j = 0; j < n; j++) d[j] = MUL[coef][G[gi * n + j]];
            for (int j = 0; j < n; j++) delta[j] = ADD[delta[j]][d[j]];
        };
        auto index_of = [&](const std::vector<u8> &delta) -> long long {
            // coefficients c = delta * Binv ; e-part c[0..m), d-part c[m..2m)
            std::vector<u8> c(n, 0);
            for (int i = 0; i < n; i++)
                if (delta[i]) for (int j = 0; j < n; j++) c[j] = ADD[c[j]][MUL[delta[i]][Binv[i * n + j]]];
            long long code = 0;
            for (int i = m - 1; i >= 0; i--) code = code * Q + c[i];
            std::vector<u8> ee(n, 0), dd(n, 0);
            for (int i = 0; i < m; i++)
                if (c[i]) for (int j = 0; j < n; j++) ee[j] = ADD[ee[j]][MUL[c[i]][E[i][j]]];
            for (int i = 0; i < m; i++)
                if (c[m + i]) for (int j = 0; j < n; j++) dd[j] = ADD[dd[j]][MUL[c[m + i]][G[i * n + j]]];
            u8 v = herm(dd.data(), ee.data(), n);
            return code * Q + v;
        };
        // self-check of the parametrization on a few heads
        {
            int checked = 0;
            for (long long idx = 0; idx < (long long)uf.size() && checked < 50; idx++) {
                if (uf[idx] == -2) continue;
                std::vector<u8> dl;
                delta_of(idx, dl);
                if (herm(dl.data(), dl.data(), n) != NEG[1] || index_of(dl) != idx) {
                    fprintf(stderr, "head parametrization error\n"); exit(10);
                }
                checked++;
            }
        }
        std::vector<u8> dl, img(n);
        for (long long idx = 0; idx < (long long)uf.size(); idx++) {
            if (uf[idx] == -2) continue;
            delta_of(idx, dl);
            for (auto &g : R.gens) {
                for (int j = 0; j < n; j++) img[g.perm[j]] = MUL[g.u[j]][dl[j]];
                long long t = index_of(img);
                if (t < 0 || t >= (long long)uf.size() || uf[t] == -2) { fprintf(stderr, "orbit image is not a head\n"); exit(10); }
                int a = findp((int)idx), b = findp((int)t);
                if (a != b) { if (a < b) uf[b] = a; else uf[a] = b; }
            }
        }
        std::unordered_map<int, long long> osize;
        for (long long idx = 0; idx < (long long)uf.size(); idx++)
            if (uf[idx] != -2) osize[findp((int)idx)]++;
        orbit_count = (long long)osize.size();
        std::vector<int> reps;
        for (auto &kv : osize) reps.push_back(kv.first);
        std::sort(reps.begin(), reps.end());
        for (int rep : reps) {
            delta_of(rep, dl);
            bool ok = (d0 <= 2) ? true : child_ok(G, m, n, dl, d0, lows, zinfos);
            if (!ok) continue;
            long long sz = osize[rep];
            Nd0 += sz;
            std::vector<u8> C = child_generator(G, m, n, dl);
            Canon cf = canonical_form(C, m + 1, n + 2, d0 >= 3 ? d0 : 1);
            auto it = found.find(cf.key);
            if (it == found.end()) {
                CodeRec cr; cr.n = n + 2; cr.k = m + 1; cr.G = C; cr.aut = cf.aut; cr.gens = cf.gens;
                cr.d = min_distance(C, m + 1, n + 2);
                for (auto &g : cr.gens)
                    if (!check_mono(C, m + 1, n + 2, g)) { fprintf(stderr, "invalid child automorphism\n"); exit(11); }
                found[cf.key] = {cr, 1};
            } else it->second.second++;
            if (d0 <= 2) {
                // full level: also count children with d >= 3 (census cross-check)
                int dc = found[cf.key].first.d;
                if (dc >= 3) Nge3 += sz;
            }
        }
        fprintf(fo, "N %lld %lld %lld %lld %lld\n", R.idx, heads_total, orbit_count, Nd0, Nge3);
        fflush(fo);
    }
    if (!final_mode)
        for (auto &kv : found)
            write_class(fo, kv.first, kv.second.first.n, kv.second.first.k, kv.second.first.aut, kv.second.first.d,
                        kv.second.first.G, kv.second.first.gens, kv.second.second);
    fclose(fo);
    fclose(fi);
}


// ---------------------------------------------------------------- symmetric stratum
// sigma acts on each coordinate pair by (x_a, x_b) -> (x_b, c^2 x_a), c c^q = -1.
// The sigma-invariant Hermitian self-dual codes of length 2k are exactly
//   C(U) = {(alpha_i + beta_i, c(alpha_i - beta_i))_i : alpha in U, beta in U^perp},
// U an arbitrary linear code of length k; the reduction at a pair corresponds to
// shortening U.  Below: classification of all U (mode ucodes), the codes C(U)
// (mode cu), and the MDS chain U_k = [k, k-4, 5] towards [16,8,9] (mode umds).

static std::vector<std::vector<u8>> herm_dual_basis(const std::vector<u8> &U, int a, int k) {
    if (a == 0) {
        std::vector<std::vector<u8>> B;
        for (int i = 0; i < k; i++) { std::vector<u8> v(k, 0); v[i] = 1; B.push_back(v); }
        return B;
    }
    std::vector<u8> Mc(a * k);
    for (int i = 0; i < a * k; i++) Mc[i] = CONJ[U[i]];
    // right nullspace of Mc: x with sum_j Mc[i][j] x_j = 0  <=>  <x, row_i> = 0 up to conjugation
    std::vector<u8> T(k * a);
    for (int i = 0; i < a; i++)
        for (int j = 0; j < k; j++) T[j * a + i] = Mc[i * k + j];
    return left_kernel(T, k, a);
}

static std::vector<u8> code_CU(const std::vector<u8> &U, int a, int k) {
    std::vector<std::vector<u8>> D = herm_dual_basis(U, a, k);
    std::vector<u8> G;
    for (int i = 0; i < a; i++)
        for (int j = 0; j < k; j++) { G.push_back(U[i * k + j]); G.push_back(MUL[CPAIR][U[i * k + j]]); }
    for (auto &b : D)
        for (int j = 0; j < k; j++) { G.push_back(b[j]); G.push_back(NEG[MUL[CPAIR][b[j]]]); }
    return G;  // k rows of length 2k
}

static void rref_inplace(std::vector<u8> &M, int rows, int cols, std::vector<int> &pivots) {
    pivots.clear();
    int r = 0;
    for (int c = 0; c < cols && r < rows; c++) {
        int piv = -1;
        for (int i = r; i < rows; i++) if (M[i * cols + c]) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != r) for (int j = 0; j < cols; j++) std::swap(M[piv * cols + j], M[r * cols + j]);
        u8 iv = INV[M[r * cols + c]];
        for (int j = 0; j < cols; j++) M[r * cols + j] = MUL[M[r * cols + j]][iv];
        for (int i = 0; i < rows; i++) {
            if (i == r || !M[i * cols + c]) continue;
            u8 f = M[i * cols + c];
            for (int j = 0; j < cols; j++) M[i * cols + j] = SUB[M[i * cols + j]][MUL[f][M[r * cols + j]]];
        }
        pivots.push_back(c);
        r++;
    }
}

// read code lines "n k G" ; returns list
static std::vector<std::pair<int, std::vector<u8>>> read_codes_simple(const char *path, int &n_out) {
    FILE *f = fopen(path, "r");
    std::vector<std::pair<int, std::vector<u8>>> out;
    int n, k;
    while (fscanf(f, "%d %d", &n, &k) == 2) {
        std::vector<u8> G(k * n);
        for (auto &x : G) { int v; if (fscanf(f, "%d", &v) != 1) exit(2); x = (u8)v; }
        out.push_back({k, G});
        n_out = n;
    }
    fclose(f);
    return out;
}

// children of a parent U' (a' x (k-1)): zero extension and all borders [[1,y],[0,U']]
// with y supported on the non-pivot columns of RREF(U'), reduced modulo Aut(U').
// Optional filters: U MDS with distance mds_d; d(C(U)) >= cu_dmin.
static void run_ucodes_step(const char *inpath, const char *outpath, int shard, int nshards,
                            int mds_d, int cu_dmin) {
    FILE *fi = fopen(inpath, "r");
    FILE *fo = fopen(outpath, "w");
    std::map<std::string, std::pair<CodeRec, long long>> found;
    CodeRec R;
    while (read_parent(fi, R)) {
        if (R.idx % nshards != shard) continue;
        const int np = R.n, ap = R.k, k = np + 1;
        std::vector<u8> Gp = R.G;
        std::vector<int> piv;
        if (ap) rref_inplace(Gp, ap, np, piv);
        std::vector<int> free_cols;
        for (int j = 0; j < np; j++) if (std::find(piv.begin(), piv.end(), j) == piv.end()) free_cols.push_back(j);
        const int nf = (int)free_cols.size();
        long long total = 1;
        for (int i = 0; i < nf; i++) total *= Q;
        long long passed = 0, orbits = 0;
        // parent C(U') for the exact child-distance test of C(U) = H_c(Delta; C(U'))
        std::vector<u8> CP;
        std::vector<std::vector<u8>> Hp, cp_lows;
        std::vector<ZInfo> cp_z;
        bool cp_eligible = true;
        if (cu_dmin > 0) {
            CP = code_CU(Gp, ap, np);
            Hp = herm_dual_basis(Gp, ap, np);
            int dP = min_distance(CP, np, 2 * np);
            cp_eligible = dP >= cu_dmin - 2;
            if (cp_eligible) {
                for (int w = std::max(1, cu_dmin - 2); w <= cu_dmin - 1; w++) {
                    auto ws = words_of_weight(CP, np, 2 * np, w, true);
                    cp_lows.insert(cp_lows.end(), ws.begin(), ws.end());
                }
                for_subsets(2 * np, 2 * np - (cu_dmin - 2), [&](const std::vector<int> &Z) { cp_z.push_back(make_zinfo(CP, np, 2 * np, Z)); });
            }
        }
        if (!cp_eligible) {
            fprintf(fo, "N %lld %lld 0 0 0\n", R.idx, total);
            fflush(fo);
            continue;
        }
        const u8 HALF = INV[ADD[1][1]];
        auto consider = [&](const std::vector<u8> &U, int a, long long weight) -> bool {
            if (mds_d > 0) {
                if (a == 0 || k - a + 1 != mds_d) return false;
                bool ok = true;
                for_subsets(k, a, [&](const std::vector<int> &J) {
                    if (!ok) return;
                    std::vector<u8> M(a * a);
                    for (int i = 0; i < a; i++)
                        for (int t = 0; t < a; t++) M[i * a + t] = U[i * k + J[t]];
                    if (rank_of(M, a, a) < a) ok = false;
                });
                if (!ok) return false;
            }
            if (cu_dmin > 0) {
                // U = [[1,y],[0,U']]: head Delta of C(U) over C(U'); alpha' = y/2, beta' in U'^perp, <beta',y> = -1/2
                std::vector<u8> y(U.begin() + 1, U.begin() + k);
                int bj = -1; u8 by = 0;
                for (size_t j = 0; j < Hp.size(); j++) { by = herm(Hp[j].data(), y.data(), np); if (by) { bj = (int)j; break; } }
                if (bj < 0) return false;  // pair projection of rank one: d(C(U)) <= 2
                u8 coef = MUL[NEG[HALF]][INV[by]];
                std::vector<u8> delta(2 * np);
                for (int j = 0; j < np; j++) {
                    u8 al = MUL[HALF][y[j]], be = MUL[coef][Hp[bj][j]];
                    delta[2 * j] = ADD[al][be];
                    delta[2 * j + 1] = MUL[CPAIR][SUB[al][be]];
                }
                if (herm(delta.data(), delta.data(), 2 * np) != NEG[1]) { fprintf(stderr, "head norm error\n"); exit(13); }
                if (!child_ok(CP, np, 2 * np, delta, cu_dmin, cp_lows, cp_z)) return false;
            }
            passed += weight;
            Canon cf = canonical_form(U, a, k);
            auto it = found.find(cf.key);
            if (it == found.end()) {
                CodeRec cr; cr.n = k; cr.k = a; cr.G = U; cr.aut = cf.aut; cr.gens = cf.gens;
                cr.d = (a ? min_distance(U, a, k) : k + 1);
                for (auto &g : cr.gens)
                    if (a && !check_mono(U, a, k, g)) { fprintf(stderr, "invalid automorphism of U\n"); exit(11); }
                found[cf.key] = {cr, 1};
            } else it->second.second++;
            return true;
        };
        if (mds_d == 0) {
            std::vector<u8> U(ap * k, 0);
            for (int i = 0; i < ap; i++)
                for (int j = 0; j < np; j++) U[i * k + 1 + j] = Gp[i * np + j];
            consider(U, ap, 1);
        }
        // border rows: y index = digits on free columns; orbit reduction under parent generators
        std::vector<int> uf(total);
        for (long long i = 0; i < total; i++) uf[i] = (int)i;
        std::function<int(int)> findp = [&](int x) {
            while (uf[x] != x) { uf[x] = uf[uf[x]]; x = uf[x]; }
            return x;
        };
        auto y_of = [&](long long code, std::vector<u8> &y) {
            y.assign(np, 0);
            long long t = code;
            for (int i = 0; i < nf; i++) { y[free_cols[i]] = (u8)(t % Q); t /= Q; }
        };
        auto index_of = [&](std::vector<u8> y) -> long long {
            // reduce modulo rowspace(U') to the representative vanishing on pivot columns
            for (int i = 0; i < ap; i++) {
                u8 f = y[piv[i]];
                if (!f) continue;
                for (int j = 0; j < np; j++) y[j] = SUB[y[j]][MUL[f][Gp[i * np + j]]];
            }
            long long code = 0;
            for (int i = nf - 1; i >= 0; i--) code = code * Q + y[free_cols[i]];
            return code;
        };
        if (total > 1) {
            std::vector<u8> y, img(np);
            for (long long code = 0; code < total; code++) {
                y_of(code, y);
                for (auto &g : R.gens) {
                    for (int j = 0; j < np; j++) img[g.perm[j]] = MUL[g.u[j]][y[j]];
                    long long t = index_of(img);
                    int x1 = findp((int)code), x2 = findp((int)t);
                    if (x1 != x2) { if (x1 < x2) uf[x2] = x1; else uf[x1] = x2; }
                }
            }
        }
        std::unordered_map<int, long long> osize;
        for (long long code = 0; code < total; code++) osize[findp((int)code)]++;
        orbits = (long long)osize.size();
        std::vector<int> reps;
        for (auto &kv : osize) reps.push_back(kv.first);
        std::sort(reps.begin(), reps.end());
        std::vector<u8> U((ap + 1) * k, 0), y;
        for (int rep : reps) {
            y_of(rep, y);
            std::fill(U.begin(), U.end(), 0);
            U[0] = 1;
            for (int j = 0; j < np; j++) U[1 + j] = y[j];
            for (int i = 0; i < ap; i++)
                for (int j = 0; j < np; j++) U[(1 + i) * k + 1 + j] = Gp[i * np + j];
            consider(U, ap + 1, osize[rep]);
        }
        fprintf(fo, "N %lld %lld %lld %lld 0\n", R.idx, total, orbits, passed);
        fflush(fo);
    }
    for (auto &kv : found)
        write_class(fo, kv.first, kv.second.first.n, kv.second.first.k, kv.second.first.aut, kv.second.first.d,
                    kv.second.first.G, kv.second.first.gens, kv.second.second);
    fclose(fo);
    fclose(fi);
}

// sigma-invariant self-dual codes C(U) for a list of U (lines "k a G"); canonical forms of C(U)
static void run_cu(const char *inpath, const char *outpath) {
    int k = 0;
    auto us = read_codes_simple(inpath, k);
    FILE *fo = fopen(outpath, "w");
    for (auto &u : us) {
        std::vector<u8> C = code_CU(u.second, u.first, k);
        // self-duality and sigma-invariance checks
        for (int i = 0; i < k; i++)
            for (int j = 0; j < k; j++)
                if (herm(&C[i * 2 * k], &C[j * 2 * k], 2 * k)) { fprintf(stderr, "C(U) not self-orthogonal\n"); exit(12); }
        if (rank_of(C, k, 2 * k) != k) { fprintf(stderr, "C(U) wrong dimension\n"); exit(12); }
        std::vector<u8> S(2 * k * 2 * k);
        u8 c2 = MUL[CPAIR][CPAIR];
        for (int i = 0; i < k; i++)
            for (int j = 0; j < 2 * k; j++) S[i * 2 * k + j] = C[i * 2 * k + j];
        for (int i = 0; i < k; i++)
            for (int p = 0; p < k; p++) {
                S[(k + i) * 2 * k + 2 * p] = C[i * 2 * k + 2 * p + 1];
                S[(k + i) * 2 * k + 2 * p + 1] = MUL[c2][C[i * 2 * k + 2 * p]];
            }
        if (rank_of(S, 2 * k, 2 * k) != k) { fprintf(stderr, "C(U) not sigma-invariant\n"); exit(12); }
        Canon cf = canonical_form(C, k, 2 * k);
        write_class(fo, cf.key, 2 * k, k, cf.aut, min_distance(C, k, 2 * k), C, cf.gens, 1);
    }
    fclose(fo);
}


// ---------------------------------------------------------------- random phase
// Uniform random literal children of uniformly random literal parents:
// parent class P with probability proportional to 1/|Aut P|, head (e, v) uniform.
// Children with d >= 3 (exact test) are canonicalized and every one is streamed to
// stdout as a binary record key[16] aut(u32) d(u8) G[k*n], one write(2) per record so
// that several workers can share one pipe (records are shorter than PIPE_BUF).
static void run_random(const char *inpath, long long samples, unsigned long long seed) {
    FILE *fi = fopen(inpath, "r");
    std::vector<CodeRec> P;
    CodeRec R;
    while (read_parent(fi, R)) P.push_back(R);
    fclose(fi);
    const int np = P[0].n, m = P[0].k, n = np, nc = np + 2, kc = m + 1;
    std::vector<long double> cum(P.size());
    long double acc = 0;
    for (size_t i = 0; i < P.size(); i++) { acc += 1.0L / strtold(P[i].aut.c_str(), nullptr); cum[i] = acc; }
    // state = splitmix64 finalizer of the seed: distinct seeds start at unrelated points of the
    // 2^64-cycle (a linear seeding would give shifted copies of one stream)
    unsigned long long st = seed + 0x632BE59BD9B4E019ULL;
    st = (st ^ (st >> 30)) * 0xBF58476D1CE4E5B9ULL;
    st = (st ^ (st >> 27)) * 0x94D049BB133111EBULL;
    st ^= st >> 31;
    auto rnd = [&]() {
        st += 0x9E3779B97F4A7C15ULL;
        unsigned long long z = st;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    };
    struct Ctx { bool ready = false; std::vector<std::vector<u8>> E, lows; std::vector<ZInfo> z; };
    std::vector<Ctx> ctx(P.size());
    std::vector<std::vector<u8>> vsol(Q);
    for (int v = 0; v < Q; v++) vsol[TR[v]].push_back((u8)v);
    long long passed = 0;
    std::vector<u8> e(n), delta(n);
    for (long long it = 0; it < samples; it++) {
        long double r = (long double)(rnd() >> 11) / 9007199254740992.0L * acc;
        size_t pi = (size_t)(std::lower_bound(cum.begin(), cum.end(), r) - cum.begin());
        if (pi >= P.size()) pi = P.size() - 1;
        Ctx &cx = ctx[pi];
        const std::vector<u8> &G = P[pi].G;
        if (!cx.ready) {
            complement_basis(G, m, n, cx.E);
            for (int w = 1; w <= 2; w++) { auto ws = words_of_weight(G, m, n, w, true); cx.lows.insert(cx.lows.end(), ws.begin(), ws.end()); }
            for_subsets(n, n - 1, [&](const std::vector<int> &Z) { cx.z.push_back(make_zinfo(G, m, n, Z)); });
            cx.ready = true;
        }
        // random nonzero e in span(E)
        std::fill(e.begin(), e.end(), 0);
        bool nz = false;
        while (!nz) {
            std::fill(e.begin(), e.end(), 0);
            for (int i = 0; i < m; i++) {
                u8 b = (u8)(rnd() % Q);
                if (b) { nz = true; for (int j = 0; j < n; j++) e[j] = ADD[e[j]][MUL[b][cx.E[i][j]]]; }
            }
        }
        u8 ee = herm(e.data(), e.data(), n);
        const std::vector<u8> &vs = vsol[SUB[NEG[1]][ee]];
        u8 v = vs[rnd() % vs.size()];
        int gi = -1; u8 ge = 0;
        for (int i = 0; i < m; i++) { ge = herm(&G[i * n], e.data(), n); if (ge) { gi = i; break; } }
        u8 coef = MUL[v][INV[ge]];
        for (int j = 0; j < n; j++) delta[j] = ADD[e[j]][MUL[coef][G[gi * n + j]]];
        if (!child_ok(G, m, n, delta, 3, cx.lows, cx.z)) continue;
        passed++;
        std::vector<u8> C = child_generator(G, m, n, delta);
        Canon cf = canonical_form(C, kc, nc, 3);
        unsigned char rec[16 + 4 + 1 + 256];
        for (int i = 0; i < 16; i++) rec[i] = (unsigned char)std::stoi(cf.key.substr(2 * i, 2), nullptr, 16);
        uint32_t au = (uint32_t)std::stoul(cf.aut);
        memcpy(rec + 16, &au, 4);
        rec[20] = (unsigned char)cf.dmin;
        memcpy(rec + 21, C.data(), kc * nc);
        size_t len = 21 + (size_t)kc * nc;
        if (write(1, rec, len) != (ssize_t)len) break;
        if ((it + 1) % 200000 == 0) { fprintf(stderr, "samples %lld passed %lld\n", it + 1, passed); fflush(stderr); }
    }
    fprintf(stderr, "done samples %lld passed %lld\n", samples, passed);
}

// compare canonical_form with canonical_form_ref on lines "n k wstart G[k*n]"
static void run_canontest(const char *inpath) {
    FILE *fi = fopen(inpath, "r");
    int n, k, ws;
    long long cnt = 0, bad = 0;
    double t_ref = 0, t_new = 0;
    while (fscanf(fi, "%d %d %d", &n, &k, &ws) == 3) {
        std::vector<u8> G(k * n);
        for (auto &x : G) { int v; if (fscanf(fi, "%d", &v) != 1) exit(2); x = (u8)v; }
        clock_t a = clock();
        Canon r = canonical_form_ref(G, k, n, ws);
        clock_t b = clock();
        Canon f = canonical_form(G, k, n, ws);
        clock_t c = clock();
        t_ref += (double)(b - a) / CLOCKS_PER_SEC;
        t_new += (double)(c - b) / CLOCKS_PER_SEC;
        int dm = k ? min_distance(G, k, n) : n + 1;
        bool ok = r.key == f.key && r.aut == f.aut && r.L == f.L && r.nwords == f.nwords && (k == 0 || f.dmin == dm);
        if (!ok) { bad++; if (bad < 5) printf("MISMATCH %s %s aut %s %s L %d %d W %d %d d %d %d\n", r.key.c_str(), f.key.c_str(), r.aut.c_str(), f.aut.c_str(), r.L, f.L, r.nwords, f.nwords, f.dmin, dm); }
        if (cnt < 3) printf("KEY %s\n", f.key.c_str());
        cnt++;
    }
    printf("canontest codes %lld mismatches %lld ref_ms %.3f new_ms %.3f\n", cnt, bad, 1000 * t_ref / std::max(1LL, cnt), 1000 * t_new / std::max(1LL, cnt));
}

// ---------------------------------------------------------------- lift mode (targeting)
// For a parent D (generators of Aut D given) and an element tau of Aut D of prime order modulo
// scalars, a child U = H_c(delta; D) is invariant under
//   fixed lift  diag(lam, lam) + tau          (lam in mu_{q+1}),  or
//   swap lift   (x0, x1) -> (beta x1, beta c^2 x0) + tau   (lam = beta c),
// only if the class of delta in V/D is a lam-eigenvector of the induced map of tau.  The mode
// enumerates, per parent and per conjugacy class of such cyclic subgroups, all heads whose
// class lies in an eigenspace, tests the invariance directly, and streams the canonical
// records of the d >= 3 children (same format as mode random) to stdout.
static Mono mono_compose(const Mono &g, const Mono &f) {
    int n = (int)f.perm.size();
    Mono h; h.perm.resize(n); h.u.resize(n);
    for (int j = 0; j < n; j++) { h.perm[j] = g.perm[f.perm[j]]; h.u[j] = MUL[g.u[f.perm[j]]][f.u[j]]; }
    return h;
}
static Mono mono_inverse(const Mono &f) {
    int n = (int)f.perm.size();
    Mono h; h.perm.resize(n); h.u.resize(n);
    for (int j = 0; j < n; j++) { h.perm[f.perm[j]] = j; h.u[f.perm[j]] = INV[f.u[j]]; }
    return h;
}
static std::string mono_key(const Mono &f) {
    std::string s;
    for (int p : f.perm) s.push_back((char)p);
    for (u8 u : f.u) s.push_back((char)u);
    return s;
}
static bool mono_scalar(const Mono &f) {
    for (size_t j = 0; j < f.perm.size(); j++) if (f.perm[j] != (int)j || f.u[j] != f.u[0]) return false;
    return true;
}

// representatives of the conjugacy classes (in Aut D) of cyclic subgroups of prime order modulo
// scalars, one generator each
static std::vector<Mono> prime_cyclic_reps(const CodeRec &R, const std::vector<u8> &mu, long long autP) {
    const int n = R.n;
    // group closure
    Mono id; id.perm.resize(n); id.u.assign(n, 1);
    for (int j = 0; j < n; j++) id.perm[j] = j;
    std::vector<Mono> el{id};
    std::unordered_map<std::string, int> pos{{mono_key(id), 0}};
    for (size_t i = 0; i < el.size(); i++)
        for (auto &g : R.gens) {
            Mono h = mono_compose(g, el[i]);
            std::string k = mono_key(h);
            if (!pos.count(k)) { pos[k] = (int)el.size(); el.push_back(h); }
        }
    if ((long long)el.size() != autP) { fprintf(stderr, "parent %lld: closure %zu != aut %lld\n", R.idx, el.size(), autP); exit(9); }
    // cyclic subgroups of prime order modulo scalars, keyed by their least element string
    std::map<std::string, Mono> sub;
    for (auto &g : el) {
        if (mono_scalar(g)) continue;
        Mono cur = g;
        int ord = 1;
        while (!mono_scalar(cur) && ord <= 64) { cur = mono_compose(g, cur); ord++; }
        bool prime = ord >= 2 && ord <= 64;
        for (int t = 2; t * t <= ord && prime; t++) if (ord % t == 0) prime = false;
        if (!prime) continue;
        std::string best;
        Mono pw = g;
        for (int j = 1; j < ord; j++) {
            for (u8 z : mu) {
                Mono zs = pw;
                for (auto &u : zs.u) u = MUL[u][z];
                std::string k = mono_key(zs);
                if (best.empty() || k < best) best = k;
            }
            pw = mono_compose(g, pw);
        }
        if (!sub.count(best)) sub[best] = g;
    }
    std::vector<std::string> skeys;
    std::unordered_map<std::string, int> sidx;
    for (auto &kv : sub) { sidx[kv.first] = (int)skeys.size(); skeys.push_back(kv.first); }
    std::vector<int> uf(skeys.size());
    for (size_t i = 0; i < uf.size(); i++) uf[i] = (int)i;
    std::function<int(int)> fnd = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
    auto subkey = [&](const Mono &g) {
        Mono cur = g;
        int ord = 1;
        while (!mono_scalar(cur)) { cur = mono_compose(g, cur); ord++; }
        std::string best;
        Mono pw = g;
        for (int j = 1; j < ord; j++) {
            for (u8 z : mu) {
                Mono zs = pw;
                for (auto &u : zs.u) u = MUL[u][z];
                std::string k = mono_key(zs);
                if (best.empty() || k < best) best = k;
            }
            pw = mono_compose(g, pw);
        }
        return best;
    };
    for (auto &kv : sub)
        for (auto &h : R.gens) {
            Mono c = mono_compose(mono_compose(h, kv.second), mono_inverse(h));
            std::string k = subkey(c);
            auto it = sidx.find(k);
            if (it == sidx.end()) { fprintf(stderr, "conjugate subgroup missing\n"); exit(9); }
            int a = fnd(sidx[kv.first]), b = fnd(it->second);
            if (a != b) uf[a] = b;
        }
    std::vector<Mono> reps;
    for (size_t i = 0; i < skeys.size(); i++) if (fnd((int)i) == (int)i) reps.push_back(sub[skeys[i]]);
    return reps;
}

static void run_lift(const char *inpath, long long maxheads) {
    FILE *fi = fopen(inpath, "r");
    std::vector<u8> mu;
    for (int e = 0; e < Q - 1; e += (Q - 1) / (QB + 1)) mu.push_back(POWW[e]);
    std::vector<std::vector<u8>> vsol(Q);
    for (int v = 0; v < Q; v++) vsol[TR[v]].push_back((u8)v);
    CodeRec R;
    while (read_parent(fi, R)) {
        const int n = R.n, m = R.k, nc = n + 2, kc = m + 1;
        const std::vector<u8> &G = R.G;
        long long autP = atoll(R.aut.c_str());
        if (R.gens.empty() || autP <= (long long)mu.size() || autP > 3000000) {
            fprintf(stderr, "L %lld aut %lld skipped\n", R.idx, autP);
            continue;
        }
        for (auto &g : R.gens)
            if (!check_mono(G, m, n, g)) { fprintf(stderr, "parent %lld: invalid generator\n", R.idx); exit(9); }
        std::vector<Mono> reps = prime_cyclic_reps(R, mu, autP);
        if (g_lift_prime) {
            std::vector<Mono> keep;
            for (auto &t : reps) {
                Mono cur = t;
                int ord = 1;
                while (!mono_scalar(cur)) { cur = mono_compose(t, cur); ord++; }
                if (ord == g_lift_prime) keep.push_back(t);
            }
            reps.swap(keep);
        }
        // parent context
        std::vector<std::vector<u8>> E;
        complement_basis(G, m, n, E);
        std::vector<u8> B(n * n);
        for (int i = 0; i < m; i++) memcpy(&B[i * n], E[i].data(), n);
        for (int i = 0; i < m; i++) memcpy(&B[(m + i) * n], &G[i * n], n);
        std::vector<u8> Binv;
        if (!invert(B, n, Binv)) { fprintf(stderr, "basis not invertible\n"); exit(9); }
        std::vector<std::vector<u8>> lows;
        for (int w = 1; w <= 2; w++) { auto ws = words_of_weight(G, m, n, w, true); lows.insert(lows.end(), ws.begin(), ws.end()); }
        std::vector<ZInfo> zinfos;
        for_subsets(n, n - 1, [&](const std::vector<int> &Z) { zinfos.push_back(make_zinfo(G, m, n, Z)); });
        long long QM = 1;
        for (int i = 0; i < m; i++) QM *= Q;
        // Aut(D)-orbits on heads: index = ecode * Q + v (as in mode step); visited bitset
        std::vector<uint64_t> seenb((size_t)(QM * Q + 63) / 64, 0);
        auto seen_get = [&](long long i) { return (seenb[i >> 6] >> (i & 63)) & 1; };
        auto seen_set = [&](long long i) { seenb[i >> 6] |= 1ULL << (i & 63); };
        auto index_of = [&](const std::vector<u8> &dl) -> long long {
            std::vector<u8> c(n, 0);
            for (int i = 0; i < n; i++)
                if (dl[i]) for (int j = 0; j < n; j++) c[j] = ADD[c[j]][MUL[dl[i]][Binv[i * n + j]]];
            long long code = 0;
            for (int i = m - 1; i >= 0; i--) code = code * Q + c[i];
            std::vector<u8> ee(n, 0), dd(n, 0);
            for (int i = 0; i < m; i++)
                if (c[i]) for (int j = 0; j < n; j++) ee[j] = ADD[ee[j]][MUL[c[i]][E[i][j]]];
            for (int i = 0; i < m; i++)
                if (c[m + i]) for (int j = 0; j < n; j++) dd[j] = ADD[dd[j]][MUL[c[m + i]][G[i * n + j]]];
            return code * Q + herm(dd.data(), ee.data(), n);
        };
        auto delta_of = [&](long long idx, std::vector<u8> &dl) {
            long long code = idx / Q, t = code;
            int v = (int)(idx % Q);
            dl.assign(n, 0);
            for (int i = 0; i < m; i++) {
                u8 b = (u8)(t % Q); t /= Q;
                if (b) for (int j = 0; j < n; j++) dl[j] = ADD[dl[j]][MUL[b][E[i][j]]];
            }
            int gi = -1; u8 ge = 0;
            for (int i = 0; i < m; i++) { ge = herm(&G[i * n], dl.data(), n); if (ge) { gi = i; break; } }
            u8 coef = MUL[(u8)v][INV[ge]];
            for (int j = 0; j < n; j++) dl[j] = ADD[dl[j]][MUL[coef][G[gi * n + j]]];
        };
        auto mark_orbit = [&](long long idx0) {
            std::vector<long long> stack{idx0};
            seen_set(idx0);
            std::vector<u8> dl, img(n);
            long long sz = 0;
            while (!stack.empty()) {
                long long idx = stack.back();
                stack.pop_back();
                sz++;
                delta_of(idx, dl);
                for (auto &g : R.gens) {
                    for (int j = 0; j < n; j++) img[g.perm[j]] = MUL[g.u[j]][dl[j]];
                    long long t = index_of(img);
                    if (!seen_get(t)) { seen_set(t); stack.push_back(t); }
                }
            }
            return sz;
        };
        long long heads = 0, invariant = 0, out = 0, skipped = 0, dup = 0, orbit_heads = 0, lowaut = 0;
        long long hit_fixed = 0, hit_swap = 0, hit_other = 0;
        std::vector<u8> y(n), cvec(n), e(n), delta(n);
        for (auto &tau : reps) {
            std::vector<u8> T(m * m);
            for (int i = 0; i < m; i++) {
                std::fill(y.begin(), y.end(), 0);
                for (int j = 0; j < n; j++) y[tau.perm[j]] = MUL[tau.u[j]][E[i][j]];
                std::fill(cvec.begin(), cvec.end(), 0);
                for (int a = 0; a < n; a++)
                    if (y[a]) for (int j = 0; j < n; j++) cvec[j] = ADD[cvec[j]][MUL[y[a]][Binv[a * n + j]]];
                for (int j = 0; j < m; j++) T[i * m + j] = cvec[j];
            }
            std::vector<u8> lams(mu);
            for (u8 z : mu) lams.push_back(MUL[CPAIR][z]);
            for (u8 lam : lams) {
                std::vector<u8> M(T);
                for (int i = 0; i < m; i++) M[i * m + i] = SUB[M[i * m + i]][lam];
                auto K = left_kernel(M, m, m);
                int t = (int)K.size();
                if (!t) continue;
                long long cnt = 1;
                for (int i = 0; i < t; i++) cnt *= Q;
                if (cnt * QB > maxheads) { skipped += cnt * QB; continue; }
                const bool filt = g_lift_minaut > QB + 1 && cnt * QB > g_lift_full_below;
                for (long long code = 1; code < cnt; code++) {
                    std::vector<u8> a(m, 0);
                    long long tt = code;
                    for (int i = 0; i < t; i++) {
                        u8 c = (u8)(tt % Q); tt /= Q;
                        if (c) for (int r = 0; r < m; r++) a[r] = ADD[a[r]][MUL[c][K[i][r]]];
                    }
                    long long ecode = 0;
                    for (int i = m - 1; i >= 0; i--) ecode = ecode * Q + a[i];
                    std::fill(e.begin(), e.end(), 0);
                    for (int i = 0; i < m; i++) if (a[i]) for (int j = 0; j < n; j++) e[j] = ADD[e[j]][MUL[a[i]][E[i][j]]];
                    u8 ee = herm(e.data(), e.data(), n);
                    int gi = -1; u8 ge = 0;
                    for (int i = 0; i < m; i++) { ge = herm(&G[i * n], e.data(), n); if (ge) { gi = i; break; } }
                    for (u8 v : vsol[SUB[NEG[1]][ee]]) {
                        heads++;
                        long long hidx = ecode * Q + v;
                        if (seen_get(hidx)) { dup++; continue; }
                        u8 coef = MUL[v][INV[ge]];
                        for (int j = 0; j < n; j++) delta[j] = ADD[e[j]][MUL[coef][G[gi * n + j]]];
                        std::vector<u8> C = child_generator(G, m, n, delta);
                        Mono th; th.perm.resize(nc); th.u.resize(nc);
                        for (int j = 0; j < n; j++) { th.perm[2 + j] = 2 + tau.perm[j]; th.u[2 + j] = tau.u[j]; }
                        bool inv = false;
                        for (u8 z : mu) {
                            th.perm[0] = 0; th.perm[1] = 1; th.u[0] = th.u[1] = z;
                            if (check_mono(C, kc, nc, th)) { inv = true; if (z == lam) hit_fixed++; else hit_other++; break; }
                        }
                        if (!inv)
                            for (u8 beta : mu) {
                                th.perm[0] = 1; th.u[0] = MUL[beta][MUL[CPAIR][CPAIR]];
                                th.perm[1] = 0; th.u[1] = beta;
                                if (check_mono(C, kc, nc, th)) { inv = true; if (MUL[beta][CPAIR] == lam) hit_swap++; else hit_other++; break; }
                            }
                        if (!inv) continue;
                        invariant++;
                        if (index_of(delta) != hidx) { fprintf(stderr, "lift head index mismatch\n"); exit(10); }
                        orbit_heads += mark_orbit(hidx);
                        if (!child_ok(G, m, n, delta, 3, lows, zinfos)) continue;
                        if (filt) {
                            std::vector<std::vector<u8>> lb;
                            int LL = 0, dd = 0;
                            word_layer(C, kc, nc, 3, lb, LL, dd);
                            std::vector<uint64_t> cc, hh;
                            wl_colors(nc, lb, LL, cc, hh);
                            long long lim = (g_lift_minaut + QB) / (QB + 1);
                            if (rref_connected(C, kc, nc) && perm_bound(nc, cc, hh, lim) * (QB + 1) < g_lift_minaut) { lowaut++; continue; }
                        }
                        Canon cf = canonical_form(C, kc, nc, 3);
                        unsigned char rec[16 + 4 + 1 + 256];
                        for (int i = 0; i < 16; i++) rec[i] = (unsigned char)std::stoi(cf.key.substr(2 * i, 2), nullptr, 16);
                        uint32_t au = (uint32_t)std::stoul(cf.aut);
                        memcpy(rec + 16, &au, 4);
                        rec[20] = (unsigned char)cf.dmin;
                        memcpy(rec + 21, C.data(), kc * nc);
                        size_t len = 21 + (size_t)kc * nc;
                        if (write(1, rec, len) != (ssize_t)len) exit(0);
                        out++;
                    }
                }
            }
        }
        fprintf(stderr, "L %lld aut %lld subgroups %zu classes %zu heads %lld seen %lld invariant_orbits %lld orbit_heads %lld records %lld lowaut_skipped %lld skipped_heads %lld fixed %lld swap %lld other %lld\n",
                R.idx, autP, reps.size(), reps.size(), heads, dup, invariant, orbit_heads, out, lowaut, skipped, hit_fixed, hit_swap, hit_other);
        fflush(stderr);
    }
    fclose(fi);
}

// fast key validation on lines "n k wstart G": Traces key/aut, fast key/aut/path, and the fast key of
// random unitary-monomial images with random row operations (must agree)
static void run_fasttest(const char *inpath, int reps, unsigned long long seed) {
    FILE *fi = fopen(inpath, "r");
    unsigned long long st = seed * 0x9E3779B97F4A7C15ULL + 99;
    auto rnd = [&]() { st += 0x9E3779B97F4A7C15ULL; unsigned long long z = st; z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); };
    std::vector<u8> mu;
    for (int e = 0; e < Q - 1; e += (Q - 1) / (QB + 1)) mu.push_back(POWW[e]);
    int n, k, ws;
    long long cnt = 0, nfast = 0, bad_inv = 0, bad_aut = 0;
    double tT = 0, tF = 0;
    while (fscanf(fi, "%d %d %d", &n, &k, &ws) == 3) {
        std::vector<u8> G(k * n);
        for (auto &x : G) { int v; if (fscanf(fi, "%d", &v) != 1) exit(2); x = (u8)v; }
        g_fastkey = false;
        clock_t a = clock();
        Canon t = canonical_form(G, k, n, ws);
        clock_t b = clock();
        g_fastkey = true;
        Canon f = canonical_form(G, k, n, ws);
        clock_t c = clock();
        tT += (double)(b - a) / CLOCKS_PER_SEC; tF += (double)(c - b) / CLOCKS_PER_SEC;
        if (f.fast) { nfast++; if (t.aut != f.aut) bad_aut++; }
        for (int r = 0; r < reps; r++) {
            std::vector<int> perm(n);
            for (int j = 0; j < n; j++) perm[j] = j;
            for (int j = n - 1; j > 0; j--) std::swap(perm[j], perm[rnd() % (j + 1)]);
            std::vector<u8> H(k * n, 0), us(n);
            for (int j = 0; j < n; j++) us[j] = mu[rnd() % mu.size()];
            for (int i = 0; i < k; i++)
                for (int j = 0; j < n; j++) H[i * n + perm[j]] = MUL[us[j]][G[i * n + j]];
            // random row operations
            for (int it = 0; it < 3 * k; it++) {
                int i1 = rnd() % k, i2 = rnd() % k;
                if (i1 == i2) continue;
                u8 f2 = (u8)(rnd() % Q);
                for (int j = 0; j < n; j++) H[i1 * n + j] = ADD[H[i1 * n + j]][MUL[f2][H[i2 * n + j]]];
            }
            if (rank_of(H, k, n) != k) continue;
            Canon g = canonical_form(H, k, n, ws);
            if (g.key != f.key || g.fast != f.fast) bad_inv++;
        }
        printf("R %s %s %s %s %d\n", t.key.c_str(), t.aut.c_str(), f.key.c_str(), f.aut.c_str(), f.fast ? 1 : 0);
        cnt++;
    }
    fprintf(stderr, "fasttest codes %lld fast %lld bad_invariance %lld bad_aut %lld traces_ms %.3f fast_ms %.3f\n", cnt, nfast, bad_inv, bad_aut,
            1000 * tT / std::max(1LL, cnt), 1000 * tF / std::max(1LL, cnt));
}

// re-key binary records key[16] aut(u32) d(u8) G[k*n] (records idx % nshards == shard) with the
// current key function; aut and d are checked against the stored values
static void run_rekey(const char *inpath, const char *outpath, int n, int k, int shard, int nshards) {
    FILE *fi = fopen(inpath, "rb");
    FILE *fo = fopen(outpath, "wb");
    if (!fi || !fo) { fprintf(stderr, "io error\n"); exit(2); }
    const size_t len = 21 + (size_t)k * n;
    std::vector<unsigned char> rec(len);
    std::vector<u8> G(k * n);
    long long idx = 0, done = 0, nfast = 0;
    while (fread(rec.data(), 1, len, fi) == len) {
        if (idx++ % nshards != shard) continue;
        memcpy(G.data(), rec.data() + 21, k * n);
        Canon cf = canonical_form(G, k, n, 3);
        uint32_t au;
        memcpy(&au, rec.data() + 16, 4);
        if ((uint32_t)std::stoul(cf.aut) != au || cf.dmin != rec[20]) { fprintf(stderr, "rekey: aut/d mismatch at record %lld\n", idx - 1); exit(12); }
        for (int i = 0; i < 16; i++) rec[i] = (unsigned char)std::stoi(cf.key.substr(2 * i, 2), nullptr, 16);
        fwrite(rec.data(), 1, len, fo);
        done++;
        nfast += cf.fast;
    }
    fclose(fo);
    fclose(fi);
    fprintf(stderr, "rekey shard %d records %lld fast %lld\n", shard, done, nfast);
}

// Random lift (targeting): heads drawn uniformly from the eigenspaces (tau, lam) of all parents, as in
// mode lift but without exhaustion; children invariant under a lift of tau with d >= 3 are
// canonicalized and streamed in the record format of mode random.
static void run_liftrand(const char *inpath, long long samples, unsigned long long seed) {
    FILE *fi = fopen(inpath, "r");
    std::vector<u8> mu;
    for (int e = 0; e < Q - 1; e += (Q - 1) / (QB + 1)) mu.push_back(POWW[e]);
    std::vector<u8> lams(mu);
    for (u8 z : mu) lams.push_back(MUL[CPAIR][z]);
    std::vector<std::vector<u8>> vsol(Q);
    for (int v = 0; v < Q; v++) vsol[TR[v]].push_back((u8)v);
    struct Ctx { CodeRec R; std::vector<std::vector<u8>> E, lows; std::vector<ZInfo> z; };
    struct Space { int p; Mono tau; std::vector<std::vector<u8>> K; };
    std::vector<Ctx> P;
    std::vector<Space> S;
    std::vector<long double> cum;
    long double acc = 0;
    CodeRec R;
    while (read_parent(fi, R)) {
        long long autP = atoll(R.aut.c_str());
        if (R.gens.empty() || autP <= (long long)mu.size() || autP > 3000000) continue;
        const int n = R.n, m = R.k;
        for (auto &g : R.gens)
            if (!check_mono(R.G, m, n, g)) { fprintf(stderr, "parent %lld: invalid generator\n", R.idx); exit(9); }
        std::vector<Mono> reps = prime_cyclic_reps(R, mu, autP);
        Ctx cx;
        cx.R = R;
        complement_basis(R.G, m, n, cx.E);
        std::vector<u8> B(n * n);
        for (int i = 0; i < m; i++) memcpy(&B[i * n], cx.E[i].data(), n);
        for (int i = 0; i < m; i++) memcpy(&B[(m + i) * n], &R.G[i * n], n);
        std::vector<u8> Binv;
        if (!invert(B, n, Binv)) { fprintf(stderr, "basis not invertible\n"); exit(9); }
        for (int w = 1; w <= 2; w++) { auto ws = words_of_weight(R.G, m, n, w, true); cx.lows.insert(cx.lows.end(), ws.begin(), ws.end()); }
        for_subsets(n, n - 1, [&](const std::vector<int> &Z) { cx.z.push_back(make_zinfo(R.G, m, n, Z)); });
        std::vector<u8> y(n), cvec(n);
        for (auto &tau : reps) {
            std::vector<u8> T(m * m);
            for (int i = 0; i < m; i++) {
                std::fill(y.begin(), y.end(), 0);
                for (int j = 0; j < n; j++) y[tau.perm[j]] = MUL[tau.u[j]][cx.E[i][j]];
                std::fill(cvec.begin(), cvec.end(), 0);
                for (int a = 0; a < n; a++)
                    if (y[a]) for (int j = 0; j < n; j++) cvec[j] = ADD[cvec[j]][MUL[y[a]][Binv[a * n + j]]];
                for (int j = 0; j < m; j++) T[i * m + j] = cvec[j];
            }
            for (u8 lam : lams) {
                std::vector<u8> M(T);
                for (int i = 0; i < m; i++) M[i * m + i] = SUB[M[i * m + i]][lam];
                auto K = left_kernel(M, m, m);
                if (K.empty()) continue;
                long double w = 1;
                for (size_t i = 0; i < K.size(); i++) w *= Q;
                acc += w;
                cum.push_back(acc);
                S.push_back({(int)P.size(), tau, K});
            }
        }
        P.push_back(std::move(cx));
    }
    fclose(fi);
    fprintf(stderr, "liftrand parents %zu eigenspaces %zu\n", P.size(), S.size());
    if (S.empty()) return;
    unsigned long long st = seed + 0x632BE59BD9B4E019ULL;
    st = (st ^ (st >> 30)) * 0xBF58476D1CE4E5B9ULL;
    st = (st ^ (st >> 27)) * 0x94D049BB133111EBULL;
    st ^= st >> 31;
    auto rnd = [&]() {
        st += 0x9E3779B97F4A7C15ULL;
        unsigned long long z = st;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    };
    long long invariant = 0, out = 0;
    for (long long it = 0; it < samples; it++) {
        long double r = (long double)(rnd() >> 11) / 9007199254740992.0L * acc;
        size_t si = (size_t)(std::lower_bound(cum.begin(), cum.end(), r) - cum.begin());
        if (si >= S.size()) si = S.size() - 1;
        const Space &sp = S[si];
        const Ctx &cx = P[sp.p];
        const int n = cx.R.n, m = cx.R.k, nc = n + 2, kc = m + 1;
        const std::vector<u8> &G = cx.R.G;
        std::vector<u8> a(m, 0);
        bool nz = false;
        while (!nz) {
            std::fill(a.begin(), a.end(), 0);
            for (auto &kv : sp.K) {
                u8 c = (u8)(rnd() % Q);
                if (c) { nz = true; for (int r2 = 0; r2 < m; r2++) a[r2] = ADD[a[r2]][MUL[c][kv[r2]]]; }
            }
            if (nz) { nz = false; for (u8 x : a) if (x) nz = true; }
        }
        std::vector<u8> e(n, 0), delta(n);
        for (int i = 0; i < m; i++) if (a[i]) for (int j = 0; j < n; j++) e[j] = ADD[e[j]][MUL[a[i]][cx.E[i][j]]];
        u8 ee = herm(e.data(), e.data(), n);
        int gi = -1; u8 ge = 0;
        for (int i = 0; i < m; i++) { ge = herm(&G[i * n], e.data(), n); if (ge) { gi = i; break; } }
        const std::vector<u8> &vs = vsol[SUB[NEG[1]][ee]];
        u8 v = vs[rnd() % vs.size()];
        u8 coef = MUL[v][INV[ge]];
        for (int j = 0; j < n; j++) delta[j] = ADD[e[j]][MUL[coef][G[gi * n + j]]];
        std::vector<u8> C = child_generator(G, m, n, delta);
        Mono th; th.perm.resize(nc); th.u.resize(nc);
        for (int j = 0; j < n; j++) { th.perm[2 + j] = 2 + sp.tau.perm[j]; th.u[2 + j] = sp.tau.u[j]; }
        bool inv = false;
        for (u8 z : mu) {
            th.perm[0] = 0; th.perm[1] = 1; th.u[0] = th.u[1] = z;
            if (check_mono(C, kc, nc, th)) { inv = true; break; }
        }
        if (!inv)
            for (u8 beta : mu) {
                th.perm[0] = 1; th.u[0] = MUL[beta][MUL[CPAIR][CPAIR]];
                th.perm[1] = 0; th.u[1] = beta;
                if (check_mono(C, kc, nc, th)) { inv = true; break; }
            }
        if (!inv) continue;
        invariant++;
        if (!child_ok(G, m, n, delta, 3, cx.lows, cx.z)) continue;
        Canon cf = canonical_form(C, kc, nc, 3);
        unsigned char rec[16 + 4 + 1 + 256];
        for (int i = 0; i < 16; i++) rec[i] = (unsigned char)std::stoi(cf.key.substr(2 * i, 2), nullptr, 16);
        uint32_t au = (uint32_t)std::stoul(cf.aut);
        memcpy(rec + 16, &au, 4);
        rec[20] = (unsigned char)cf.dmin;
        memcpy(rec + 21, C.data(), kc * nc);
        size_t len = 21 + (size_t)kc * nc;
        if (write(1, rec, len) != (ssize_t)len) break;
        out++;
        if (out % 100000 == 0) { fprintf(stderr, "liftrand samples %lld invariant %lld records %lld\n", it + 1, invariant, out); fflush(stderr); }
    }
}

// Rate of children with d >= d0: for every parent line, `samples` uniformly random heads (e, v) are tested
// exactly (child_ok); output "R idx aut d hits tested".  With parents drawn uniformly among literal codes,
// the hit fraction times sum_P |Mon|/|Aut P| * q(Q^m - 1) estimates the number of children with d >= d0
// (parent census lemma).
static void run_rate(const char *inpath, int d0, long long samples, unsigned long long seed) {
    FILE *fi = fopen(inpath, "r");
    std::vector<std::vector<u8>> vsol(Q);
    for (int v = 0; v < Q; v++) vsol[TR[v]].push_back((u8)v);
    unsigned long long st = seed + 0x632BE59BD9B4E019ULL;
    st = (st ^ (st >> 30)) * 0xBF58476D1CE4E5B9ULL;
    st = (st ^ (st >> 27)) * 0x94D049BB133111EBULL;
    st ^= st >> 31;
    auto rnd = [&]() {
        st += 0x9E3779B97F4A7C15ULL;
        unsigned long long z = st;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    };
    CodeRec R;
    while (read_parent(fi, R)) {
        const int n = R.n, m = R.k;
        const std::vector<u8> &G = R.G;
        if (R.d < d0 - 2) { printf("R %lld %s %d 0 0\n", R.idx, R.aut.c_str(), R.d); continue; }
        std::vector<std::vector<u8>> E, lows;
        complement_basis(G, m, n, E);
        for (int w = std::max(1, d0 - 2); w <= d0 - 1; w++) {
            auto ws = words_of_weight(G, m, n, w, true);
            lows.insert(lows.end(), ws.begin(), ws.end());
        }
        std::vector<ZInfo> z;
        for_subsets(n, n - (d0 - 2), [&](const std::vector<int> &Z) { z.push_back(make_zinfo(G, m, n, Z)); });
        long long hits = 0;
        std::vector<u8> e(n), delta(n);
        for (long long it = 0; it < samples; it++) {
            bool nz = false;
            while (!nz) {
                std::fill(e.begin(), e.end(), 0);
                for (int i = 0; i < m; i++) {
                    u8 b = (u8)(rnd() % Q);
                    if (b) { nz = true; for (int j = 0; j < n; j++) e[j] = ADD[e[j]][MUL[b][E[i][j]]]; }
                }
            }
            u8 ee = herm(e.data(), e.data(), n);
            const std::vector<u8> &vs = vsol[SUB[NEG[1]][ee]];
            u8 v = vs[rnd() % vs.size()];
            int gi = -1; u8 ge = 0;
            for (int i = 0; i < m; i++) { ge = herm(&G[i * n], e.data(), n); if (ge) { gi = i; break; } }
            u8 coef = MUL[v][INV[ge]];
            for (int j = 0; j < n; j++) delta[j] = ADD[e[j]][MUL[coef][G[gi * n + j]]];
            if (child_ok(G, m, n, delta, d0, lows, z)) hits++;
        }
        printf("R %lld %s %d %lld %lld %zu\n", R.idx, R.aut.c_str(), R.d, hits, samples, lows.size());
        fflush(stdout);
    }
    fclose(fi);
}

// ---------------------------------------------------------------- GF(4) length-24 sampler
// Parent lines: "H id aut quota expected_N M[11*22]" (RREF rows of a Hermitian self-dual [22,11,>=6] code over
// GF(4), entries 0,1,2,3 = 0,1,w,w^2).  Quotient extension of the parent (Harada--Munemasa form): for a
// projective a in GF(4)^11 put x[p_i] = conj(a_i), (s,t) = (0,1) for odd wt(a) and (w,w^2) otherwise; the child is
// generated by (G_i, a_i, a_i) and (x, s, t).  It has d >= 8 iff every coefficient row u of a weight-6 parent
// word has u.a != 0 and a is not the syndrome S(e)_i = <G_i, e> of an error of weight <= 5.  The mode recomputes
// the admissible set N(P) (compared with expected_N), draws `quota` uniform admissible parameters and streams
// records key[16] aut(u32) d(u8) G packed 2 bits/entry (72 bytes).  "N id admissible" lines go to stderr.
static void run_h24(const char *inpath, unsigned long long seed, bool exhaustive = false) {
    if (Q != 4) { fprintf(stderr, "h24 mode needs --q 2\n"); exit(2); }
    const int n = 22, m = 11, nc = 24, kc = 12;
    unsigned long long st = seed + 0x632BE59BD9B4E019ULL;
    st = (st ^ (st >> 30)) * 0xBF58476D1CE4E5B9ULL;
    st = (st ^ (st >> 27)) * 0x94D049BB133111EBULL;
    st ^= st >> 31;
    auto rnd = [&]() {
        st += 0x9E3779B97F4A7C15ULL;
        unsigned long long z = st;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    };
    FILE *fi = fopen(inpath, "r");
    if (!fi) { fprintf(stderr, "io\n"); exit(2); }
    std::vector<uint64_t> bitmap((1u << 22) / 64);
    char tag[8];
    long long id, quota, expectedN;
    char autbuf[64];
    while (fscanf(fi, "%7s %lld %63s %lld %lld", tag, &id, autbuf, &quota, &expectedN) == 5) {
        std::vector<u8> G(m * n);
        for (auto &x : G) { int v; if (fscanf(fi, "%d", &v) != 1) exit(2); x = (u8)v; }
        std::vector<Mono> gens;
        if (exhaustive) {
            int ng;
            if (fscanf(fi, "%d", &ng) != 1) exit(2);
            gens.resize(ng);
            for (auto &g : gens) {
                g.perm.resize(n); g.u.resize(n);
                for (auto &p : g.perm) if (fscanf(fi, "%d", &p) != 1) exit(2);
                for (auto &u : g.u) { int v; if (fscanf(fi, "%d", &v) != 1) exit(2); u = (u8)v; }
                if (!check_mono(G, m, n, g)) { fprintf(stderr, "parent %lld: invalid generator\n", id); exit(9); }
            }
        }
        // RREF input: pivot p_i = first nonzero column of row i, equal to 1 and zero in the other rows
        int piv[11];
        for (int i = 0; i < m; i++) {
            int p = 0;
            while (p < n && !G[i * n + p]) p++;
            if (p == n || G[i * n + p] != 1 || (i && p <= piv[i - 1])) { fprintf(stderr, "parent %lld: not in RREF\n", id); exit(9); }
            for (int r = 0; r < m; r++) if (r != i && G[r * n + p]) { fprintf(stderr, "parent %lld: not in RREF\n", id); exit(9); }
            piv[i] = p;
        }
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++)
                if (herm(&G[i * n], &G[j * n], n)) { fprintf(stderr, "parent %lld: not self-orthogonal\n", id); exit(9); }
        // syndrome contributions: S(e) = sum_j conj(e_j) col_j, packed as lo | hi << 11
        auto pack = [&](const u8 *v) {
            uint32_t lo = 0, hi = 0;
            for (int i = 0; i < m; i++) { if (v[i] & 1) lo |= 1u << i; if (v[i] & 2) hi |= 1u << i; }
            return lo | (hi << 11);
        };
        std::vector<uint32_t> contrib(n * 4, 0);
        for (int j = 0; j < n; j++)
            for (int val = 1; val < 4; val++) {
                u8 col[11];
                for (int i = 0; i < m; i++) col[i] = MUL[CONJ[val]][G[i * n + j]];
                contrib[j * 4 + val] = pack(col);
            }
        std::fill(bitmap.begin(), bitmap.end(), 0);
        long long marked = 0;
        std::function<void(int, int, uint32_t)> mark = [&](int start, int left, uint32_t syn) {
            bitmap[syn >> 6] |= 1ULL << (syn & 63);
            marked++;
            if (!left) return;
            for (int j = start; j < n; j++)
                for (int val = 1; val < 4; val++) mark(j + 1, left - 1, syn ^ contrib[j * 4 + val]);
        };
        mark(0, 5, 0);
        if (marked != 7035403) { fprintf(stderr, "error pattern count %lld\n", marked); exit(9); }
        // weight-6 parent words: coefficient rows u (the pivot part), via both information sets
        std::vector<std::vector<u8>> byw;
        if (!gf4_low_words(G, m, n, 6, byw)) { fprintf(stderr, "parent %lld: information sets\n", id); exit(9); }
        for (int w = 1; w <= 5; w++) if (!byw[w].empty()) { fprintf(stderr, "parent %lld: distance below 6\n", id); exit(9); }
        std::vector<uint32_t> ulo, uhi;
        for (size_t o = 0; o < byw[6].size(); o += n) {
            uint32_t lo = 0, hi = 0;
            for (int i = 0; i < m; i++) { u8 x = byw[6][o + piv[i]]; if (x & 1) lo |= 1u << i; if (x & 2) hi |= 1u << i; }
            ulo.push_back(lo); uhi.push_back(hi);
        }
        // admissible projective parameters a (first nonzero coordinate equal to 1)
        std::vector<uint32_t> adm;
        for (uint32_t code = 1; code < (1u << 22); code++) {
            uint32_t lo = code & 0x7FF, hi = code >> 11;
            uint32_t nz = lo | hi;
            int f = __builtin_ctz(nz);
            if (!(((lo >> f) & 1) && !((hi >> f) & 1))) continue;   // leading entry must be 1
            if ((bitmap[code >> 6] >> (code & 63)) & 1) continue;
            bool ok = true;
            for (size_t t = 0; t < ulo.size() && ok; t++) {
                int s_lo = (__builtin_popcount(ulo[t] & lo) + __builtin_popcount(uhi[t] & hi)) & 1;
                int s_hi = (__builtin_popcount(ulo[t] & hi) + __builtin_popcount(uhi[t] & lo) + __builtin_popcount(uhi[t] & hi)) & 1;
                if (!s_lo && !s_hi) ok = false;
            }
            if (ok) adm.push_back(code);
        }
        fprintf(stderr, "N %lld %zu %zu\n", id, adm.size(), ulo.size());
        if ((long long)adm.size() != expectedN) { fprintf(stderr, "parent %lld: admissible %zu != census %lld\n", id, adm.size(), expectedN); exit(9); }
        std::vector<uint32_t> todo;
        if (!exhaustive) {
            for (long long it = 0; it < quota && !adm.empty(); it++) todo.push_back(adm[rnd() % adm.size()]);
        } else {
            // orbits of Aut(P) on admissible projective parameters: a -> normalized S(T x(a))
            std::unordered_map<uint32_t, int> pos;
            pos.reserve(adm.size() * 2);
            for (size_t i = 0; i < adm.size(); i++) pos[adm[i]] = (int)i;
            std::vector<int> uf(adm.size());
            for (size_t i = 0; i < uf.size(); i++) uf[i] = (int)i;
            std::function<int(int)> fnd = [&](int x) { while (uf[x] != x) x = uf[x] = uf[uf[x]]; return x; };
            for (size_t i = 0; i < adm.size(); i++) {
                uint32_t code = adm[i];
                for (auto &T : gens) {
                    uint32_t syn = 0;
                    for (int r = 0; r < m; r++) {
                        u8 ar = (u8)(((code >> r) & 1) | (((code >> (11 + r)) & 1) << 1));
                        if (!ar) continue;
                        int j = piv[r];
                        u8 val = MUL[T.u[j]][CONJ[ar]];
                        syn ^= contrib[T.perm[j] * 4 + val];
                    }
                    uint32_t lo = syn & 0x7FF, hi = syn >> 11;
                    int f = __builtin_ctz(lo | hi);
                    u8 lead = (u8)(((lo >> f) & 1) | (((hi >> f) & 1) << 1));
                    uint32_t nl, nh;
                    gf4_scale(lo, hi, INV[lead], nl, nh);
                    uint32_t img = nl | (nh << 11);
                    auto it2 = pos.find(img);
                    if (it2 == pos.end()) { fprintf(stderr, "parent %lld: image parameter not admissible\n", id); exit(9); }
                    int x = fnd((int)i), y = fnd(it2->second);
                    if (x != y) uf[x] = y;
                }
            }
            long long orbits = 0;
            for (size_t i = 0; i < adm.size(); i++) if (fnd((int)i) == (int)i) { todo.push_back(adm[i]); orbits++; }
            fprintf(stderr, "O %lld %lld\n", id, orbits);
        }
        std::vector<u8> C(kc * nc);
        for (uint32_t code : todo) {
            u8 a[11];
            int wa = 0;
            for (int i = 0; i < m; i++) { a[i] = (u8)(((code >> i) & 1) | (((code >> (11 + i)) & 1) << 1)); wa += a[i] != 0; }
            std::fill(C.begin(), C.end(), 0);
            for (int i = 0; i < m; i++) {
                memcpy(&C[i * nc], &G[i * n], n);
                C[i * nc + 22] = a[i];
                C[i * nc + 23] = a[i];
                C[m * nc + piv[i]] = CONJ[a[i]];      // x[p_i] = conj(a_i)
            }
            if (wa & 1) { C[m * nc + 22] = 0; C[m * nc + 23] = 1; }
            else { C[m * nc + 22] = 2; C[m * nc + 23] = 3; }
            Canon cf = canonical_form(C, kc, nc, 8);
            if (cf.dmin != 8) { fprintf(stderr, "parent %lld: child distance %d\n", id, cf.dmin); exit(9); }
            unsigned char rec[16 + 4 + 1 + 72];
            for (int i = 0; i < 16; i++) rec[i] = (unsigned char)std::stoi(cf.key.substr(2 * i, 2), nullptr, 16);
            uint32_t au = (uint32_t)std::stoul(cf.aut);
            memcpy(rec + 16, &au, 4);
            rec[20] = (unsigned char)cf.dmin;
            memset(rec + 21, 0, 72);
            for (int e = 0; e < kc * nc; e++) rec[21 + e / 4] |= (unsigned char)(C[e] << (2 * (e % 4)));
            if (write(1, rec, sizeof rec) != (ssize_t)sizeof rec) exit(0);
        }
    }
    fclose(fi);
}

// Random children with d >= d0 of parents read from a class file (records key[16] aut(u32) d(u8) G[k*n]); a
// parent is a uniform record with d >= d0 - 2 accepted with probability (q+1)/|Aut| (uniform among literal
// parents), then `heads` uniform heads are tested exactly; children with d >= d0 are canonicalized and
// streamed as records key[16] aut(u32) d(u8) G[(k+1)*(n+2)].
static void run_random_file(const char *classes, int n, int m, int d0, long long heads, long long picks, unsigned long long seed) {
    FILE *f = fopen(classes, "rb");
    if (!f) { fprintf(stderr, "io\n"); exit(2); }
    fseeko(f, 0, SEEK_END);
    const long long R = 21 + (long long)m * n;
    const long long cnt = ftello(f) / R;
    unsigned long long st = seed + 0x632BE59BD9B4E019ULL;
    st = (st ^ (st >> 30)) * 0xBF58476D1CE4E5B9ULL;
    st = (st ^ (st >> 27)) * 0x94D049BB133111EBULL;
    st ^= st >> 31;
    auto rnd = [&]() {
        st += 0x9E3779B97F4A7C15ULL;
        unsigned long long z = st;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    };
    std::vector<std::vector<u8>> vsol(Q);
    for (int v = 0; v < Q; v++) vsol[TR[v]].push_back((u8)v);
    const int nc = n + 2, kc = m + 1;
    std::vector<unsigned char> rec(R);
    long long tested = 0, hits = 0;
    for (long long pk = 0; pk < picks; pk++) {
        long long idx;
        while (true) {
            idx = (long long)(rnd() % (unsigned long long)cnt);
            fseeko(f, idx * R, SEEK_SET);
            if (fread(rec.data(), 1, R, f) != (size_t)R) { fprintf(stderr, "read\n"); exit(2); }
            uint32_t au;
            memcpy(&au, rec.data() + 16, 4);
            if (rec[20] < d0 - 2) continue;
            if ((long double)(rnd() >> 11) / 9007199254740992.0L * au >= (long double)(QB + 1)) continue;
            break;
        }
        std::vector<u8> G(rec.begin() + 21, rec.end());
        std::vector<std::vector<u8>> E, lows;
        complement_basis(G, m, n, E);
        for (int w = std::max(1, d0 - 2); w <= d0 - 1; w++) {
            auto ws = words_of_weight(G, m, n, w, true);
            lows.insert(lows.end(), ws.begin(), ws.end());
        }
        std::vector<ZInfo> z;
        for_subsets(n, n - (d0 - 2), [&](const std::vector<int> &Z) { z.push_back(make_zinfo(G, m, n, Z)); });
        std::vector<u8> e(n), delta(n);
        for (long long it = 0; it < heads; it++) {
            bool nz = false;
            while (!nz) {
                std::fill(e.begin(), e.end(), 0);
                for (int i = 0; i < m; i++) {
                    u8 b = (u8)(rnd() % Q);
                    if (b) { nz = true; for (int j = 0; j < n; j++) e[j] = ADD[e[j]][MUL[b][E[i][j]]]; }
                }
            }
            u8 ee = herm(e.data(), e.data(), n);
            const std::vector<u8> &vs = vsol[SUB[NEG[1]][ee]];
            u8 v = vs[rnd() % vs.size()];
            int gi = -1; u8 ge = 0;
            for (int i = 0; i < m; i++) { ge = herm(&G[i * n], e.data(), n); if (ge) { gi = i; break; } }
            u8 coef = MUL[v][INV[ge]];
            for (int j = 0; j < n; j++) delta[j] = ADD[e[j]][MUL[coef][G[gi * n + j]]];
            tested++;
            if (!child_ok(G, m, n, delta, d0, lows, z)) continue;
            hits++;
            std::vector<u8> C = child_generator(G, m, n, delta);
            Canon cf = canonical_form(C, kc, nc, d0);
            if (cf.dmin < d0) { fprintf(stderr, "child distance %d below %d\n", cf.dmin, d0); exit(9); }
            std::vector<unsigned char> out(21 + kc * nc);
            for (int i = 0; i < 16; i++) out[i] = (unsigned char)std::stoi(cf.key.substr(2 * i, 2), nullptr, 16);
            uint32_t au2 = (uint32_t)std::stoul(cf.aut);
            memcpy(out.data() + 16, &au2, 4);
            out[20] = (unsigned char)cf.dmin;
            memcpy(out.data() + 21, C.data(), kc * nc);
            if (write(1, out.data(), out.size()) != (ssize_t)out.size()) exit(0);
        }
        if ((pk + 1) % 100 == 0) { fprintf(stderr, "picks %lld tested %lld hits %lld\n", pk + 1, tested, hits); fflush(stderr); }
    }
    fclose(f);
}

// Check records key[16] aut(u32) d(u8) G[12x24 packed 2 bits] of the H24 run (records idx % nshards == shard):
// rank 12, Hermitian self-orthogonality, no word of weight < 8, and A8 = number of weight-8 words.  Writes
// "idx A8" lines for words with A8 >= the given threshold (--d0) and prints an A8 histogram.
static void run_h24stats(const char *inpath, int shard, int nshards, int a8min) {
    if (Q != 4) { fprintf(stderr, "needs --q 2\n"); exit(2); }
    FILE *fi = fopen(inpath, "rb");
    const int n = 24, k = 12;
    unsigned char rec[93];
    std::map<long long, long long> hist;
    long long idx = 0, done = 0;
    std::vector<u8> G(k * n);
    while (fread(rec, 1, 93, fi) == 93) {
        long long my = idx++;
        if (my % nshards != shard) continue;
        for (int e = 0; e < k * n; e++) G[e] = (rec[21 + e / 4] >> (2 * (e % 4))) & 3;
        if (rank_of(G, k, n) != k) { fprintf(stderr, "record %lld: rank\n", my); exit(9); }
        for (int i = 0; i < k; i++)
            for (int j = 0; j < k; j++)
                if (herm(&G[i * n], &G[j * n], n)) { fprintf(stderr, "record %lld: not self-orthogonal\n", my); exit(9); }
        std::vector<std::vector<u8>> byw;
        if (!gf4_low_words(G, k, n, 8, byw)) { fprintf(stderr, "record %lld: information sets\n", my); exit(9); }
        for (int w = 1; w < 8; w++) if (!byw[w].empty()) { fprintf(stderr, "record %lld: word of weight %d\n", my, w); exit(9); }
        long long a8 = (long long)(byw[8].size() / n) * 3;
        if (a8 == 0 || rec[20] != 8) { fprintf(stderr, "record %lld: distance\n", my); exit(9); }
        hist[a8]++;
        if (a8 >= a8min) {
            uint32_t au;
            memcpy(&au, rec + 16, 4);
            printf("A %lld %lld %u\n", my, a8, au);
        }
        done++;
    }
    for (auto &kv : hist) printf("H %lld %lld\n", kv.first, kv.second);
    printf("D %lld\n", done);
    fclose(fi);
}

static void run_canon(const char *inpath, const char *outpath) {
    FILE *fi = fopen(inpath, "r");
    FILE *fo = fopen(outpath, "w");
    int n, k;
    while (fscanf(fi, "%d %d", &n, &k) == 2) {
        std::vector<u8> G(k * n);
        for (auto &x : G) { int v; if (fscanf(fi, "%d", &v) != 1) exit(2); x = (u8)v; }
        Canon cf = canonical_form(G, k, n);
        for (auto &g : cf.gens)
            if (!check_mono(G, k, n, g)) { fprintf(stderr, "invalid automorphism\n"); exit(11); }
        write_class(fo, cf.key, n, k, cf.aut, min_distance(G, k, n), G, cf.gens, 1);
    }
    fclose(fo);
    fclose(fi);
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "mode?\n"); return 2; }
    std::string mode = argv[1];
    int q = 4, d0 = 0, shard = 0, nshards = 1, cu_dmin = 0;
    long long samples = 0;
    int rn = 12, rk = 6;
    unsigned long long seed = 1;
    const char *in = nullptr, *out = nullptr;
    for (int a = 2; a < argc; a++) {
        if (!strcmp(argv[a], "--q")) q = atoi(argv[++a]);
        else if (!strcmp(argv[a], "--in")) in = argv[++a];
        else if (!strcmp(argv[a], "--out")) out = argv[++a];
        else if (!strcmp(argv[a], "--d0")) d0 = atoi(argv[++a]);
        else if (!strcmp(argv[a], "--shard")) shard = atoi(argv[++a]);
        else if (!strcmp(argv[a], "--nshards")) nshards = atoi(argv[++a]);
        else if (!strcmp(argv[a], "--cu-dmin")) cu_dmin = atoi(argv[++a]);
        else if (!strcmp(argv[a], "--samples")) samples = atoll(argv[++a]);
        else if (!strcmp(argv[a], "--seed")) seed = strtoull(argv[++a], nullptr, 10);
        else if (!strcmp(argv[a], "--fastkey")) g_fastkey = true;
        else if (!strcmp(argv[a], "--lift-min-aut")) g_lift_minaut = atoll(argv[++a]);
        else if (!strcmp(argv[a], "--lift-full-below")) g_lift_full_below = atoll(argv[++a]);
        else if (!strcmp(argv[a], "--lift-prime")) g_lift_prime = atoi(argv[++a]);
        else if (!strcmp(argv[a], "--n")) rn = atoi(argv[++a]);
        else if (!strcmp(argv[a], "--k")) rk = atoi(argv[++a]);
        else { fprintf(stderr, "unknown arg %s\n", argv[a]); return 2; }
    }
    field_init(q);
    if (mode == "step") run_step(in, d0, shard, nshards, out, false);
    else if (mode == "final") run_step(in, d0, shard, nshards, out, true);
    else if (mode == "canon") run_canon(in, out);
    else if (mode == "ucodes") run_ucodes_step(in, out, shard, nshards, 0, 0);
    else if (mode == "umds") run_ucodes_step(in, out, shard, nshards, d0, cu_dmin);
    else if (mode == "cu") run_cu(in, out);
    else if (mode == "random") run_random(in, samples, seed);
    else if (mode == "canontest") run_canontest(in);
    else if (mode == "rekey") run_rekey(in, out, rn, rk, shard, nshards);
    else if (mode == "fasttest") run_fasttest(in, (int)(samples ? samples : 3), seed);
    else if (mode == "lift") run_lift(in, samples ? samples : 2000000);
    else if (mode == "liftrand") run_liftrand(in, samples, seed);
    else if (mode == "rate") run_rate(in, d0, samples, seed);
    else if (mode == "h24") run_h24(in, seed);
    else if (mode == "h24exh") run_h24(in, seed, true);
    else if (mode == "h24stats") run_h24stats(in, shard, nshards, d0);
    else if (mode == "randomfile") run_random_file(in, rn, rk, d0, samples ? samples : 2000, 1000000000000LL, seed);
    else if (mode == "seed2") {
        // the length-2 Hermitian self-dual code span(1, c), c c^q = -1
        FILE *fo = fopen(out, "w");
        std::vector<u8> G = {1, CPAIR};
        Canon cf = canonical_form(G, 1, 2);
        write_class(fo, cf.key, 2, 1, cf.aut, min_distance(G, 1, 2), G, cf.gens, 1);
        fclose(fo);
    }
    else { fprintf(stderr, "unknown mode\n"); return 2; }
    return 0;
}
