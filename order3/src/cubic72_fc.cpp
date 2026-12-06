// Order-three branch of the extremal [72,36,16] problem: exact placement search with forward checking.
//
// Setting (Bouyuklieva; Feulner-Nebe; Borello-Dalla Volta-Nebe).  An automorphism s of order three of an
// extremal Type II [72,36,16] code C has 24 cycles and no fixed point; C = F (+) E, where F is the extended
// Golay code G on the cycles tensored with 111, and E corresponds to a Hermitian self-dual [24,12,>=8] code D
// over GF(4).  For g in G with support S and x in D with support T the codeword of C has binary weight
//
//     3|S| + 2|T| - 4|S cap T|.
//
// As all weights of D are even, d(C) >= 16 holds iff, for the bijection pi between the cycles labelled by D and
// the points of G,
//
//   (a) for every weight-8 support T of D, no octad meets pi(T) in 7 or 8 points,
//   (b) for every weight-10 support T, pi(T) contains no octad,
//   (c) for every weight-12 support T, pi(T) is not a dodecad.
//
// Rotating one cycle multiplies one coordinate of D by w, so only supports matter, and D may be replaced by any
// monomially equivalent code (or its conjugate).  M24 is 5-transitive: pi is normalised on five coordinates of a
// weight-8 support, and the stabiliser of those five points has two orbits on the remaining points.
//
// Search: dynamic smallest-domain-first ordering; each weight-8 and weight-10 support is one constraint with
// forward checking when one or two of its coordinates are open; (c) is checked at the leaves.
//
// Modes:  run      exact search (optionally one part of a split at a given level)
//         knuth    estimate the tree size by random probes
// Input: --classes FILE --index I (93-byte records key[16] aut u32 d u8 G[12x24] 2 bits per entry),
//        or --matrix FILE (12 lines of 24 digits 0..3, 2 = w, 3 = w^2).

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <string>
#include <random>
#include <unordered_set>
#include <chrono>

typedef uint32_t u32;
typedef uint64_t u64;

// ---------------- Golay code ----------------
static u32 binom_[25][6];
static std::vector<u32> oct_by_rank;   // C(24,5) entries: octad through the 5-set of that colex rank
static std::vector<u64> dodbit;        // 2^24-bit bitmap of dodecads
static std::vector<u32> octads;
static std::vector<u64> in6bit, in7bit;   // 2^24-bit bitmaps: 6-sets and 7-sets contained in an octad
static inline bool tb(const std::vector<u64>& b, u32 m) { return (b[m >> 6] >> (m & 63)) & 1; }

static inline u32 rank5(u32 m) {
    u32 r = 0;
    for (int i = 1; i <= 5; i++) { int b = __builtin_ctz(m); r += binom_[b][i]; m &= m - 1; }
    return r;
}
static inline u32 low5(u32 m) {
    u32 r = 0;
    for (int i = 0; i < 5; i++) { u32 b = m & (0u - m); r |= b; m ^= b; }
    return r;
}
static inline u32 octad_through(u32 m) { return oct_by_rank[rank5(m)]; }  // m has >= 5 points (lowest 5 used)
static inline bool in_octad(u32 m) { u32 O = octad_through(m); return (O & m) == m; }

static void build_golay() {
    for (int n = 0; n <= 24; n++) for (int k = 0; k <= 5; k++)
        binom_[n][k] = (k == 0) ? 1 : (n == 0 ? 0 : binom_[n - 1][k - 1] + binom_[n - 1][k]);
    u32 g = (1u << 0) | (1u << 2) | (1u << 4) | (1u << 5) | (1u << 6) | (1u << 10) | (1u << 11);
    u32 rows[12];
    for (int i = 0; i < 12; i++) { u32 r = g << i; if (__builtin_popcount(r) & 1) r |= 1u << 23; rows[i] = r; }
    dodbit.assign((1u << 24) / 64, 0);
    oct_by_rank.assign(binom_[24][5], 0);
    int n8 = 0, n12 = 0;
    for (u32 c = 0; c < 4096; c++) {
        u32 w = 0;
        for (int i = 0; i < 12; i++) if (c >> i & 1) w ^= rows[i];
        int p = __builtin_popcount(w);
        if (p == 8) { octads.push_back(w); n8++; }
        if (p == 12) { dodbit[w >> 6] |= 1ull << (w & 63); n12++; }
        if (p != 0 && p != 8 && p != 12 && p != 16 && p != 24) { fprintf(stderr, "bad Golay weight\n"); exit(1); }
    }
    if (n8 != 759 || n12 != 2576) { fprintf(stderr, "Golay counts\n"); exit(1); }
    for (u32 o : octads) {
        int pts[8], t = 0;
        for (int i = 0; i < 24; i++) if (o >> i & 1) pts[t++] = i;
        for (int s = 0; s < 256; s++) if (__builtin_popcount(s) == 5) {
            u32 m = 0; for (int j = 0; j < 8; j++) if (s >> j & 1) m |= 1u << pts[j];
            u32 r = rank5(m);
            if (oct_by_rank[r]) { fprintf(stderr, "not a Steiner system\n"); exit(1); }
            oct_by_rank[r] = o;
        }
    }
    for (u32 r = 0; r < binom_[24][5]; r++) if (!oct_by_rank[r]) { fprintf(stderr, "5-set without octad\n"); exit(1); }
    in6bit.assign((1u << 24) / 64, 0); in7bit.assign((1u << 24) / 64, 0);
    for (u32 o : octads) for (u32 a = o; a; a &= a - 1) {
        u32 m7 = o & ~(a & (0u - a)); in7bit[m7 >> 6] |= 1ull << (m7 & 63);
        for (u32 b = a & (a - 1); b; b &= b - 1) { u32 m6 = m7 & ~(b & (0u - b)); in6bit[m6 >> 6] |= 1ull << (m6 & 63); }
    }
}

// ---------------- the quaternary code ----------------
struct Supports { std::vector<u32> w8, w10, w12; long A[25]; };

static Supports supports_of(const uint8_t* G) {
    u32 lo[12][3], hi[12][3];
    for (int i = 0; i < 12; i++) {
        u32 l = 0, h = 0;
        for (int c = 0; c < 24; c++) { int v = G[i * 24 + c]; if (v & 1) l |= 1u << c; if (v & 2) h |= 1u << c; }
        lo[i][0] = l; hi[i][0] = h;          // 1
        lo[i][1] = h; hi[i][1] = l ^ h;      // w (l + h w) = h + (l + h) w
        lo[i][2] = l ^ h; hi[i][2] = l;      // w^2 (l + h w) = (l + h) + l w
    }
    Supports S; memset(S.A, 0, sizeof S.A); S.A[0] = 1;
    std::unordered_set<u32> s8, s10, s12;
    int digit[12] = {0}, dir[12];
    for (int i = 0; i < 12; i++) dir[i] = 1;
    u32 L = 0, H = 0;
    for (u64 t = 1; t < (1ull << 24); t++) {          // reflected 4-ary Gray code over the 4^12 codewords
        u64 x = t; int i = 0; while ((x & 3) == 0) { x >>= 2; i++; }
        int od = digit[i], nd = od + dir[i];
        if (nd == 4 || nd == -1) { dir[i] = -dir[i]; nd = od + dir[i]; }
        if (od) { L ^= lo[i][od - 1]; H ^= hi[i][od - 1]; }
        if (nd) { L ^= lo[i][nd - 1]; H ^= hi[i][nd - 1]; }
        digit[i] = nd;
        u32 sup = L | H; int w = __builtin_popcount(sup);
        S.A[w]++;
        if (w == 8) s8.insert(sup); else if (w == 10) s10.insert(sup); else if (w == 12) s12.insert(sup);
    }
    S.w8.assign(s8.begin(), s8.end()); S.w10.assign(s10.begin(), s10.end()); S.w12.assign(s12.begin(), s12.end());
    std::sort(S.w8.begin(), S.w8.end()); std::sort(S.w10.begin(), S.w10.end()); std::sort(S.w12.begin(), S.w12.end());
    return S;
}

// ---------------- search ----------------
static std::vector<u32> L8[24], L10[24], W12;
static int img[24];
static u64 nodes = 0, leaves = 0, solutions = 0, node_limit = 0;
static bool aborted = false;
static FILE* solout = nullptr;
// split
static int split_level = -1, part = 0, of = 1;
static u64 split_counter = 0;
// probes
static std::mt19937_64* rng = nullptr;
static double level_sum[25];

static bool leaf_ok() {
    for (u32 T : W12) {
        u32 m = 0; for (u32 t = T; t; t &= t - 1) m |= 1u << img[__builtin_ctz(t)];
        if ((dodbit[m >> 6] >> (m & 63)) & 1) return false;
    }
    return true;
}

static inline u32 image_of(u32 M) { u32 m = 0; for (u32 t = M; t; t &= t - 1) m |= 1u << img[__builtin_ctz(t)]; return m; }

struct Trig { u32 im; int k; int u, v; };   // image of the placed part, placed count before, open coordinates

// apply the placement of coordinate bc at point p to the domains nd[]; false on a contradiction
static inline bool propagate(const Trig* t8, int n8, const Trig* t10, int n10, int p, u32* nd) {
    u32 bp = 1u << p;
    for (int i = 0; i < n8; i++) {
        const Trig& T = t8[i];
        u32 m = T.im | bp;
        if (T.k == 5) {                                  // six placed, two open
            u32 O = octad_through(m);
            if ((O & m) == m) { nd[T.u] &= ~O; nd[T.v] &= ~O; }
        } else {                                         // seven placed, one open
            if (in_octad(m)) return false;
            for (u32 s = T.im; s; s &= s - 1) {          // six-subsets containing p
                u32 m6 = m & ~(s & (0u - s));
                u32 O = octad_through(m6);
                if ((O & m6) == m6) nd[T.u] &= ~O;
            }
        }
    }
    for (int i = 0; i < n10; i++) {
        const Trig& T = t10[i];
        u32 m = T.im | bp;
        if (T.k == 7) {                                  // eight placed, two open
            if (octad_through(m) == m) return false;
            for (u32 s = m; s; s &= s - 1) {
                u32 m7 = m & ~(s & (0u - s));
                u32 O = octad_through(m7);
                if ((O & m7) == m7) { u32 q = O & ~m7; nd[T.u] &= ~q; nd[T.v] &= ~q; }
            }
        } else {                                         // nine placed, one open: seven-subsets containing p
            for (u32 a = T.im; a; a &= a - 1) for (u32 b = a & (a - 1); b; b &= b - 1) {
                u32 m7 = m & ~(a & (0u - a)) & ~(b & (0u - b));
                u32 O = octad_through(m7);
                if ((O & m7) == m7) nd[T.u] &= ~(O & ~m7);
            }
        }
    }
    return true;
}

// The same propagation with everything that does not depend on the candidate point p computed once per node:
// each trigger becomes "fail if p in C" (fail mask), "forbid F for u (and v) if p in C" (kind 1), or "forbid C
// minus p if p in C" (kind 2); candidate-independent forbids go into the base domains.
struct Rule { u32 C, F; int u, v, kind; };
static bool tiebreak = false;
static double W8T[9] = {0, 0, 0, 0, 0.002, 0.01, 0.05, 0.2, 0}, W10T[11] = {0, 0, 0, 0, 0, 0, 0.0005, 0.002, 0.01, 0.04, 0};
static bool legacy = false;

static inline u32 octad_containing(u32 m) {
    int k = __builtin_popcount(m);
    if (k == 6 && !tb(in6bit, m)) return 0;
    if (k == 7 && !tb(in7bit, m)) return 0;
    u32 O = octad_through(m); return (O & m) == m ? O : 0;
}

static void build_rules(const Trig* t8, int n8, const Trig* t10, int n10, Rule* R, int& nr, u32& failmask, u32* base) {
    nr = 0; failmask = 0;
    for (int i = 0; i < n8; i++) {
        const Trig& T = t8[i];
        if (T.k == 5) { u32 O = octad_through(T.im); R[nr++] = {O, O, T.u, T.v, 1}; }
        else {
            u32 O6 = octad_containing(T.im); failmask |= O6;
            for (u32 s = T.im; s; s &= s - 1) { u32 O = octad_through(T.im & ~(s & (0u - s))); R[nr++] = {O, O, T.u, -1, 1}; }
        }
    }
    for (int i = 0; i < n10; i++) {
        const Trig& T = t10[i];
        if (T.k == 7) {
            u32 O7 = octad_containing(T.im);
            if (O7) { u32 q = O7 & ~T.im; failmask |= q; base[T.u] &= ~q; base[T.v] &= ~q; }
            for (u32 s = T.im; s; s &= s - 1) {
                u32 Q = T.im & ~(s & (0u - s)); u32 O = octad_containing(Q);
                if (O) R[nr++] = {O & ~Q, 0, T.u, T.v, 2};
            }
        } else {
            for (u32 a = T.im; a; a &= a - 1) for (u32 b = a & (a - 1); b; b &= b - 1) {
                u32 Q = T.im & ~(a & (0u - a)) & ~(b & (0u - b)); u32 O = octad_containing(Q);
                if (O) R[nr++] = {O & ~Q, 0, T.u, -1, 2};
            }
        }
    }
}

static inline void apply_rules(const Rule* R, int nr, int p, u32* nd) {
    u32 bp = 1u << p;
    for (int i = 0; i < nr; i++) {
        const Rule& r = R[i];
        if (!(r.C & bp)) continue;
        u32 F = r.kind == 1 ? r.F : (r.C & ~bp);
        nd[r.u] &= ~F; if (r.v >= 0) nd[r.v] &= ~F;
    }
}

static void dfs(int level, u32 placed, u32 used, const u32* dom, double weight) {
    if (aborted) return;
    if (level == 24) {
        leaves++;
        if (leaf_ok()) {
            solutions++;
            if (solout) { for (int c = 0; c < 24; c++) fprintf(solout, "%d ", img[c]); fprintf(solout, "\n"); fflush(solout); }
        }
        return;
    }
    if (level == split_level && !rng) {
        u64 j = split_counter++;
        if ((int)(j % of) != part) return;
    }
    int bc = -1, bs = 99;
    for (int c = 0; c < 24; c++) if (!(placed >> c & 1)) {
        int s = __builtin_popcount(dom[c] & ~used);
        if (s < bs) { bs = s; bc = c; }
    }
    if (bs == 0) return;
    if (tiebreak) {
        // among the open coordinates with the smallest domain prefer the one in the most nearly completed supports
        double best = -1;
        for (int c = 0; c < 24; c++) if (!(placed >> c & 1) && __builtin_popcount(dom[c] & ~used) == bs) {
            double sc = 0;
            for (u32 M : L8[c]) sc += W8T[__builtin_popcount(M & placed)];
            for (u32 M : L10[c]) sc += W10T[__builtin_popcount(M & placed)];
            if (sc > best) { best = sc; bc = c; }
        }
    }
    static Trig T8buf[25][4096], T10buf[25][8192];
    Trig* t8 = T8buf[level]; Trig* t10 = T10buf[level]; int n8 = 0, n10 = 0;
    for (u32 M : L8[bc]) {
        u32 pm = M & placed; int k = __builtin_popcount(pm);
        if (k == 5 || k == 6) {
            if (n8 >= 4096) { fprintf(stderr, "trigger buffer\n"); exit(3); }
            Trig& T = t8[n8++]; T.im = image_of(pm); T.k = k;
            u32 op = M & ~placed & ~(1u << bc);
            T.u = __builtin_ctz(op); op &= op - 1; T.v = op ? __builtin_ctz(op) : -1;
        }
    }
    for (u32 M : L10[bc]) {
        u32 pm = M & placed; int k = __builtin_popcount(pm);
        if (k == 7 || k == 8) {
            if (n10 >= 8192) { fprintf(stderr, "trigger buffer\n"); exit(3); }
            Trig& T = t10[n10++]; T.im = image_of(pm); T.k = k;
            u32 op = M & ~placed & ~(1u << bc);
            T.u = __builtin_ctz(op); op &= op - 1; T.v = op ? __builtin_ctz(op) : -1;
        }
    }
    u32 cand = dom[bc] & ~used;
    u32 np = placed | (1u << bc);
    static Rule RB[25][4096 * 8 + 8192 * 28];
    Rule* rules = RB[level]; int nr = 0; u32 failmask = 0; u32 base[24]; memcpy(base, dom, sizeof base);
    if (!legacy) build_rules(t8, n8, t10, n10, rules, nr, failmask, base);
    auto child = [&](int p, u32* nd) -> bool {
        if (legacy) { memcpy(nd, dom, 24 * sizeof(u32)); return propagate(t8, n8, t10, n10, p, nd); }
        if (failmask >> p & 1) return false;
        memcpy(nd, base, 24 * sizeof(u32)); apply_rules(rules, nr, p, nd); return true;
    };
    if (rng) {
        int ok[24], nok = 0; u32 nds[24][24];
        for (u32 t = cand; t; t &= t - 1) {
            int p = __builtin_ctz(t);
            u32* nd = nds[nok];
            img[bc] = p;
            bool good = child(p, nd);
            u32 nu = used | (1u << p);
            for (int c = 0; c < 24 && good; c++) if (!(np >> c & 1) && !(nd[c] & ~nu)) good = false;
            if (good) ok[nok++] = p;
        }
        img[bc] = -1;
        if (!nok) return;
        double w = weight * nok;
        level_sum[level + 1] += w;
        int pick = (*rng)() % nok;
        u32 nd[24];
        img[bc] = ok[pick];
        child(ok[pick], nd);
        dfs(level + 1, np, used | (1u << ok[pick]), nd, w);
        img[bc] = -1;
        return;
    }
    for (u32 t = cand; t; t &= t - 1) {
        int p = __builtin_ctz(t);
        if (node_limit && ++nodes > node_limit) { aborted = true; break; }
        if (!node_limit) nodes++;
        u32 nd[24];
        img[bc] = p;
        if (!child(p, nd)) continue;
        u32 nu = used | (1u << p);
        bool good = true;
        for (int c = 0; c < 24; c++) if (!(np >> c & 1) && !(nd[c] & ~nu)) { good = false; break; }
        if (good) dfs(level + 1, np, nu, nd, 0);
        if (aborted) break;
    }
    img[bc] = -1;
}

static bool read_record(const char* path, long idx, uint8_t* G, u32* aut) {
    FILE* f = fopen(path, "rb"); if (!f) return false;
    uint8_t r[93];
    bool ok = !fseeko(f, (off_t)idx * 93, SEEK_SET) && fread(r, 1, 93, f) == 93;
    fclose(f);
    if (!ok) return false;
    memcpy(aut, r + 16, 4);
    for (int i = 0; i < 288; i++) G[i] = (r[21 + i / 4] >> (2 * (i % 4))) & 3;
    return true;
}

static bool read_matrix(const char* path, uint8_t* G) {
    FILE* f = fopen(path, "r"); if (!f) return false;
    int n = 0, ch;
    while (n < 288 && (ch = fgetc(f)) != EOF) if (ch >= '0' && ch <= '3') G[n++] = ch - '0';
    fclose(f);
    return n == 288;
}

int main(int argc, char** argv) {
    std::string mode = argc > 1 ? argv[1] : "";
    const char* path = nullptr; const char* mpath = nullptr; const char* spath = nullptr; long idx = -1; int probes = 1000; u64 seed = 1;
    bool use10 = true, use12 = true, norep = false; int rootsel = 0;
    for (int i = 2; i < argc; i++) {
        std::string a = argv[i];
        if (a == "--classes") path = argv[++i];
        else if (a == "--matrix") mpath = argv[++i];
        else if (a == "--supports") spath = argv[++i];
        else if (a == "--index") idx = atol(argv[++i]);
        else if (a == "--limit") node_limit = strtoull(argv[++i], 0, 10);
        else if (a == "--probes") probes = atoi(argv[++i]);
        else if (a == "--seed") seed = strtoull(argv[++i], 0, 10);
        else if (a == "--split") { split_level = atoi(argv[++i]); part = atoi(argv[++i]); of = atoi(argv[++i]); }
        else if (a == "--solutions") solout = fopen(argv[++i], "w");
        else if (a == "--no10") use10 = false;
        else if (a == "--no12") use12 = false;
        else if (a == "--norep") norep = true;
        else if (a == "--legacy") legacy = true;
        else if (a == "--tie") tiebreak = true;
        else if (a == "--root") rootsel = atoi(argv[++i]);
    }
    build_golay();
    uint8_t G[288]; u32 aut = 0;
    Supports S;
    auto t0 = std::chrono::steady_clock::now();
    if (spath) {
        // test instances: lines "w mask" with w in {8,10,12}
        FILE* f = fopen(spath, "r"); if (!f) { fprintf(stderr, "cannot open %s\n", spath); return 2; }
        memset(S.A, 0, sizeof S.A); S.A[0] = 1;
        int w; unsigned m;
        while (fscanf(f, "%d %u", &w, &m) == 2) {
            if (__builtin_popcount(m) != w) { fprintf(stderr, "bad support line\n"); return 2; }
            if (w == 8) S.w8.push_back(m); else if (w == 10) S.w10.push_back(m); else if (w == 12) S.w12.push_back(m);
            S.A[w] += 3;
        }
        fclose(f);
    } else {
        bool ok = mpath ? read_matrix(mpath, G) : (path && idx >= 0 && read_record(path, idx, G, &aut));
        if (!ok) mode = "";
        else {
            S = supports_of(G);
            for (int w = 1; w < 8; w++) if (S.A[w]) { fprintf(stderr, "minimum distance below 8\n"); return 1; }
            for (int w = 1; w < 25; w += 2) if (S.A[w]) { fprintf(stderr, "odd weight: not Hermitian self-dual\n"); return 1; }
        }
    }
    if (mode != "run" && mode != "knuth") {
        fprintf(stderr, "usage: %s run|knuth (--classes F --index I | --matrix F | --supports F) [--split L part of] [--limit N] [--probes N]\n", argv[0]);
        return 2;
    }
    for (u32 T : S.w8) for (int c = 0; c < 24; c++) if (T >> c & 1) L8[c].push_back(T);
    if (use10) for (u32 T : S.w10) for (int c = 0; c < 24; c++) if (T >> c & 1) L10[c].push_back(T);
    if (use12) W12 = S.w12;
    printf("index %ld aut %u A8 %ld A10 %ld A12 %ld supports %zu %zu %zu\n", idx, aut, S.A[8], S.A[10], S.A[12],
           S.w8.size(), S.w10.size(), S.w12.size());
    // root: five coordinates of the first weight-8 support go to 0..4
    for (int c = 0; c < 24; c++) img[c] = -1;
    u32 T0 = S.w8[rootsel % S.w8.size()], placed = 0;
    int five[5], nf = 0;
    for (int c = 0; c < 24 && nf < 5; c++) if (T0 >> c & 1) { five[nf] = c; img[c] = nf; nf++; placed |= 1u << c; }
    u32 dom[24]; for (int c = 0; c < 24; c++) dom[c] = 0xffffff;
    // sixth coordinate: the open coordinate of T0 with the lowest index; two orbit representatives
    int sixth = -1; for (int c = 0; c < 24; c++) if ((T0 >> c & 1) && !(placed >> c & 1)) { sixth = c; break; }
    u32 O = octad_through(0x1f);
    u32 inO = O & ~0x1fu, outO = 0xffffffu & ~O;
    int reps[2] = {__builtin_ctz(inO), __builtin_ctz(outO)};
    u32 sixdom = norep ? (0xffffffu & ~0x1fu) : ((1u << reps[0]) | (1u << reps[1]));
    // the sixth placement uses the generic machinery: build its trigger lists by running dfs from a root whose
    // only candidates for 'sixth' are the two representatives
    u64 done_nodes = 0;
    if (mode == "knuth") {
        std::mt19937_64 R(seed); rng = &R;
        memset(level_sum, 0, sizeof level_sum);
        for (int t = 0; t < probes; t++) {
            int r = reps[R() % 2];
            u32 d2[24]; memcpy(d2, dom, sizeof d2);
            for (int c = 0; c < 24; c++) if (c != sixth && !(placed >> c & 1)) {}
            d2[sixth] = 1u << r;
            // force 'sixth' to be chosen next: its domain has size one
            level_sum[5] += 1;
            dfs(5, placed, 0x1f, d2, 2.0);
        }
        double tot = 0;
        for (int k = 5; k <= 24; k++) { double m = level_sum[k] / probes; printf("level %d mean %.4g\n", k, m); tot += m; }
        printf("estimated tree nodes %.4g\n", tot);
    } else {
        for (u32 x = sixdom; x; x &= x - 1) {
            u32 d2[24]; memcpy(d2, dom, sizeof d2);
            d2[sixth] = x & (0u - x);
            dfs(5, placed, 0x1f, d2, 0);
        }
        done_nodes = nodes;
        double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        printf("RESULT index %ld split %d part %d of %d nodes %llu leaves %llu solutions %llu aborted %d seconds %.1f\n",
               idx, split_level, part, of, (unsigned long long)done_nodes, (unsigned long long)leaves,
               (unsigned long long)solutions, (int)aborted, secs);
    }
    return 0;
}
