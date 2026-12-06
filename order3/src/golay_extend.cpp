// Order-three case of the [72,36,16] problem: search for the Golay code, not for the placement.
//
// Setting.  C = F (+) E with F = Golay code on the 24 cycles (tensored with 111) and E given by a Hermitian
// self-dual [24,12,8] code D over GF(4).  C is extremal iff, on the 24 coordinates of D, there is a Golay code G with
//   (a) no octad of G meets the support of a weight-8 word of D in 7 or 8 points,
//   (b) no octad of G lies inside the support of a weight-10 word of D,
//   (c) no dodecad of G is the support of a weight-12 word of D.
// The earlier engine (classification/cpp/cubic72_fc.cpp) places the coordinates of D on the points of a fixed
// Golay code, one coordinate at a time.  Here the coordinates stay fixed and G is built as a chain of subcodes
//   <1> = D_1 < D_2 < ... < D_12 = G,      D_{k+1} = D_k + <X>,
// where X is the octad of G through a 5-set F that no octad of D_k contains.  Since the octads of a Golay code form
// a Steiner system S(5,8,24), every Golay code above D_k has exactly one such X, so every Golay code is reached
// exactly once and no isomorph rejection is needed.  All words of the coset X + D_k are tested at once:
// weights must lie in {8,12,16}, and every word of weight 8 (and the complement of every word of weight 16)
// must be an 8-set that (a) and (b) allow.  The allowed 8-sets are a bit table over the 2^24 subsets.
// Condition (c) is tested only for complete codes.
//
// Choice of F.  F = Q + p for a 4-set Q and the least point p outside the union of the octads of D_k through Q.
// For k <= 4, Q = {0,1,2,3}: the first four steps build the sextet of this tetrad.  From k = 5 on, Q runs through
// the 4-sets with two points in each of two tetrads of that sextet.
//
// Fast path (default).  The first steps are done in closed form.  After the octad O1 through {0,..,4} is chosen, the
// 16 points outside O1 are renumbered 0..15 and all tests become lookups in bit tables over 16-bit masks:
//   gT  (4-sets W: T1+W and T2+W allowed),  g8 (8-sets inside the 16 points),
//   G0, G1 (4-sets W: the two octads A+B+W, A'+B'+W, resp. A+B'+W, A'+B+W allowed) for a pair A of T1 and B of T2.
// The sextet {T1,..,T6} is completed by three nested loops.  For a pair A, B the five octads through A+B are O1 and
// two pairs of octads in two cosets h, h' of the sextet code, living on complementary pairs of the columns T3..T6;
// h, h' and h+h' consist of 8 octads each; every admissible pair gives a subcode D_7, and the general step takes
// over from there.  Before that, four tetrads T1, T2, Ta, Tb of the sextet are tested as soon as they are known
// (function agtest): the three hexacode words on these four columns give three cosets of 8 octads each.
// --generic runs the general step from D_1 (reference implementation, same counts of complete codes).
//
// Input: --classes FILE --index I [--count N]   (93-byte records key[16] aut u32 d u8 G[12x24], 2 bits per entry)
//        --matrix FILE                           (12 lines of 24 digits 0..3, 2 = w, 3 = w^2)
// Options: --no10 (drop (b)), --plant SEED [--nplant M] (make M random Golay codes admissible; they must be found),
//          --shuffle SEED (random relabelling of the coordinates), --order (relabel so that the first tetrad lies
//          in as many weight-10 supports as possible), --levels (print nodes per level), --generic,
//          --part I --of N (only the first-level candidates with index = I mod N), --five a,b,c,d,e (for every
//          complete code passing (a),(b): which points lie in its octad through these five points),
//          --list FILE --from A --to B (class indices from a file of u32), --brief (one short line per class,
//          and a line HIT with the codes whenever a Golay code passes (a) and (b)).
// Output: one JSON line per class.

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <random>
#include <algorithm>
#include <chrono>

typedef uint32_t u32;
typedef uint64_t u64;
static const u32 ALL = 0xFFFFFF;

static u64* bad8;   // 2^24 bits: 8-sets that cannot be octads
static u64* bad12;  // 2^24 bits: supports of weight-12 words
static inline bool B8(u32 m) { return bad8[m >> 6] >> (m & 63) & 1; }
static inline bool B12(u32 m) { return bad12[m >> 6] >> (m & 63) & 1; }
static inline void set8(u32 m) { bad8[m >> 6] |= 1ull << (m & 63); }
static inline void clr8(u32 m) { bad8[m >> 6] &= ~(1ull << (m & 63)); }
static inline int pc(u32 x) { return __builtin_popcount(x); }

// ---------------- the quaternary code ----------------
static long A8w, A10w, A12w;
static bool use10 = true;
static std::vector<u32> sup10;   // supports of weight 10 (with repetitions), kept for --order

static bool build_tables(const uint8_t G[12][24], const int perm[24]) {
    memset(bad8, 0, (1u << 24) / 8);
    memset(bad12, 0, (1u << 24) / 8);
    sup10.clear();
    // F_2-generators: the rows and w times the rows, as two bit planes (value = lo + 2 hi, addition = XOR)
    u32 glo[24], ghi[24];
    for (int r = 0; r < 12; r++) {
        u32 lo = 0, hi = 0;
        for (int c = 0; c < 24; c++) { int v = G[r][c]; if (v & 1) lo |= 1u << perm[c]; if (v & 2) hi |= 1u << perm[c]; }
        glo[2 * r] = lo; ghi[2 * r] = hi;
        glo[2 * r + 1] = hi; ghi[2 * r + 1] = lo ^ hi;      // multiplication by w
    }
    static u32 lo1[4096], hi1[4096], lo2[4096], hi2[4096];
    lo1[0] = hi1[0] = lo2[0] = hi2[0] = 0;
    for (u32 m = 1; m < 4096; m++) {
        int b = __builtin_ctz(m); u32 r = m & (m - 1);
        lo1[m] = lo1[r] ^ glo[b]; hi1[m] = hi1[r] ^ ghi[b];
        lo2[m] = lo2[r] ^ glo[12 + b]; hi2[m] = hi2[r] ^ ghi[12 + b];
    }
    A8w = A10w = A12w = 0;
    for (u32 a = 0; a < 4096; a++) {
        u32 la = lo1[a], ha = hi1[a];
        for (u32 b = 0; b < 4096; b++) {
            u32 s = (la ^ lo2[b]) | (ha ^ hi2[b]);
            int w = pc(s);
            if (w >= 14 || w == 0) continue;
            if (w < 8 || (w & 1)) return false;                // not a [24,12,8] even code
            if (w == 8) {
                A8w++;
                set8(s);
                for (u32 x = s; x; x &= x - 1) { u32 xa = x & -x; for (u32 y = ALL & ~s; y; y &= y - 1) set8(s ^ xa ^ (y & -y)); }
            } else if (w == 10) {
                A10w++;
                if (use10) {
                    sup10.push_back(s);
                    for (u32 x = s; x; x &= x - 1) { u32 xa = x & -x; for (u32 y = x & (x - 1); y; y &= y - 1) set8(s ^ xa ^ (y & -y)); }
                }
            } else { A12w++; bad12[s >> 6] |= 1ull << (s & 63); }
        }
    }
    return true;
}

// ---------------- search ----------------
static u32 span[4096];       // half of D_k: 2^(k-1) words, the other half being the complements; span[0] = 0
static uint16_t syn[13][24]; // syn[k][p]: bit i-1 says whether p lies in the i-th generator (i = 1..k-1)
static u32 path[13];
static u32 tet[6];           // the sextet of {0,1,2,3}, known from k = 5 on
static u64 nodes[14], cands[14];
static u64 leaves_ab, solutions;
static u32 five = 0; static u64 six_in[24];
static u64 node_limit = 0; static bool aborted = false;
static std::vector<std::vector<u32>> found;      // codes passing (a), (b), (c)
static std::vector<std::vector<u32>> found_ab;   // codes passing (a), (b) (at most 1000 kept)
static u32 clsmask[2048]; static uint8_t clsidx[2048];

static inline u32 octads_through(u32 Q, int k) {   // union of the octads of D_k that contain Q
    u32 U = Q; int H = 1 << (k - 1);
    for (int i = 0; i < H; i++) {
        u32 v = span[i]; int w = pc(v);
        if (w == 8) { if (!(Q & ~v)) U |= v; }
        else if (w == 16) { if (!(Q & v)) U |= ALL & ~v; }
    }
    return U;
}

static u32 choose5(int k) {
    if (k <= 4) { u32 U = octads_through(0xF, k); return 0xF | ((ALL & ~U) & -(ALL & ~U)); }
    if (k == 5) {
        tet[0] = 0xF; u32 rest = ALL & ~0xFu;
        for (int i = 1; i <= 4; i++) { tet[i] = path[i] & ~0xFu; rest &= ~tet[i]; }
        tet[5] = rest;
    }
    // 4-sets with two points in each of two tetrads
    for (int i = 0; i < 6; i++) for (int j = i + 1; j < 6; j++) {
        int a[4], b[4], n = 0; for (u32 x = tet[i]; x; x &= x - 1) a[n++] = __builtin_ctz(x);
        n = 0; for (u32 x = tet[j]; x; x &= x - 1) b[n++] = __builtin_ctz(x);
        for (int a1 = 0; a1 < 4; a1++) for (int a2 = a1 + 1; a2 < 4; a2++)
            for (int b1 = 0; b1 < 4; b1++) for (int b2 = b1 + 1; b2 < 4; b2++) {
                u32 Q = 1u << a[a1] | 1u << a[a2] | 1u << b[b1] | 1u << b[b2];
                u32 U = octads_through(Q, k);
                if (U != ALL) return Q | ((ALL & ~U) & -(ALL & ~U));
            }
    }
    // fallback: any 4-set
    for (u32 Q = 0xF; Q < (1u << 24);) {
        u32 U = octads_through(Q, k);
        if (U != ALL) return Q | ((ALL & ~U) & -(ALL & ~U));
        u32 c = Q & -Q, r = Q + c; Q = (((r ^ Q) >> 2) / c) | r;
    }
    fprintf(stderr, "choose5: no free 5-set at k=%d\n", k); exit(2);
}

static void rec(int k) {
    nodes[k]++;
    if (node_limit) { u64 t = 0; for (int i = 1; i <= 12; i++) t += nodes[i]; if (t > node_limit) { aborted = true; return; } }
    if (k == 12) {
        leaves_ab++;
        if (found_ab.size() < 1000) found_ab.push_back(std::vector<u32>(path + 1, path + 12));
        if (five) for (int i = 0; i < 2048; i++) {
            u32 v = span[i]; int w = pc(v); u32 o = w == 8 ? v : w == 16 ? (ALL & ~v) : 0;
            if (o && !(five & ~o)) { for (u32 x = o; x; x &= x - 1) six_in[__builtin_ctz(x)]++; break; }
        }
        bool ok = true;
        for (int i = 0; i < 2048 && ok; i++) { u32 v = span[i]; if (pc(v) == 12 && (B12(v) || B12(ALL & ~v))) ok = false; }
        if (ok) { solutions++; found.push_back(std::vector<u32>(path + 1, path + 12)); }
        return;
    }
    u32 F = choose5(k);
    // candidates X = F + Y, |Y| = 3, orthogonal to the generators
    const uint16_t* sy = syn[k];
    uint16_t t = 0; for (u32 x = F; x; x &= x - 1) t ^= sy[__builtin_ctz(x)];
    uint16_t used[24]; int nc = 0;
    for (u32 x = ALL & ~F; x; x &= x - 1) {
        int p = __builtin_ctz(x); uint16_t s = sy[p];
        if (!clsmask[s]) { clsidx[s] = nc; used[nc++] = s; }
        clsmask[s] |= 1u << p;
    }
    u32 cl[969]; int ncl = 0;
    for (int i = 0; i < nc; i++) {
        u32 mi = clsmask[used[i]];
        for (int j = i; j < nc; j++) {
            uint16_t sl = t ^ used[i] ^ used[j];
            u32 ml = clsmask[sl];
            if (!ml) continue;
            int l = clsidx[sl];
            if (l < j) continue;
            u32 mj = clsmask[used[j]];
            if (i < j && j < l) {
                for (u32 a = mi; a; a &= a - 1) for (u32 b = mj; b; b &= b - 1) for (u32 c = ml; c; c &= c - 1)
                    cl[ncl++] = F | (a & -a) | (b & -b) | (c & -c);
            } else if (i == j && j < l) {
                for (u32 a = mi; a; a &= a - 1) for (u32 b = a & (a - 1); b; b &= b - 1) for (u32 c = ml; c; c &= c - 1)
                    cl[ncl++] = F | (a & -a) | (b & -b) | (c & -c);
            } else if (i < j && j == l) {
                for (u32 a = mi; a; a &= a - 1) for (u32 b = mj; b; b &= b - 1) for (u32 c = b & (b - 1); c; c &= c - 1)
                    cl[ncl++] = F | (a & -a) | (b & -b) | (c & -c);
            } else {
                for (u32 a = mi; a; a &= a - 1) for (u32 b = a & (a - 1); b; b &= b - 1) for (u32 c = b & (b - 1); c; c &= c - 1)
                    cl[ncl++] = F | (a & -a) | (b & -b) | (c & -c);
            }
        }
    }
    for (int i = 0; i < nc; i++) clsmask[used[i]] = 0;
    cands[k] += ncl;
    const int H = 1 << (k - 1);
    for (int ci = 0; ci < ncl; ci++) {
        u32 X = cl[ci];
        if (B8(X)) continue;
        bool ok = true;
        for (int i = 1; i < H; i++) {
            u32 v = X ^ span[i]; int w = pc(v);
            if (w == 8) { if (B8(v)) { ok = false; break; } }
            else if (w == 16) { if (B8(ALL & ~v)) { ok = false; break; } }
            else if (w != 12) { ok = false; break; }
            span[H + i] = v;
        }
        if (!ok) continue;
        span[H] = X; path[k] = X;
        for (int p = 0; p < 24; p++) syn[k + 1][p] = sy[p] | (uint16_t)((X >> p & 1) << (k - 1));
        rec(k + 1);
        if (aborted) return;
    }
}


// ---------------- fast path ----------------
// Bases: j = 3 i1 + i2 with A_j = {0, i1+1} in T1 and B_j = {t2[0], t2[i2+1]} in T2 (the three pair partitions of
// T1 and of T2).  G0[j][W]: A+B+W and A'+B'+W allowed; G1[j][W]: A+B'+W and A'+B+W allowed (W a 4-set outside O1).
static u64 gT[1024], g8[1024];
static u32 GW[65536];        // 4-set W -> bit j: G0[j][W], bit 9+j: G1[j][W]
static u64 M2[54]; static uint8_t E3[54][54];   // compatible second cosets, and the index of the sum
static uint8_t TB3[6][6];    // index of the complement of p[i]+p[k] among the six pairs of a tetrad
static uint8_t ordr[16];     // outside points, those in the fewest admissible tetrads first
static bool use_anchor = true;
static inline u64 tb(const u64* t, u32 m) { return t[m >> 6] >> (m & 63) & 1; }
static inline void ts(u64* t, u32 m) { t[m >> 6] |= 1ull << (m & 63); }
static u32 exlo[256], exhi[256];
static inline u32 ex(u32 m) { return exlo[m & 255] | exhi[m >> 8]; }
static u32 baseQ0;
static int stop_at = 0; static bool use_ag = true;
static u64 ag_calls, ag_pass;
static inline u32 anchor(u32 m) { for (int i = 0; i < 16; i++) if (m >> ordr[i] & 1) return 1u << ordr[i]; return 0; }
static inline u32 gosper(u32 x) { u32 c = x & -x, r = x + c; return (((r ^ x) >> 2) / c) | r; }

// the coset of the sextet code that contains A_j + B_j + c + d  (c a pair of one outside tetrad, d of another;
// c2, d2 the complementary pairs): its 8 octads
static inline u64 valid4(int j, u32 c, u32 c2, u32 d, u32 d2) {
    return (GW[c | d] >> j) & (GW[c2 | d2] >> j) & (GW[c | d2] >> (9 + j)) & (GW[c2 | d] >> (9 + j)) & 1;
}
// p[0..2]: the pairs of T through its least point, p[i+3] the complement of p[i]
static inline void pairs6(u32 T, u32* p) {
    u32 l = T & -T; int n = 0;
    for (u32 x = T ^ l; x; x &= x - 1) p[n++] = l | (x & -x);
    for (int i = 0; i < 3; i++) p[3 + i] = T ^ p[i];
}

// Necessary condition for the four tetrads T1, T2, Ta, Tb of one sextet: the hexacode has three words h, wh, w^2 h
// on these four columns.  They use the three pair partitions of each column, one each, and the third coset is the
// sum of the other two.  Each coset has 8 octads; all 24 must be allowed.
static bool agtest(u32 Ta, u32 Tb) {
    ag_calls++;
    u32 pa[6], pb[6]; pairs6(Ta, pa); pairs6(Tb, pb);
    u32 m[6][6];
    for (int ia = 0; ia < 6; ia++) for (int ib = 0; ib < 6; ib++) m[ia][ib] = GW[pa[ia] | pb[ib]];
    // B1, B2, B3: admissible cosets for the first, second, third pair partition of T1;
    // bit 3 (6 ia + ib) + i2: the coset of base (i1, i2) through pa[ia] + pb[ib]
    u64 B1 = 0, B2 = 0, B3 = 0;
    for (int ia = 0; ia < 3; ia++) for (int ib = 0; ib < 6; ib++) {
        int ic = ib < 3 ? ib + 3 : ib - 3, sh = 3 * (6 * ia + ib);
        u64 v = m[ia][ib] & m[ia + 3][ic] & ((m[ia][ic] & m[ia + 3][ib]) >> 9) & 0x1FF;
        B1 |= (v & 7) << sh; B2 |= (v >> 3 & 7) << sh; B3 |= (v >> 6) << sh;
    }
    if (!B2 || !B3) return false;
    for (u64 x = B1; x; x &= x - 1) {
        int e1 = __builtin_ctzll(x);
        for (u64 y = B2 & M2[e1]; y; y &= y - 1)
            if (B3 >> E3[e1][__builtin_ctzll(y)] & 1) { ag_pass++; return true; }
    }
    return false;
}

static inline int qpairs(u32 Ta, u32 Tb, u32* oa, u32* ob) {
    u32 pa[6], pb[6]; pairs6(Ta, pa); pairs6(Tb, pb); int n = 0;
    for (int ia = 0; ia < 3; ia++) for (int ib = 0; ib < 6; ib++)
        if (valid4(0, pa[ia], pa[ia + 3], pb[ib], pb[(ib + 3) % 6])) { oa[n] = pa[ia]; ob[n] = pb[ib]; n++; }
    return n;
}

static void descend(u32 O1, const u32 T[4], u32 X1, u32 X2) {
    u32 gens[6] = {O1, 0xFu | ex(T[0]), 0xFu | ex(T[1]), 0xFu | ex(T[2]), X1, X2};
    tet[0] = 0xF; tet[1] = O1 & ~0xFu; for (int i = 0; i < 4; i++) tet[2 + i] = ex(T[i]);
    span[0] = 0;
    for (int g = 0; g < 6; g++) { int H = 1 << g; for (int i = 0; i < H; i++) span[H + i] = gens[g] ^ span[i]; path[g + 1] = gens[g]; }
    for (int p = 0; p < 24; p++) { uint16_t s = 0; for (int g = 0; g < 6; g++) s |= (uint16_t)((gens[g] >> p & 1) << g); syn[7][p] = s; }
    rec(7);
}

// The five octads through A_0 + B_0 are O1 and two pairs in two cosets h, h' on complementary pairs of the columns
// T3..T6; every admissible (h, h') with admissible h + h' gives a subcode of dimension 7.
static void qstage(const u32 T[4], u32 O1) {
    static const int S[3][4] = {{0, 1, 2, 3}, {0, 2, 1, 3}, {0, 3, 1, 2}};
    for (int s = 0; s < 3; s++) {
        u32 Ta = T[S[s][0]], Tb = T[S[s][1]], Tc = T[S[s][2]], Td = T[S[s][3]];
        u32 Pa[18], Pb[18], Pc[18], Pd[18];
        int n1 = qpairs(Ta, Tb, Pa, Pb); if (!n1) continue;
        int n2 = qpairs(Tc, Td, Pc, Pd); if (!n2) continue;
        for (int x = 0; x < n1; x++) for (int y = 0; y < n2; y++) {
            u32 a = Pa[x], a2 = Ta ^ a, b = Pb[x], b2 = Tb ^ b, c = Pc[y], c2 = Tc ^ c, d = Pd[y], d2 = Td ^ d;
            if (tb(g8, a | b | c | d) & tb(g8, a | b | c2 | d2) & tb(g8, a2 | b2 | c | d) & tb(g8, a2 | b2 | c2 | d2)
                & tb(g8, a | b2 | c | d2) & tb(g8, a | b2 | c2 | d) & tb(g8, a2 | b | c | d2) & tb(g8, a2 | b | c2 | d)) {
                descend(O1, T, baseQ0 | ex(a | b), baseQ0 | ex(c | d));
                if (aborted) return;
            }
        }
    }
}

static void k2node(u32 O1) {
    const u32 T1 = 0xF, T2 = O1 & ~0xFu;
    int out[16], n = 0; for (u32 x = ALL & ~O1; x; x &= x - 1) out[n++] = __builtin_ctz(x);
    for (u32 m = 0; m < 256; m++) { u32 lo = 0, hi = 0; for (int i = 0; i < 8; i++) if (m >> i & 1) { lo |= 1u << out[i]; hi |= 1u << out[8 + i]; } exlo[m] = lo; exhi[m] = hi; }
    memset(gT, 0, sizeof gT); memset(g8, 0, sizeof g8);
    int t2[4], k = 0; for (u32 x = T2; x; x &= x - 1) t2[k++] = __builtin_ctz(x);
    u32 qa[9], qb[9], qc[9], qd[9];
    for (int j = 0; j < 9; j++) {
        u32 A = 1u | 1u << (j / 3 + 1), B = 1u << t2[0] | 1u << t2[j % 3 + 1], A2 = T1 ^ A, B2 = T2 ^ B;
        qa[j] = A | B; qb[j] = A2 | B2; qc[j] = A | B2; qd[j] = A2 | B;
    }
    baseQ0 = qa[0];
    for (u32 W = 0xF; W < 65536; W = gosper(W)) {
        u32 e = ex(W);
        if (!B8(T1 | e) && !B8(T2 | e)) ts(gT, W);
        u32 v = 0;
        for (int j = 0; j < 9; j++) {
            if (!B8(qa[j] | e) && !B8(qb[j] | e)) v |= 1u << j;
            if (!B8(qc[j] | e) && !B8(qd[j] | e)) v |= 1u << (9 + j);
        }
        GW[W] = v;
    }
    {   // anchors: outside points sorted by the number of admissible tetrads through them
        int cnt[16] = {0};
        if (use_anchor) for (u32 W = 0xF; W < 65536; W = gosper(W)) if (tb(gT, W)) for (u32 x = W; x; x &= x - 1) cnt[__builtin_ctz(x)]++;
        for (int i = 0; i < 16; i++) ordr[i] = (uint8_t)i;
        std::stable_sort(ordr, ordr + 16, [&](uint8_t x, uint8_t y) { return cnt[x] < cnt[y]; });
    }
    for (u32 M = 0xFF; M < 65536; M = gosper(M)) if (!B8(ex(M))) ts(g8, M);
    const u32 FULL = 0xFFFF;
    const u32 l3 = 1u << ordr[0];
    for (u32 a = FULL ^ l3; a; a &= a - 1) for (u32 b = a & (a - 1); b; b &= b - 1) for (u32 c = b & (b - 1); c; c &= c - 1) {
        u32 T3 = l3 | (a & -a) | (b & -b) | (c & -c);
        cands[2]++; if (!tb(gT, T3)) continue;
        nodes[3]++;
        u32 r12 = FULL & ~T3, l4 = anchor(r12);
        u32 t4s[166]; int n4 = 0;       // the admissible T4, collected without branches
        for (u32 a2 = r12 ^ l4; a2; a2 &= a2 - 1) for (u32 b2 = a2 & (a2 - 1); b2; b2 &= b2 - 1) for (u32 c2 = b2 & (b2 - 1); c2; c2 &= c2 - 1) {
            u32 T4 = l4 | (a2 & -a2) | (b2 & -b2) | (c2 & -c2);
            t4s[n4] = T4; n4 += (int)(tb(gT, T4) & tb(g8, T3 | T4) & tb(g8, r12 & ~T4));
        }
        cands[3] += 165;
        for (int q4 = 0; q4 < n4; q4++) {
            u32 T4 = t4s[q4], R8 = r12 & ~T4;
            nodes[4]++;
            if (stop_at == 4) continue;
            if (use_ag && !agtest(T3, T4)) continue;
            u32 l5 = anchor(R8);
            for (u32 a3 = R8 ^ l5; a3; a3 &= a3 - 1) for (u32 b3 = a3 & (a3 - 1); b3; b3 &= b3 - 1) for (u32 c3 = b3 & (b3 - 1); c3; c3 &= c3 - 1) {
                u32 T5 = l5 | (a3 & -a3) | (b3 & -b3) | (c3 & -c3), T6 = R8 ^ T5;
                cands[4]++;
                if (!(tb(gT, T5) & tb(gT, T6) & tb(g8, T3 | T5) & tb(g8, T4 | T5) & tb(g8, T3 | T6) & tb(g8, T4 | T6))) continue;
                nodes[5]++;
                if (stop_at == 5) continue;
                if (use_ag && !(agtest(T3, T5) && agtest(T3, T6) && agtest(T4, T5) && agtest(T4, T6) && agtest(T5, T6))) continue;
                nodes[6]++;
                u32 T[4] = {T3, T4, T5, T6};
                qstage(T, O1);
                if (aborted) return;
            }
        }
    }
}

static long part = 0, of = 1, nplant = 1;
static void search_fast() {
    // the fifth point: the one for which the fewest octads through {0,1,2,3,p} are allowed
    int p5 = 4;
    if (use_anchor) { long best = -1;
        for (int p = 4; p < 24; p++) { long n = 0;
            for (int a = 4; a < 24; a++) for (int b = a + 1; b < 24; b++) for (int c = b + 1; c < 24; c++)
                if (a != p && b != p && c != p) n += !B8(0xFu | 1u << p | 1u << a | 1u << b | 1u << c);
            if (best < 0 || n < best) { best = n; p5 = p; } } }
    long ci = 0;
    for (int a = 4; a < 24; a++) for (int b = a + 1; b < 24; b++) for (int c = b + 1; c < 24; c++) {
        if (a == p5 || b == p5 || c == p5) continue;
        if (ci++ % of != part) continue;
        u32 O1 = 0xFu | 1u << p5 | 1u << a | 1u << b | 1u << c;
        cands[1]++; if (B8(O1)) continue;
        nodes[2]++;
        if (stop_at == 2) continue;
        k2node(O1);
        if (aborted) return;
    }
}

// ---------------- driver ----------------
static u32 golay_rows[12];
static void std_golay() {
    u32 g = (1u << 0) | (1u << 2) | (1u << 4) | (1u << 5) | (1u << 6) | (1u << 10) | (1u << 11);
    for (int i = 0; i < 12; i++) { u32 r = g << i; if (pc(r) & 1) r |= 1u << 23; golay_rows[i] = r; }
}

int main(int argc, char** argv) {
    std::string cpath, mpath; long idx = 0, count = 1, lfrom = 0, lto = -1; std::string lpath; bool brief = false; long plant = -1, shuffle = -1; bool order = false, levels = false, generic = false;
    for (int i = 1; i < argc; i++) {
        std::string a = argv[i];
        if (a == "--classes") cpath = argv[++i];
        else if (a == "--matrix") mpath = argv[++i];
        else if (a == "--index") idx = atol(argv[++i]);
        else if (a == "--count") count = atol(argv[++i]);
        else if (a == "--no10") use10 = false;
        else if (a == "--plant") plant = atol(argv[++i]);
        else if (a == "--nplant") nplant = atol(argv[++i]);
        else if (a == "--shuffle") shuffle = atol(argv[++i]);
        else if (a == "--order") order = true;
        else if (a == "--levels") levels = true;
        else if (a == "--limit") node_limit = strtoull(argv[++i], 0, 10);
        else if (a == "--generic") generic = true;
        else if (a == "--list") lpath = argv[++i];
        else if (a == "--from") lfrom = atol(argv[++i]);
        else if (a == "--to") lto = atol(argv[++i]);
        else if (a == "--brief") brief = true;
        else if (a == "--stop") stop_at = atoi(argv[++i]);
        else if (a == "--noag") use_ag = false;
        else if (a == "--noanchor") use_anchor = false;
        else if (a == "--part") part = atol(argv[++i]);
        else if (a == "--of") of = atol(argv[++i]);
        else if (a == "--five") { for (char* q = strtok(argv[++i], ","); q; q = strtok(0, ",")) five |= 1u << atoi(q); }
        else { fprintf(stderr, "unknown option %s\n", a.c_str()); return 1; }
    }
    if (cpath.empty() == mpath.empty()) { fprintf(stderr, "give --classes FILE --index I or --matrix FILE\n"); return 1; }
    bad8 = (u64*)calloc((1u << 24) / 64, 8); bad12 = (u64*)calloc((1u << 24) / 64, 8);
    std_golay();
    { u32 p[6]; pairs6(0xF, p); for (int i = 0; i < 6; i++) for (int k = 0; k < 6; k++) { TB3[i][k] = 0; if (i % 3 != k % 3) for (int l = 0; l < 6; l++) if (p[l] == (0xFu ^ p[i] ^ p[k])) TB3[i][k] = (uint8_t)l; } }
    for (int e1 = 0; e1 < 54; e1++) { int i2 = e1 % 3, ib = e1 / 3 % 6, ia = e1 / 18; M2[e1] = 0;
        for (int e2 = 0; e2 < 54; e2++) { int i2b = e2 % 3, ibb = e2 / 3 % 6, iab = e2 / 18; E3[e1][e2] = 0;
            if (i2b == i2 || iab == ia || ibb % 3 == ib % 3) continue;
            M2[e1] |= 1ull << e2;
            E3[e1][e2] = (uint8_t)(3 * (6 * (3 - ia - iab) + TB3[ib][ibb]) + (3 - i2 - i2b)); } }
    FILE* f = fopen(cpath.empty() ? mpath.c_str() : cpath.c_str(), "rb");
    if (!f) { perror("open"); return 1; }
    std::vector<long> todo;
    if (!lpath.empty()) {       // class indices from a file of u32 (little endian), entries lfrom .. lto-1
        FILE* fl = fopen(lpath.c_str(), "rb"); if (!fl) { perror("list"); return 1; }
        fseek(fl, 0, SEEK_END); long nl = ftell(fl) / 4; if (lto < 0 || lto > nl) lto = nl;
        fseek(fl, lfrom * 4L, SEEK_SET);
        for (long i = lfrom; i < lto; i++) { uint32_t v; if (fread(&v, 4, 1, fl) != 1) { fprintf(stderr, "list read error\n"); return 1; } todo.push_back((long)v); }
        fclose(fl);
    } else for (long c = 0; c < count; c++) todo.push_back(idx + c);
    for (long cur : todo) {
        uint8_t G[12][24]; long aut = 0;
        if (!cpath.empty()) {
            uint8_t rec93[93];
            if (fseek(f, (cur) * 93L, SEEK_SET) || fread(rec93, 1, 93, f) != 93) { fprintf(stderr, "read error at %ld\n", cur); return 1; }
            aut = rec93[16] | rec93[17] << 8 | rec93[18] << 16 | (long)rec93[19] << 24;
            for (int e = 0; e < 288; e++) G[e / 24][e % 24] = rec93[21 + e / 4] >> (2 * (e % 4)) & 3;
        } else {
            char line[256]; int r = 0;
            while (r < 12 && fgets(line, sizeof line, f)) { int n = 0; for (char* p = line; *p && n < 24; p++) if (*p >= '0' && *p <= '3') G[r][n++] = *p - '0'; if (n == 24) r++; }
            if (r != 12) { fprintf(stderr, "matrix: need 12 rows of 24 digits\n"); return 1; }
        }
        auto t0 = std::chrono::steady_clock::now();
        int perm[24]; for (int i = 0; i < 24; i++) perm[i] = i;
        if (shuffle >= 0) { std::mt19937_64 rng(shuffle + cur); std::shuffle(perm, perm + 24, rng); }
        if (!build_tables(G, perm)) { printf("{\"index\": %ld, \"error\": \"not an even [24,12,8] code\"}\n", cur); continue; }
        if (order && !sup10.empty()) {
            // relabel: the tetrad contained in the largest number of weight-10 supports becomes {0,1,2,3}
            std::vector<uint16_t> cnt(1u << 24 >> 0 > 0 ? 10626 : 0);
            // rank 4-sets by combinadic index
            static int C[25][5]; for (int n = 0; n <= 24; n++) { C[n][0] = 1; for (int r = 1; r <= 4; r++) C[n][r] = n ? C[n - 1][r - 1] + (r <= n - 1 ? C[n - 1][r] : 0) : 0; }
            std::vector<u32> cnt4(10626, 0);
            std::sort(sup10.begin(), sup10.end()); sup10.erase(std::unique(sup10.begin(), sup10.end()), sup10.end());
            for (u32 s : sup10) {
                int p[10], n = 0; for (u32 x = s; x; x &= x - 1) p[n++] = __builtin_ctz(x);
                for (int a = 0; a < 10; a++) for (int b = a + 1; b < 10; b++) for (int cc = b + 1; cc < 10; cc++) for (int d = cc + 1; d < 10; d++)
                    cnt4[C[p[a]][1] + C[p[b]][2] + C[p[cc]][3] + C[p[d]][4]]++;
            }
            int bq[4] = {0, 1, 2, 3};
            std::vector<std::pair<u32, u32>> top;      // (count, 4-set)
            for (int a = 0; a < 24; a++) for (int b = a + 1; b < 24; b++) for (int cc = b + 1; cc < 24; cc++) for (int d = cc + 1; d < 24; d++)
                top.push_back({cnt4[C[a][1] + C[b][2] + C[cc][3] + C[d][4]], 1u << a | 1u << b | 1u << cc | 1u << d});
            std::partial_sort(top.begin(), top.begin() + 32, top.end(), [](const std::pair<u32, u32>& x, const std::pair<u32, u32>& y) { return x.first > y.first; });
            long bestn = -1;
            for (int t = 0; t < 32; t++) {
                u32 Q = top[t].second, rest = ALL & ~Q; long n = 0;
                for (u32 x1 = rest; x1; x1 &= x1 - 1) for (u32 x2 = x1 & (x1 - 1); x2; x2 &= x2 - 1) for (u32 x3 = x2 & (x2 - 1); x3; x3 &= x3 - 1) for (u32 x4 = x3 & (x3 - 1); x4; x4 &= x4 - 1)
                    n += !B8(Q | (x1 & -x1) | (x2 & -x2) | (x3 & -x3) | (x4 & -x4));
                if (bestn < 0 || n < bestn) { bestn = n; int q = 0; for (u32 x = Q; x; x &= x - 1) bq[q++] = __builtin_ctz(x); }
            }
            int np[24], nxt = 4; bool inq[24] = {0};
            for (int i = 0; i < 4; i++) inq[bq[i]] = true;
            int inv[24]; for (int i = 0; i < 24; i++) inv[perm[i]] = i;      // inv: current label -> original coordinate
            for (int lab = 0, q = 0; lab < 24; lab++) { if (inq[lab]) np[inv[lab]] = q++; else np[inv[lab]] = nxt++; }
            memcpy(perm, np, sizeof perm);
            build_tables(G, perm);
        }
        long planted_ok = -1; u32 prow[12];
        if (plant >= 0) {
            std::mt19937_64 rng(plant * 1000003ull + cur);
            for (long rep = 0; rep < nplant; rep++) {      // the last planted code is the one looked for afterwards
                int pp[24]; for (int i = 0; i < 24; i++) pp[i] = i; std::shuffle(pp, pp + 24, rng);
                for (int i = 0; i < 12; i++) { u32 r = 0; for (int b = 0; b < 24; b++) if (golay_rows[i] >> b & 1) r |= 1u << pp[b]; prow[i] = r; }
                for (u32 m = 0; m < 4096; m++) { u32 v = 0; for (int i = 0; i < 12; i++) if (m >> i & 1) v ^= prow[i]; if (pc(v) == 8) clr8(v); if (pc(v) == 12) bad12[v >> 6] &= ~(1ull << (v & 63)); }
            }
        }
        memset(nodes, 0, sizeof nodes); memset(cands, 0, sizeof cands); leaves_ab = solutions = 0; aborted = false; found.clear(); found_ab.clear();
        span[0] = 0; memset(syn, 0, sizeof syn); memset(six_in, 0, sizeof six_in); ag_calls = ag_pass = 0;
        if (generic) rec(1); else search_fast();
        if (plant >= 0) {
            planted_ok = 0;
            for (auto& s : found) { bool same = true; for (int i = 0; i < 12 && same; i++) for (u32 g : s) if (pc(prow[i] & g) & 1) { same = false; break; } if (same) planted_ok = 1; }
        }
        double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        u64 tn = 0, tc = 0; for (int i = 1; i <= 12; i++) { tn += nodes[i]; tc += cands[i]; }
        if (brief) {
            // index |Aut| A8  four-tetrad nodes  quadruple tests  sextets  sextets kept  codes (a)(b)  codes (a)(b)(c)  aborted  seconds
            printf("%ld %ld %ld %llu %llu %llu %llu %llu %llu %d %.3f\n", cur, aut, A8w, (unsigned long long)nodes[4], (unsigned long long)ag_calls,
                   (unsigned long long)nodes[5], (unsigned long long)nodes[6], (unsigned long long)leaves_ab, (unsigned long long)solutions, aborted ? 1 : 0, sec);
            if (leaves_ab) {    // the codes themselves, in the relabelled coordinates; perm[c] = label of coordinate c of the record
                printf("HIT %ld perm", cur); for (int i = 0; i < 24; i++) printf(" %d", perm[i]);
                printf(" solutions"); for (auto& g : found) { printf(" ["); for (u32 x : g) printf("%06x ", x); printf("]"); }
                printf(" ab"); for (size_t q = 0; q < found_ab.size() && q < 20; q++) { printf(" ["); for (u32 x : found_ab[q]) printf("%06x ", x); printf("]"); }
                printf("\n");
            }
            fflush(stdout);
            continue;
        }
        printf("{\"index\": %ld, \"aut\": %ld, \"A8\": %ld, \"A10\": %ld, \"A12\": %ld, \"nodes\": %llu, \"candidates\": %llu, \"leaves_ab\": %llu, \"solutions\": %llu, \"aborted\": %s, \"seconds\": %.3f",
               cur, aut, A8w, A10w, A12w, (unsigned long long)tn, (unsigned long long)tc, (unsigned long long)leaves_ab, (unsigned long long)solutions, aborted ? "true" : "false", sec);
        if (plant >= 0) printf(", \"planted_found\": %ld", planted_ok);
        printf(", \"quadruple_tests\": %llu, \"quadruple_passed\": %llu", (unsigned long long)ag_calls, (unsigned long long)ag_pass);
        if (five) { printf(", \"octad_through_five_contains\": ["); for (int i = 0; i < 24; i++) printf("%s%llu", i ? ", " : "", (unsigned long long)six_in[i]); printf("]"); }
        if (levels) { printf(", \"nodes_by_level\": ["); for (int i = 1; i <= 12; i++) printf("%s%llu", i > 1 ? ", " : "", (unsigned long long)nodes[i]); printf("], \"candidates_by_level\": ["); for (int i = 1; i <= 12; i++) printf("%s%llu", i > 1 ? ", " : "", (unsigned long long)cands[i]); printf("]"); }
        printf("}\n"); fflush(stdout);
    }
    return 0;
}
