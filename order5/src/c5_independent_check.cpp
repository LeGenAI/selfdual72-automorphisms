// c5_independent_check.cpp
//
// Independent re-implementation, for verification, of the counting and level-4 steps of the order-5 classification
// (c5_chain_engine.cpp).  It shares no code with that engine and uses no
// isomorph rejection, no orderly criterion, no rotation reduction and no precomputed inequality masks.
//
// Conventions shared with the engine only at the input/output level: F_16 = F_2[x]/(x^4+x^3+x^2+x+1) with elements as
// 4-bit polynomials; a vector of length n <= 11 is packed with coordinate i in bits 4i..4i+3 (hex rows as printed by the
// engine); the binary image puts block i at bits 5i..5i+4 (even-weight representative) and the fixed point at bit 55.
//
// Modes
//   children N MAXNU ZEROFREE FILE   for each line "idx row0 row1 ..." (a code of length N), count the vectors
//                                    x in G^{perp_H}/G with <x,x>_H = 1 such that <G, (x,1)> is admissible
//                                    (8 <= nu <= MAXNU on all nonzero words) and, if ZEROFREE = 1, has no zero column
//   level4 FILE OUT                  for each line "idx row0 row1 row2" (a level-3 code of length 10), all children
//                                    L = <G, (x,1)> and all 9900 arrangements such that D = F(J,P) + e(L) has minimum
//                                    distance 16 and the forced weight enumerator; one output line per hit:
//                                    "idx x Jmask l1 ... l7 gens(21)"
// Build: clang++ -O3 -std=c++17 c5_independent_check.cpp -o c5_independent_check

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <string>
#include <vector>

// ---------------------------------------------------------------------------------------------------------- F_16
static int gf_mul_slow(int a, int b) {
    int r = 0;
    for (int i = 0; i < 4; i++) if ((b >> i) & 1) r ^= a << i;
    for (int d = 7; d >= 4; d--) if ((r >> d) & 1) r ^= 0x1F << (d - 4);   // reduce by x^4+x^3+x^2+x+1
    return r;
}
static int M[16][16], CJ[16], NM[16], NUv[16], LIFT5[16];
static void field_init() {
    for (int a = 0; a < 16; a++) for (int b = 0; b < 16; b++) M[a][b] = gf_mul_slow(a, b);
    for (int a = 0; a < 16; a++) {
        int a2 = M[a][a], a4 = M[a2][a2];
        CJ[a] = a4;
        NM[a] = M[a][a4];
        NUv[a] = a == 0 ? 0 : (NM[a] == 1 ? 2 : 1);
        int pc = __builtin_popcount(a);
        LIFT5[a] = (pc % 2 == 0) ? a : (a ^ 0x1F);
    }
    // sanity: x (=2) has order 5, norm-1 elements are its powers
    int p = 1; for (int i = 0; i < 5; i++) p = M[p][2];
    if (p != 1) { fprintf(stderr, "field error\n"); exit(1); }
}
static int inv16(int a) { for (int b = 1; b < 16; b++) if (M[a][b] == 1) return b; return 0; }

typedef std::array<uint8_t, 12> V;     // up to 12 coordinates
static V unpackv(uint64_t w, int n) { V v{}; for (int i = 0; i < n; i++) v[i] = (w >> (4 * i)) & 15; return v; }
static uint64_t packv(const V& v, int n) { uint64_t w = 0; for (int i = 0; i < n; i++) w |= (uint64_t)v[i] << (4 * i); return w; }
static int hdot(const V& a, const V& b, int n) { int r = 0; for (int i = 0; i < n; i++) r ^= M[a[i]][CJ[b[i]]]; return r; }
static V axpy(const V& y, int a, const V& x, int n) { V r = y; for (int i = 0; i < n; i++) r[i] ^= M[a][x[i]]; return r; }
static int nuv(const V& v, int n) { int s = 0; for (int i = 0; i < n; i++) s += NUv[v[i]]; return s; }

// row reduction; returns rank, rows reduced in place
static int rref(std::vector<V>& R, int n) {
    int r = 0;
    for (int c = 0; c < n && r < (int)R.size(); c++) {
        int p = -1;
        for (int i = r; i < (int)R.size(); i++) if (R[i][c]) { p = i; break; }
        if (p < 0) continue;
        std::swap(R[p], R[r]);
        int iv = inv16(R[r][c]);
        for (int k = 0; k < n; k++) R[r][k] = M[iv][R[r][k]];
        for (int i = 0; i < (int)R.size(); i++) if (i != r && R[i][c]) R[i] = axpy(R[i], R[i][c], R[r], n);
        r++;
    }
    R.resize(r);
    return r;
}
// basis of {x : sum_k x_k conj(g_k) = 0 for every row g}
static std::vector<V> herm_dual_basis(const std::vector<V>& G, int n) {
    std::vector<V> A;
    for (const V& g : G) { V c{}; for (int k = 0; k < n; k++) c[k] = CJ[g[k]]; A.push_back(c); }
    int r = rref(A, n);
    std::vector<int> piv;
    { int row = 0; for (int c = 0; c < n && row < r; c++) if (A[row][c]) { piv.push_back(c); row++; } }
    std::vector<V> out;
    for (int f = 0; f < n; f++) {
        if (std::find(piv.begin(), piv.end(), f) != piv.end()) continue;
        V x{}; x[f] = 1;
        for (int i = 0; i < r; i++) x[piv[i]] = A[i][f];     // char 2
        out.push_back(x);
    }
    for (const V& x : out) for (const V& g : G) if (hdot(x, g, n)) { fprintf(stderr, "dual error\n"); exit(1); }
    return out;
}
// complement of span(G) inside span(Dual)
static std::vector<V> complement(const std::vector<V>& G, const std::vector<V>& Dual, int n) {
    std::vector<V> cur = G, comp;
    for (const V& d : Dual) {
        std::vector<V> t = cur; t.push_back(d);
        if (rref(t, n) > (int)cur.size()) { cur.push_back(d); comp.push_back(d); }
    }
    return comp;
}
static std::vector<V> all_words(const std::vector<V>& rows, int n) {
    std::vector<V> out(1, V{});
    for (const V& r : rows) {
        std::vector<V> nxt;
        for (const V& w : out) for (int a = 0; a < 16; a++) nxt.push_back(axpy(w, a, r, n));
        out.swap(nxt);
    }
    return out;
}

// ------------------------------------------------------------------------------------------------- children
static std::vector<std::pair<std::string, std::vector<uint64_t>>> read_codes(const char* path) {
    std::vector<std::pair<std::string, std::vector<uint64_t>>> out;
    FILE* f = fopen(path, "r");
    if (!f) { fprintf(stderr, "cannot open %s\n", path); exit(1); }
    char buf[1024];
    while (fgets(buf, sizeof buf, f)) {
        char* save = nullptr;
        char* tok = strtok_r(buf, " \t\n", &save);
        if (!tok) continue;
        std::string idx = tok;
        std::vector<uint64_t> rows;
        while ((tok = strtok_r(nullptr, " \t\n", &save))) rows.push_back(strtoull(tok, nullptr, 16));
        out.push_back({idx, rows});
    }
    fclose(f);
    return out;
}

static int cmd_children(int argc, char** argv) {
    if (argc < 6) { fprintf(stderr, "usage: children N MAXNU ZEROFREE FILE\n"); return 1; }
    int n = atoi(argv[2]), maxnu = atoi(argv[3]), zerofree = atoi(argv[4]);
    for (auto& [idx, rows] : read_codes(argv[5])) {
        std::vector<V> G;
        for (uint64_t r : rows) G.push_back(unpackv(r, n));
        std::vector<V> cw = all_words(G, n);
        std::vector<V> comp = complement(G, herm_dual_basis(G, n), n);
        int m = (int)comp.size();
        if (m != n - 2 * (int)G.size()) { fprintf(stderr, "quotient dimension %d\n", m); return 1; }
        long long total = 1; for (int i = 0; i < m; i++) total *= 16;
        long long count = 0;
        int zero_mask_G = 0;
        for (const V& g : G) for (int k = 0; k < n; k++) if (g[k]) zero_mask_G |= 1 << k;
        for (long long t = 0; t < total; t++) {
            V x{};
            long long u = t;
            for (int i = 0; i < m; i++) { x = axpy(x, (int)(u & 15), comp[i], n); u >>= 4; }
            if (hdot(x, x, n) != 1) continue;          // <(x,1),(x,1)>_H = <x,x>_H + 1 = 0
            V y = x; y[n] = 1;
            bool ok = true;
            for (int lam = 1; lam < 16 && ok; lam++) {
                V ly{}; for (int k = 0; k <= n; k++) ly[k] = M[lam][y[k]];
                for (const V& g : cw) {
                    V w = ly; for (int k = 0; k < n; k++) w[k] ^= g[k];
                    int v = nuv(w, n + 1);
                    if (v < 8 || v > maxnu) { ok = false; break; }
                }
            }
            if (!ok) continue;
            if (zerofree) {
                int mask = zero_mask_G | (1 << n);
                for (int k = 0; k < n; k++) if (x[k]) mask |= 1 << k;
                if (mask != (1 << (n + 1)) - 1) continue;
            }
            count++;
        }
        printf("%s %lld\n", idx.c_str(), count);
        fflush(stdout);
    }
    return 0;
}

// --------------------------------------------------------------------------------------------------- level 4
static const long long FORCED_D[57] = {1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 5082, 0, 0, 0, 91168, 0, 0, 0, 507045,
                                       0, 0, 0, 890560, 0, 0, 0, 507045, 0, 0, 0, 91168, 0, 0, 0, 5082, 0, 0, 0, 0, 0, 0,
                                       0, 0, 0, 0, 0, 0, 0, 0, 0, 1};
struct Arrangement { int J; int omega; std::array<int, 7> lines; };
static std::vector<Arrangement> ARR;
static std::vector<int> SETS[12];          // block subsets of {0..10} by size
static void arrangements_init() {
    // all Fano planes on 7 labelled points: line systems of 7 triples, every pair in exactly one line
    std::vector<int> triples;
    for (int m = 0; m < 128; m++) if (__builtin_popcount(m) == 3) triples.push_back(m);
    std::vector<std::array<int, 7>> planes;
    std::array<int, 7> cur{};
    std::function<void(int, int, int)> rec;
    // choose 7 triples, each pair covered once (pairs as bits of a 21-bit mask)
    auto pairs_of = [](int t) { int pm = 0, idx = 0; for (int a = 0; a < 7; a++) for (int b = a + 1; b < 7; b++) { if (((t >> a) & 1) && ((t >> b) & 1)) pm |= 1 << idx; idx++; } return pm; };
    rec = [&](int start, int k, int covered) {
        if (k == 7) { if (covered == (1 << 21) - 1) planes.push_back(cur); return; }
        for (int i = start; i < (int)triples.size(); i++) {
            int pm = pairs_of(triples[i]);
            if (pm & covered) continue;
            cur[k] = triples[i];
            rec(i + 1, k + 1, covered | pm);
        }
    };
    rec(0, 0, 0);
    if (planes.size() != 30) { fprintf(stderr, "planes %zu\n", planes.size()); exit(1); }
    for (int om = 0; om < 2048; om++) {
        if (__builtin_popcount(om) != 7) continue;
        int pts[7], k = 0;
        for (int i = 0; i < 11; i++) if ((om >> i) & 1) pts[k++] = i;
        for (const auto& pl : planes) {
            Arrangement A; A.J = 2047 ^ om; A.omega = om;
            for (int l = 0; l < 7; l++) { int m = 0; for (int a = 0; a < 7; a++) if ((pl[l] >> a) & 1) m |= 1 << pts[a]; A.lines[l] = m; }
            std::sort(A.lines.begin(), A.lines.end());
            ARR.push_back(A);
        }
    }
    if (ARR.size() != 9900) { fprintf(stderr, "arrangements %zu\n", ARR.size()); exit(1); }
    for (int B = 0; B < 2048; B++) SETS[__builtin_popcount(B)].push_back(B);
}
static uint64_t lift_word(const V& v) {          // binary image of an F_16 word of length 11
    uint64_t w = 0;
    for (int i = 0; i < 11; i++) w |= (uint64_t)LIFT5[v[i]] << (5 * i);
    return w;
}
static uint64_t fixed_word(int blocks, int point) {
    uint64_t w = 0;
    for (int i = 0; i < 11; i++) if ((blocks >> i) & 1) w |= 0x1FULL << (5 * i);
    if (point) w |= 1ULL << 55;
    return w;
}
static void enumerate(const std::vector<uint64_t>& gens, long long* cnt) {
    for (int i = 0; i <= 56; i++) cnt[i] = 0;
    uint64_t w = 0;
    cnt[0] = 1;
    for (uint64_t i = 1; i < (1ULL << gens.size()); i++) { w ^= gens[__builtin_ctzll(i)]; cnt[__builtin_popcountll(w)]++; }
}

static int cmd_level4(int argc, char** argv) {
    if (argc < 4) { fprintf(stderr, "usage: level4 FILE OUT\n"); return 1; }
    arrangements_init();
    FILE* fo = fopen(argv[3], "w");
    if (!fo) return 1;
    for (auto& [idx, rows] : read_codes(argv[2])) {
        const int n = 10;
        std::vector<V> G;
        for (uint64_t r : rows) G.push_back(unpackv(r, n));
        std::vector<V> cwG = all_words(G, n);
        std::vector<V> comp = complement(G, herm_dual_basis(G, n), n);
        if (comp.size() != 4) { fprintf(stderr, "quotient dimension\n"); return 1; }
        long long st_iso = 0, st_adm = 0, st_dual = 0, st_typeA = 0, st_pass = 0, st_forced = 0;
        for (auto& g : cwG) g[10] = 0;
        for (long long t = 0; t < 65536; t++) {
            V x{};
            long long u = t;
            for (int i = 0; i < 4; i++) { x = axpy(x, (int)(u & 15), comp[i], n); u >>= 4; }
            if (hdot(x, x, n) != 1) continue;
            st_iso++;
            V y = x; y[10] = 1;
            std::vector<V> Lrows = G; for (auto& g : Lrows) g[10] = 0; Lrows.push_back(y);
            // admissibility of every nonzero word lam*y + g (lam != 0) and g (g != 0): 8 <= nu <= 20.  In the same pass,
            // for each fixed-word type (block-set size s, bound b on 2 nu_B - nu) mark every block set B of size s that
            // some word violates; a word can violate a set of size s only if 2 (sum of its s largest nu_i) - nu > b
            bool ok = true;
            std::vector<char> bad(2048, 0);
            static const int SZ[4] = {3, 4, 7, 8}, BD[4] = {0, 2, 10, 12};
            for (int lam = 0; lam < 16 && ok; lam++) {
                V ly{}; for (int k = 0; k < 11; k++) ly[k] = M[lam][y[k]];
                for (const V& g : cwG) {
                    V w = ly; for (int k = 0; k < 11; k++) w[k] ^= g[k];
                    int m2 = 0, m1 = 0;
                    for (int k = 0; k < 11; k++) { int c = NUv[w[k]]; if (c == 2) m2 |= 1 << k; else if (c == 1) m1 |= 1 << k; }
                    int c2 = __builtin_popcount(m2), c1 = __builtin_popcount(m1), v = 2 * c2 + c1;
                    if (v == 0) continue;                         // only the zero word
                    if (v < 8 || v > 20) { ok = false; break; }
                    for (int ty = 0; ty < 4; ty++) {
                        int s = SZ[ty], a2 = std::min(c2, s), top = 2 * a2 + std::min(c1, s - a2);
                        if (2 * top - v <= BD[ty]) continue;
                        for (int B : SETS[s]) if (2 * (2 * __builtin_popcount(B & m2) + __builtin_popcount(B & m1)) - v > BD[ty]) bad[B] = 1;
                    }
                }
            }
            if (!ok) continue;
            st_adm++;
            // Hermitian dual words of support <= 3 (u = conj of a column relation) must have nu >= 4
            std::array<std::array<int, 4>, 11> col;
            for (int k = 0; k < 11; k++) for (int r = 0; r < 4; r++) col[k][r] = Lrows[r][k];
            auto lin = [&](int a, int k1, int b, int k2, int k3) {   // a col_k1 + b col_k2 == col_k3 ?
                for (int r = 0; r < 4; r++) if ((M[a][col[k1][r]] ^ M[b][col[k2][r]]) != col[k3][r]) return false;
                return true;
            };
            for (int k = 0; k < 11 && ok; k++) { bool z = true; for (int r = 0; r < 4; r++) if (col[k][r]) z = false; if (z) ok = false; }
            for (int k1 = 0; k1 < 11 && ok; k1++) for (int k2 = k1 + 1; k2 < 11 && ok; k2++)
                for (int a = 1; a < 16 && ok; a++) if (lin(a, k1, 0, k1, k2)) {
                    for (int s = 1; s < 16; s++) if (NUv[CJ[M[s][a]]] + NUv[CJ[s]] < 4) { ok = false; break; }
                }
            for (int k1 = 0; k1 < 11 && ok; k1++) for (int k2 = k1 + 1; k2 < 11 && ok; k2++) for (int k3 = k2 + 1; k3 < 11 && ok; k3++)
                for (int a = 1; a < 16 && ok; a++) for (int b = 1; b < 16 && ok; b++) if (lin(a, k1, b, k2, k3)) {
                    for (int s = 1; s < 16; s++) if (NUv[CJ[M[s][a]]] + NUv[CJ[M[s][b]]] + NUv[CJ[s]] < 4) { ok = false; break; }
                }
            if (!ok) continue;
            st_dual++;
            bool anyA = false;
            for (const Arrangement& A : ARR) {
                bool good = true;
                for (int l = 0; l < 7 && good; l++) if (bad[A.lines[l]]) good = false;                   // weight 16
                if (!good) continue;
                anyA = true;
                for (int l = 0; l < 7 && good; l++) if (bad[A.omega ^ A.lines[l]]) good = false;         // weight 20
                if (good && bad[A.J]) good = false;                                                    // weight 20
                if (good && bad[A.omega]) good = false;                                                // weight 36
                for (int l = 0; l < 7 && good; l++) if (bad[A.lines[l] | A.J]) good = false;             // weight 36
                for (int l = 0; l < 7 && good; l++) if (bad[(A.omega ^ A.lines[l]) | A.J]) good = false;  // weight 40
                if (!good) continue;
                st_pass++;
                std::vector<uint64_t> gens;
                for (int l = 0; l < 7; l++) gens.push_back(fixed_word(A.lines[l], 1));
                gens.push_back(fixed_word(A.J, 0));
                for (const V& r : Lrows) { V z = r; for (int s = 0; s < 4; s++) { gens.push_back(lift_word(z)); V z2{}; for (int k = 0; k < 11; k++) z2[k] = M[2][z[k]]; z = z2; } }
                std::vector<uint64_t> basis;
                for (uint64_t g : gens) {
                    for (uint64_t b : basis) { int hb = 63 - __builtin_clzll(b); if ((g >> hb) & 1) g ^= b; }
                    if (g) { basis.push_back(g); std::sort(basis.begin(), basis.end(), std::greater<uint64_t>()); }
                }
                if (basis.size() != 21) { fprintf(stderr, "dim D = %zu\n", basis.size()); return 1; }
                long long cnt[57];
                enumerate(basis, cnt);
                for (int w = 1; w < 16; w++) if (cnt[w]) { fprintf(stderr, "inequalities passed but d < 16\n"); return 1; }
                bool forced = true;
                for (int w = 0; w <= 56; w++) if (cnt[w] != FORCED_D[w]) forced = false;
                if (!forced) continue;
                st_forced++;
                fprintf(fo, "%s %012llx %d", idx.c_str(), (unsigned long long)packv(y, 11), A.J);
                for (int l = 0; l < 7; l++) fprintf(fo, " %d", A.lines[l]);
                for (uint64_t g : basis) fprintf(fo, " %014llx", (unsigned long long)g);
                fprintf(fo, "\n");
            }
            if (anyA) st_typeA++;
        }
        fflush(fo);
        printf("%s isotropic %lld admissible %lld dual_ok %lld some_typeA %lld arrangements_passing %lld forced %lld\n",
               idx.c_str(), st_iso, st_adm, st_dual, st_typeA, st_pass, st_forced);
        fflush(stdout);
    }
    fclose(fo);
    return 0;
}

int main(int argc, char** argv) {
    field_init();
    if (argc < 2) { fprintf(stderr, "modes: children | level4\n"); return 1; }
    std::string mode = argv[1];
    if (mode == "children") return cmd_children(argc, argv);
    if (mode == "level4") return cmd_level4(argc, argv);
    fprintf(stderr, "unknown mode\n");
    return 1;
}
