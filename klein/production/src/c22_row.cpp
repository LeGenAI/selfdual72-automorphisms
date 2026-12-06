// Row engine for the C2 x C2 branch of the extremal [72,36,16] problem (2026-11-10).
//
// Input: a table written by row_export.py (see rowlib.py for the mathematics).  Below a first-stage assignment y the
// unknown is a symmetric matrix M on T' = F / wF (dimension kp) in a linear family with coordinates u (n2 bits, grouped
// by rows: row i has lev[i] new unknowns), and the conditions are
//        M t  in  R_t(y)      for every nonzero t in T',
// where R_t(y) is given by the constraints of the coset t: constraint c allows the row value rho iff
//        good_c[ shift_c(y) ^ lab_c[rho] ],   shift_c(y) = l0_c ^ Y_c y,  lab_c[rho] = G_c rho.
// Search: rows in the given order; when row i is chosen, the cosets t_i + s, s in span(t_0..t_{i-1}), are tested
// (their rows are sums of known rows).  Every nonzero coset is tested exactly once along a branch, so a leaf at depth kp
// is a solution.  The order of the tests inside a level is adapted to the observed failure rates.
//
// Usage: c22_row TABLE range LO HI | nat LO HI | list FILE PART PARTS
//   range: first-stage assignments y in [LO, HI);  nat: natural parts in [LO, HI), each with all values of the other
//   first-stage coordinates (validity and the orbit test depend on the natural part only)
// Env: ROW_TRACE=n prints the level sizes of the first n searched assignments (for comparison with the Python reference).
//      ROW_GROUP=file (from row_group.py): affine maps of the symmetry group on the natural part of y (its low bits).  Only
//      assignments whose natural part is minimal in its orbit are searched; the orbit sizes of the searched ones are added up, and the
//      sum must equal the number of valid assignments (both are printed).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>
typedef uint64_t u64; typedef uint32_t u32; typedef uint16_t u16;

static int kp, r1, n2, nc;
static int lev[16], off[16];
static u64 Em[16][16];
struct Con { int t, m; u16 l0; std::vector<u64> good; std::vector<u16> lab; std::vector<u16> ytab; };
static std::vector<Con> cons;
static std::vector<std::vector<int>> cl;             // constraints of every coset
static std::vector<u16> RT[16][16];                  // RT[i][l][v]: contribution of the unknowns of level l to row i
static std::vector<u16> sh; static std::vector<u32> stamp; static u32 cur = 0;
static int nych;
static u64 ycur;
static std::vector<u16> sums;
static u64 nodes_lev[17], tests = 0, solutions = 0, evals = 0;
static u64 jc_nodes[17];
static std::vector<int> ord[16]; static std::vector<u64> tcount[16], fcount[16];
static u64 usol[16];
static int ngrp = 0, gq = 0, gych = 0; static std::vector<u64> gtab, gconst;
static u64 valid_total = 0, canon_total = 0, orbit_sum = 0;

static inline int par64(u64 x) { return __builtin_popcountll(x) & 1; }
static u64 hex64(const char* s) { return strtoull(s, nullptr, 16); }

static inline bool test(int t, int rho) {
    tests++;
    const std::vector<int>& L = cl[t];
    for (int ci : L) {
        Con& c = cons[ci];
        if (stamp[ci] != cur) {
            u16 s = c.l0;
            for (int k = 0; k < nych; k++) s ^= c.ytab[(k << 8) | ((ycur >> (8 * k)) & 255)];
            sh[ci] = s; stamp[ci] = cur;
        }
        evals++;
        int lab = c.lab[rho] ^ sh[ci];
        if (!(c.good[lab >> 6] >> (lab & 63) & 1)) return false;
    }
    return true;
}

static void dfs(int i) {
    nodes_lev[i]++; jc_nodes[i]++;
    if (i == kp) {
        solutions++;
        u64 u = 0;
        for (int l = 0; l < kp; l++) u |= usol[l] << off[l];
        printf("SOLUTION y %llx u %llx\n", (unsigned long long)ycur, (unsigned long long)u); fflush(stdout);
        return;
    }
    u16 base = 0;
    for (int l = 0; l < i; l++) base ^= RT[i][l][usol[l]];
    const int nS = 1 << i, bit = 1 << i;
    const std::vector<u16>& T = RT[i][i];
    const std::vector<int>& O = ord[i];
    for (u32 v = 0; v < (1u << lev[i]); v++) {
        u16 row = base ^ T[v];
        bool ok = true;
        for (int q = 0; q < nS; q++) {
            int S = O[q];
            tcount[i][S]++;
            if (!test(S | bit, row ^ sums[S])) { fcount[i][S]++; ok = false; break; }
        }
        if (!ok) continue;
        usol[i] = v;
        for (int S = 0; S < nS; S++) sums[S | bit] = sums[S] ^ row;
        dfs(i + 1);
    }
}

static void resort() {
    for (int i = 0; i < kp; i++) {
        std::vector<double> rate(1 << i);
        for (int S = 0; S < (1 << i); S++) rate[S] = (fcount[i][S] + 0.5) / (tcount[i][S] + 1.0) + 1e-9 * cl[S | (1 << i)].size();
        std::stable_sort(ord[i].begin(), ord[i].end(), [&](int a, int b) { return rate[a] > rate[b]; });
    }
}

static int qnat = -1; static long trace = 0;
// orbit size of the natural part yq under the group, or 0 if yq is not the smallest element of its orbit
static inline u64 orbit_of(u64 yq) {
    if (!ngrp) return 1;
    int stab = 0;
    for (int g = 0; g < ngrp; g++) {
        u64 gy = gconst[g]; const u64* T = &gtab[(size_t)g * gych * 256];
        for (int k = 0; k < gych; k++) gy ^= T[(k << 8) | ((yq >> (8 * k)) & 255)];
        if (gy < yq) return 0;
        if (gy == yq) stab++;
    }
    return (u64)(ngrp / stab);
}
static inline void new_y(u64 y) {
    ycur = y; cur++;
    if (cur == 0) { std::fill(stamp.begin(), stamp.end(), 0); cur = 1; }
}
static void search_y(u64 y, u64 orbit) {             // second stage below one first-stage assignment
    new_y(y);
    for (int i = 0; i <= kp; i++) jc_nodes[i] = 0;
    canon_total++; orbit_sum += orbit;
    sums[0] = 0;
    dfs(0);
    if (trace > 0) { trace--; printf("JC %llx", (unsigned long long)y); for (int i = 0; i <= kp; i++) printf(" %llu", (unsigned long long)jc_nodes[i]); printf("\n"); }
}
static bool run_y(u64 y) {
    new_y(y);
    if (!cl[0].empty() && !test(0, 0)) return false;   // first-stage constraints (labels do not depend on the rows)
    valid_total++;
    u64 orb = orbit_of(y & (((u64)1 << gq) - 1));
    if (orb) search_y(y, orb);
    return true;
}
// natural part ynat: validity and canonicity are decided once, then all values of the remaining first-stage coordinates
static bool run_nat(u64 ynat) {
    new_y(ynat);
    if (!cl[0].empty() && !test(0, 0)) return false;
    const u64 nf = (u64)1 << (r1 - qnat);
    valid_total += nf;
    u64 orb = orbit_of(ynat);
    if (orb) for (u64 fib = 0; fib < nf; fib++) search_y(ynat | (fib << qnat), orb);
    return true;
}

int main(int argc, char** argv) {
    if (argc < 5) { fprintf(stderr, "usage: %s TABLE range LO HI | list FILE PART PARTS\n", argv[0]); return 2; }
    FILE* f = fopen(argv[1], "r"); if (!f) { fprintf(stderr, "cannot open table\n"); return 2; }
    static char line[1 << 16];
    while (fgets(line, sizeof line, f)) {
        if (!strncmp(line, "ROW ", 4)) {
            sscanf(line, "ROW %d %d %d %d", &kp, &r1, &n2, &nc);
            if (kp > 12 || n2 > 64 || r1 > 40) { fprintf(stderr, "table too large\n"); return 2; }
            cl.assign(1 << kp, {}); cons.reserve(nc);
        } else if (!strncmp(line, "NAT ", 4)) {
            sscanf(line, "NAT %d", &qnat);
        } else if (!strncmp(line, "LEV ", 4)) {
            char* p = line + 4; int o = 0;
            for (int i = 0; i < kp; i++) { lev[i] = strtol(p, &p, 10); off[i] = o; o += lev[i]; }
            if (o != n2) { fprintf(stderr, "level sizes do not add up\n"); return 2; }
        } else if (line[0] == 'E' && line[1] == ' ') {
            int i, j; char h[64]; sscanf(line, "E %d %d %63s", &i, &j, h); Em[i][j] = hex64(h);
        } else if (line[0] == 'C' && line[1] == ' ') {
            Con c; char* p = line + 2;
            c.t = strtol(p, &p, 10); c.m = strtol(p, &p, 10); c.l0 = (u16)strtol(p, &p, 16);
            while (*p == ' ') p++;
            char* q = p; while (*q && *q != ' ' && *q != '\n') q++;
            std::string gh(p, q); p = q;
            int L = 1 << c.m; c.good.assign((L + 63) / 64, 0);
            int bitp = 0;
            for (int i = (int)gh.size() - 1; i >= 0 && bitp < L; i--, bitp += 4) {
                int d = (gh[i] <= '9') ? gh[i] - '0' : gh[i] - 'a' + 10;
                for (int t = 0; t < 4 && bitp + t < L; t++) if (d >> t & 1) c.good[(bitp + t) >> 6] |= 1ull << ((bitp + t) & 63);
            }
            std::vector<u64> Y(c.m), G(c.m);
            for (int i = 0; i < c.m; i++) Y[i] = strtoull(p, &p, 16);
            for (int i = 0; i < c.m; i++) G[i] = strtoull(p, &p, 16);
            nych = (r1 + 7) / 8;
            c.ytab.assign((size_t)nych << 8, 0);
            for (int k = 0; k < nych; k++) for (int v = 0; v < 256; v++) {
                u64 yv = (u64)v << (8 * k); u16 s = 0;
                for (int i = 0; i < c.m; i++) s |= (u16)(par64(Y[i] & yv) << i);
                c.ytab[(k << 8) | v] = s;
            }
            c.lab.assign((size_t)1 << kp, 0);
            for (int rho = 0; rho < (1 << kp); rho++) {
                u16 s = 0;
                for (int i = 0; i < c.m; i++) s |= (u16)(par64(G[i] & (u64)rho) << i);
                c.lab[rho] = s;
            }
            cl[c.t].push_back((int)cons.size()); cons.push_back(std::move(c));
        }
    }
    fclose(f);
    if ((int)cons.size() != nc) { fprintf(stderr, "constraint count mismatch\n"); return 2; }
    for (int i = 0; i < kp; i++) for (int j = 0; j < kp; j++) {
        u64 allowed_bits = (off[i] + lev[i] >= 64) ? ~0ull : ((1ull << (off[i] + lev[i])) - 1);
        if (Em[i][j] & ~allowed_bits) { fprintf(stderr, "row %d depends on later unknowns\n", i); return 2; }
        if (Em[i][j] != Em[j][i]) { fprintf(stderr, "entries not symmetric\n"); return 2; }
    }
    for (int i = 0; i < kp; i++) for (int l = 0; l <= i; l++) {
        RT[i][l].assign((size_t)1 << lev[l], 0);
        for (u32 v = 0; v < (1u << lev[l]); v++) {
            u64 u = (u64)v << off[l]; u16 r = 0;
            for (int j = 0; j < kp; j++) r |= (u16)(par64(Em[i][j] & u) << j);
            RT[i][l][v] = r;
        }
    }
    // constraints of a coset: smallest good sets first
    for (auto& L : cl) std::stable_sort(L.begin(), L.end(), [&](int a, int b) {
        auto dens = [&](int ci) { int g = 0; for (u64 w : cons[ci].good) g += __builtin_popcountll(w); return (double)g / (1 << cons[ci].m); };
        return dens(a) < dens(b); });
    for (int i = 0; i < kp; i++) {
        ord[i].resize(1 << i); tcount[i].assign(1 << i, 0); fcount[i].assign(1 << i, 0);
        for (int S = 0; S < (1 << i); S++) ord[i][S] = S;
        std::stable_sort(ord[i].begin(), ord[i].end(), [&](int a, int b) { return cl[a | (1 << i)].size() > cl[b | (1 << i)].size(); });
    }
    sh.assign(nc, 0); stamp.assign(nc, 0); sums.assign((size_t)1 << kp, 0);
    trace = getenv("ROW_TRACE") ? atol(getenv("ROW_TRACE")) : 0;
    nych = (r1 + 7) / 8;
    if (getenv("ROW_GROUP")) {
        FILE* g = fopen(getenv("ROW_GROUP"), "r"); if (!g) { fprintf(stderr, "cannot open group file\n"); return 2; }
        int gr1 = 0, gn = 0;
        while (fgets(line, sizeof line, g)) {
            if (!strncmp(line, "GRP ", 4)) { sscanf(line, "GRP %d %d", &gr1, &gn); if (gr1 > r1 || gr1 < 1) { fprintf(stderr, "group file: wrong dimension\n"); return 2; } gq = gr1; gych = (gq + 7) / 8; }
            else if (line[0] == 'G' && line[1] == ' ') {
                char* p = line + 2; u64 c = strtoull(p, &p, 16); std::vector<u64> col(gq);
                for (int i = 0; i < gq; i++) col[i] = strtoull(p, &p, 16);
                gconst.push_back(c);
                size_t base = gtab.size(); gtab.resize(base + (size_t)gych * 256, 0);
                for (int k = 0; k < gych; k++) for (int v = 0; v < 256; v++) {
                    u64 o = 0;
                    for (int b = 0; b < 8; b++) if ((v >> b & 1) && 8 * k + b < gq) o ^= col[8 * k + b];
                    gtab[base + ((size_t)k << 8) + v] = o;
                }
                ngrp++;
            }
        }
        fclose(g);
        if (ngrp != gn || ngrp == 0) { fprintf(stderr, "group file: element count mismatch\n"); return 2; }
    }
    std::string mode = argv[2];
    std::vector<u64> ylist; u64 lo = 0, hi = 0;
    if (mode == "range" || mode == "nat") { lo = strtoull(argv[3], 0, 0); hi = strtoull(argv[4], 0, 0); }
    else {
        if (argc < 6) return 2;
        FILE* g = fopen(argv[3], "r"); if (!g) { fprintf(stderr, "cannot open list\n"); return 2; }
        int part = atoi(argv[4]), parts = atoi(argv[5]); long idx = 0;
        while (fgets(line, sizeof line, g)) if (line[0] == 'Y') { if (idx % parts == part) ylist.push_back(strtoull(line + 2, 0, 16)); idx++; }
        fclose(g); hi = ylist.size();
    }
    fprintf(stderr, "kp=%d r1=%d n2=%d constraints=%d first-stage constraints=%zu group=%d\n", kp, r1, n2, nc, cl[0].size(), ngrp);
    auto t0 = std::chrono::steady_clock::now();
    u64 done = 0, dead0 = 0;
    if (mode == "nat" && (qnat < 1 || qnat > r1 || (ngrp && gq != qnat))) { fprintf(stderr, "nat mode: table has no natural part, or the group file does not match it\n"); return 2; }
    if (mode != "nat" && ngrp && gq != r1 && gq != qnat) { fprintf(stderr, "group file does not match the table\n"); return 2; }
    for (u64 k = lo; k < hi; k++) {
        if (mode == "nat") { if (!run_nat(k)) dead0++; }
        else { u64 y = (mode == "range") ? k : ylist[k]; if (!run_y(y)) dead0++; }
        done++;
        if ((done & 1023) == 0) resort();
        if ((done & ((1 << 18) - 1)) == 0) {
            double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            printf("PROGRESS done %llu of %llu tests %llu solutions %llu seconds %.1f\n", (unsigned long long)done, (unsigned long long)(hi - lo),
                   (unsigned long long)tests, (unsigned long long)solutions, secs); fflush(stdout);
        }
    }
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("LEVELS");
    for (int i = 0; i <= kp; i++) printf(" %llu", (unsigned long long)nodes_lev[i]);
    printf("\nDONE assignments %llu first_stage_fail %llu valid %llu searched %llu orbit_sum %llu group %d tests %llu evals %llu solutions %llu seconds %.1f\n",
           (unsigned long long)done, (unsigned long long)dead0, (unsigned long long)valid_total, (unsigned long long)canon_total,
           (unsigned long long)orbit_sum, ngrp, (unsigned long long)tests, (unsigned long long)evals, (unsigned long long)solutions, secs);
    return 0;
}
