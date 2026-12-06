/* klein_search.c -- independent search for Theorem 4.5 (Klein four group).
 *
 * Reads a class file written by klein_prep.write_class_file:
 *   first stage x (a bits)  = S modulo pi_1(N), with representatives fixed;
 *   second stage M (r x r symmetric, (de) built in), column k = M t'_k.
 * Condition of a word v in coset c (c in F_2^r, t'-coordinates):
 *   row = R_v x  xor  D_v (M c)   must not lie in Bad_v.
 *
 * Stage 1: every x in F_2^a; x passes if the rows of all words of wD (c=0)
 *          avoid their bad sets.  Z-orbit representatives = minimal integer
 *          in the orbit (unless -nosym).
 * Stage 2: for each representative x: the allowed sets A_c (c != 0) are
 *          tabulated per level (level of c = its highest bit); columns of M
 *          are chosen in order 0..r-1; at column k the free high bits f are
 *          filtered bit-parallel: acc = AND over s < 2^k of
 *          A_{2^k+s}[low part of (col xor M s)] translated by the high part.
 *
 * Usage: klein_search CLASSFILE [-nosym] [-maxreps N] [-dumpfs FILE]
 *                    [-sols FILE] [-stage1only] [-seed S -sample N]
 * Compile: cc -O3 -o klein_search klein_search.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <math.h>

#define MAXR 12
#define MAXA 40

typedef struct {
    uint32_t c;
    int s, w;
    uint64_t v;
    uint32_t R[MAXA];
    uint16_t Dcol[MAXR];
    uint16_t Dlo[64], Dhi[64];
    uint16_t T[5][256];
    uint8_t *bad;
} Word;

static int n, r, p, a, one_pos, nwords, nZ, dimNS;
static uint32_t hbits;
static uint64_t diagQ[MAXR];
static Word *W;
static int *fs_idx, nfs;          /* first-stage words (c == 0) */
static int *coset_start, *coset_len; /* words of each coset, indices into W */
static uint32_t *Zcols;            /* nZ * a */
static uint64_t (*ZT)[5][256];     /* byte tables per z */

static double keep_prob = 1.0;
static unsigned long long keep_seed = 0;
static int naive_mode = 0;
static const char *plant_x = NULL, *plant_m = NULL;

static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }

static inline int parity64(uint64_t x) { return __builtin_parityll(x); }

static inline uint32_t row_of(const Word *w, uint64_t x) {
    return w->T[0][x & 255] ^ w->T[1][(x >> 8) & 255] ^ w->T[2][(x >> 16) & 255]
         ^ w->T[3][(x >> 24) & 255] ^ w->T[4][(x >> 32) & 255];
}
static inline int is_bad(const Word *w, uint32_t key) { return (w->bad[key >> 3] >> (key & 7)) & 1; }

static uint64_t zapply(int z, uint64_t x) {
    return ZT[z][0][x & 255] ^ ZT[z][1][(x >> 8) & 255] ^ ZT[z][2][(x >> 16) & 255]
         ^ ZT[z][3][(x >> 24) & 255] ^ ZT[z][4][(x >> 32) & 255];
}

static void die(const char *m) { fprintf(stderr, "error: %s\n", m); exit(2); }

static int hexval(int ch) {
    if (ch >= '0' && ch <= '9') return ch - '0';
    if (ch >= 'a' && ch <= 'f') return ch - 'a' + 10;
    if (ch >= 'A' && ch <= 'F') return ch - 'A' + 10;
    die("bad hex"); return 0;
}

static void read_class(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) die("cannot open class file");
    char tag[32];
    if (fscanf(f, "%31s", tag) != 1 || strcmp(tag, "KLEIN2")) die("bad header");
    if (fscanf(f, "%d %d %d %d %d %d %d %d", &n, &r, &p, &a, &one_pos, &nwords, &nZ, &dimNS) != 8) die("hdr");
    if (r > MAXR || a > MAXA) die("too large");
    unsigned long long tmp;
    if (fscanf(f, "%llx", &tmp) != 1) die("h"); hbits = (uint32_t)tmp;
    for (int i = 0; i < r; i++) { if (fscanf(f, "%llx", &tmp) != 1) die("dq"); diagQ[i] = tmp; }
    Zcols = calloc((size_t)nZ * (a ? a : 1), sizeof(uint32_t));
    for (int z = 0; z < nZ; z++)
        for (int j = 0; j < a; j++) { if (fscanf(f, "%llx", &tmp) != 1) die("z"); Zcols[(size_t)z * a + j] = (uint32_t)tmp; }
    W = calloc(nwords, sizeof(Word));
    char *buf = malloc(1 << 16);
    for (int i = 0; i < nwords; i++) {
        Word *w = &W[i];
        unsigned long long cc, vv;
        if (fscanf(f, "%llx %d %d %llx", &cc, &w->s, &w->w, &vv) != 4) die("word");
        w->c = (uint32_t)cc; w->v = vv;
        if (a == 0) { if (fscanf(f, "%s", buf) != 1) die("dash"); }
        for (int j = 0; j < a; j++) { if (fscanf(f, "%llx", &tmp) != 1) die("R"); w->R[j] = (uint32_t)tmp; }
        for (int j = 0; j < r; j++) { if (fscanf(f, "%llx", &tmp) != 1) die("D"); w->Dcol[j] = (uint16_t)tmp; }
        if (fscanf(f, "%65535s", buf) != 1) die("bad");
        int len = strlen(buf), nb = 1 << w->s;
        w->bad = calloc((nb + 7) / 8 + 1, 1);
        for (int b = 0; b < nb; b++) {
            int pos = len - 1 - b / 4;
            if (pos < 0) continue;
            if ((hexval(buf[pos]) >> (b % 4)) & 1) w->bad[b >> 3] |= 1 << (b & 7);
        }
        /* tables */
        for (int t = 0; t < 5; t++)
            for (int byte = 0; byte < 256; byte++) {
                uint32_t acc = 0;
                for (int bit = 0; bit < 8; bit++)
                    if ((byte >> bit) & 1) { int j = 8 * t + bit; if (j < a) acc ^= w->R[j]; }
                w->T[t][byte] = (uint16_t)acc;
            }
        for (int y = 0; y < 64; y++) {
            uint32_t lo = 0, hi = 0;
            for (int j = 0; j < 6 && j < r; j++) if ((y >> j) & 1) lo ^= w->Dcol[j];
            for (int j = 0; j + 6 < r && j < 6; j++) if ((y >> j) & 1) hi ^= w->Dcol[j + 6];
            w->Dlo[y] = (uint16_t)lo; w->Dhi[y] = (uint16_t)hi;
        }
    }
    free(buf);
    fclose(f);
    /* optional planted form: drop the words it violates (for tests only) */
    if (plant_x) {
        uint64_t x = strtoull(plant_x, 0, 16);
        uint32_t M[MAXR]; int k = 0;
        char *tmp = strdup(plant_m), *tok = strtok(tmp, ",");
        while (tok && k < r) { M[k++] = (uint32_t)strtoul(tok, 0, 16); tok = strtok(NULL, ","); }
        if (k != r) die("plant: need r columns");
        uint32_t Mc[1 << MAXR]; Mc[0] = 0;
        for (uint32_t c = 1; c < (1u << r); c++) { int hb = 31 - __builtin_clz(c); Mc[c] = Mc[c ^ (1u << hb)] ^ M[hb]; }
        int m = 0;
        for (int i = 0; i < nwords; i++) {
            uint32_t y = Mc[W[i].c];
            uint32_t key = row_of(&W[i], x) ^ W[i].Dlo[y & 63] ^ W[i].Dhi[y >> 6];
            if (!is_bad(&W[i], key)) W[m++] = W[i];
        }
        printf("planted form: kept %d of %d condition words\n", m, nwords);
        nwords = m;
    }
    /* optional random subset of the conditions (for tests only) */
    if (keep_prob < 1.0) {
        int m = 0;
        for (int i = 0; i < nwords; i++) {
            unsigned long long hsh = (W[i].v ^ (keep_seed * 0x9E3779B97F4A7C15ULL)) * 0xBF58476D1CE4E5B9ULL;
            hsh ^= hsh >> 31; hsh *= 0x94D049BB133111EBULL; hsh ^= hsh >> 29;
            if ((double)(hsh >> 11) / 9007199254740992.0 < keep_prob) W[m++] = W[i];
        }
        printf("kept %d of %d condition words (p=%.3f, seed=%llu)\n", m, nwords, keep_prob, keep_seed);
        nwords = m;
    }
    /* group words */
    int nc = 1 << r;
    coset_start = calloc(nc, sizeof(int)); coset_len = calloc(nc, sizeof(int));
    for (int i = 0; i < nwords; i++) {
        if (i > 0 && W[i].c < W[i - 1].c) die("words not sorted by coset");
        if (coset_len[W[i].c] == 0) coset_start[W[i].c] = i;
        coset_len[W[i].c]++;
    }
    nfs = coset_len[0];
    fs_idx = malloc((nfs + 1) * sizeof(int));
    for (int i = 0; i < nfs; i++) fs_idx[i] = coset_start[0] + i;
    ZT = calloc(nZ > 0 ? nZ : 1, sizeof(*ZT));
    for (int z = 0; z < nZ; z++)
        for (int t = 0; t < 5; t++)
            for (int byte = 0; byte < 256; byte++) {
                uint64_t acc = 0;
                for (int bit = 0; bit < 8; bit++)
                    if ((byte >> bit) & 1) { int j = 8 * t + bit; if (j < a) acc ^= Zcols[(size_t)z * a + j]; }
                ZT[z][t][byte] = acc;
            }
}

/* ------------------------------------------------------------ stage 2 */
static uint64_t *Atab;        /* per coset 2^r bits, low-major layout by level */
static int words_per_coset;
static uint32_t *base;        /* per word: R_v x */
static uint32_t cur_diag;     /* diag of M when one_pos < 0 */
static int tab_done[MAXR];
static uint32_t col[MAXR];
static uint32_t Y[1 << MAXR];
static int *order_lvl[MAXR];  /* test order of s at each level */
static uint32_t *dens;        /* popcount of A_c */
static uint64_t cur_x;
static long long nodes[MAXR + 1], tests_cnt, sols_this, sols_total;
static FILE *solf;
static long long max_print = 100000;

static inline uint64_t xlate64(uint64_t m, uint32_t t) {
    if (t & 1)  m = ((m & 0x5555555555555555ULL) << 1)  | ((m >> 1)  & 0x5555555555555555ULL);
    if (t & 2)  m = ((m & 0x3333333333333333ULL) << 2)  | ((m >> 2)  & 0x3333333333333333ULL);
    if (t & 4)  m = ((m & 0x0F0F0F0F0F0F0F0FULL) << 4)  | ((m >> 4)  & 0x0F0F0F0F0F0F0F0FULL);
    if (t & 8)  m = ((m & 0x00FF00FF00FF00FFULL) << 8)  | ((m >> 8)  & 0x00FF00FF00FF00FFULL);
    if (t & 16) m = ((m & 0x0000FFFF0000FFFFULL) << 16) | ((m >> 16) & 0x0000FFFF0000FFFFULL);
    if (t & 32) m = (m << 32) | (m >> 32);
    return m;
}

static int cmp_dens_lvl;
static int cmp_s(const void *A, const void *B) {
    int s1 = *(const int *)A, s2 = *(const int *)B;
    uint32_t c1 = (1u << cmp_dens_lvl) | s1, c2 = (1u << cmp_dens_lvl) | s2;
    if (dens[c1] != dens[c2]) return dens[c1] < dens[c2] ? -1 : 1;
    return s1 - s2;
}

static void tabulate_level(int k) {
    int H = r - k - 1;
    uint32_t lowmask = (1u << (k + 1)) - 1;
    int ny = 1 << r;
    for (int s = 0; s < (1 << k); s++) {
        uint32_t c = (1u << k) | s;
        uint64_t *A = Atab + (size_t)c * words_per_coset;
        memset(A, 0, words_per_coset * sizeof(uint64_t));
        int st = coset_start[c], ln = coset_len[c];
        uint32_t cnt = 0;
        for (int y = 0; y < ny; y++) {
            int ok = 1;
            for (int i = 0; i < ln; i++) {
                const Word *w = &W[st + i];
                uint32_t key = base[st + i] ^ w->Dlo[y & 63] ^ w->Dhi[y >> 6];
                if (is_bad(w, key)) { ok = 0; break; }
            }
            if (ok) {
                uint32_t idx = ((y & lowmask) << H) | (y >> (k + 1));
                A[idx >> 6] |= 1ULL << (idx & 63);
                cnt++;
            }
        }
        dens[c] = cnt;
    }
    for (int s = 0; s < (1 << k); s++) order_lvl[k][s] = s;
    cmp_dens_lvl = k;
    qsort(order_lvl[k], 1 << k, sizeof(int), cmp_s);
    tab_done[k] = 1;
}

/* row of A_c (level k) for low pattern L, translated by t, ANDed into acc */
static inline int and_row(uint64_t *acc, int nw, int H, uint32_t c, uint32_t L, uint32_t t) {
    const uint64_t *A = Atab + (size_t)c * words_per_coset;
    uint64_t any = 0;
    if (H >= 6) {
        const uint64_t *row = A + (size_t)L * nw;
        uint32_t tw = t >> 6, tb = t & 63;
        for (int i = 0; i < nw; i++) { acc[i] &= xlate64(row[i ^ tw], tb); any |= acc[i]; }
    } else {
        int width = 1 << H;
        uint32_t bitpos = L << H;
        uint64_t m = (A[bitpos >> 6] >> (bitpos & 63));
        if (width < 64) m &= (1ULL << width) - 1;
        m = xlate64(m, t);
        acc[0] &= m; any = acc[0];
    }
    return any != 0;
}

static void record_solution(void) {
    sols_this++; sols_total++;
    if (solf && sols_total <= max_print) {
        fprintf(solf, "SOL x=%llx M=", (unsigned long long)cur_x);
        for (int i = 0; i < r; i++) fprintf(solf, "%x%s", col[i], i + 1 < r ? "," : "\n");
        fflush(solf);
    }
}

static void search(int k) {
    nodes[k]++;
    if (k == r) { record_solution(); return; }
    if (!tab_done[k]) tabulate_level(k);
    int H = r - k - 1;
    int nw = H >= 6 ? 1 << (H - 6) : 1;
    uint32_t lowmask = (1u << (k + 1)) - 1;
    uint32_t known = 0;
    for (int j = 0; j < k; j++) if ((col[j] >> k) & 1) known |= 1u << j;
    int ndiag = 1, dvals[2];
    int cons_bit = -1, cons_val = 0;   /* constraint on f */
    if (one_pos < 0) dvals[0] = (cur_diag >> k) & 1;
    else if (k < one_pos) { ndiag = 2; dvals[0] = 0; dvals[1] = 1; cons_bit = one_pos - k - 1; }
    else if (k == one_pos) { ndiag = 2; dvals[0] = 0; dvals[1] = 1; }
    else dvals[0] = ((col[one_pos] >> k) & 1) ^ ((hbits >> k) & 1);
    uint64_t acc[32];
    for (int di = 0; di < ndiag; di++) {
        uint32_t L = known | ((uint32_t)dvals[di] << k);
        int width = 1 << H;
        for (int i = 0; i < nw; i++) acc[i] = ~0ULL;
        if (width < 64) acc[0] = (1ULL << width) - 1;
        if (cons_bit >= 0) {
            cons_val = dvals[di] ^ ((hbits >> k) & 1);
            /* keep f with bit cons_bit == cons_val */
            for (int i = 0; i < nw; i++) {
                uint64_t keep = 0;
                for (int b = 0; b < 64 && b < width; b++) {
                    uint32_t f = (uint32_t)i * 64 + b;
                    if (((f >> cons_bit) & 1) == (uint32_t)cons_val) keep |= 1ULL << b;
                }
                acc[i] &= keep;
            }
        }
        int alive = 1;
        int ns = 1 << k;
        for (int ii = 0; ii < ns && alive; ii++) {
            int s = order_lvl[k][ii];
            uint32_t ys = Y[s];
            uint32_t c = (1u << k) | s;
            tests_cnt++;
            alive = and_row(acc, nw, H, c, (L ^ ys) & lowmask, ys >> (k + 1));
        }
        if (!alive) continue;
        for (int i = 0; i < nw; i++) {
            uint64_t m = acc[i];
            while (m) {
                int b = __builtin_ctzll(m);
                m &= m - 1;
                uint32_t fv = (uint32_t)i * 64 + b;
                col[k] = L | (fv << (k + 1));
                for (int s = 0; s < ns; s++) Y[ns | s] = col[k] ^ Y[s];
                search(k + 1);
            }
        }
    }
}

/* direct test of coset c with value y = M c: every word of the coset */
static inline int coset_ok_direct(uint32_t c, uint32_t y) {
    int st = coset_start[c], ln = coset_len[c];
    for (int i = 0; i < ln; i++) {
        const Word *w = &W[st + i];
        uint32_t key = base[st + i] ^ w->Dlo[y & 63] ^ w->Dhi[y >> 6];
        if (is_bad(w, key)) return 0;
    }
    return 1;
}

/* second program for the same stage: plain enumeration of the column values
   and direct tests, no tabulation and no bit-parallel filtering */
static void search_naive(int k) {
    nodes[k]++;
    if (k == r) { record_solution(); return; }
    int H = r - k - 1;
    uint32_t known = 0;
    for (int j = 0; j < k; j++) if ((col[j] >> k) & 1) known |= 1u << j;
    int ns = 1 << k;
    for (int dv = 0; dv < 2; dv++) {
        uint32_t d;
        if (one_pos < 0) { if (dv) break; d = (cur_diag >> k) & 1; }
        else if (k <= one_pos) d = dv;
        else { if (dv) break; d = ((col[one_pos] >> k) & 1) ^ ((hbits >> k) & 1); }
        for (uint32_t fv = 0; fv < (1u << H); fv++) {
            uint32_t y = known | (d << k) | (fv << (k + 1));
            if (one_pos >= 0 && k < one_pos && (((y >> one_pos) & 1) != (d ^ ((hbits >> k) & 1)))) continue;
            int ok = 1;
            for (int s = 0; s < ns && ok; s++) { tests_cnt++; ok = coset_ok_direct(ns | s, y ^ Y[s]); }
            if (!ok) continue;
            col[k] = y;
            for (int s = 0; s < ns; s++) Y[ns | s] = y ^ Y[s];
            search_naive(k + 1);
        }
    }
}

static void stage2(uint64_t x) {
    cur_x = x;
    for (int i = coset_len[0] ? coset_start[0] + coset_len[0] : 0; i < nwords; i++) base[i] = row_of(&W[i], x);
    /* words of coset 0 are never in later cosets; base for all others computed */
    cur_diag = 0;
    if (one_pos < 0)
        for (int i = 0; i < r; i++)
            cur_diag |= (uint32_t)(((hbits >> i) & 1) ^ parity64(diagQ[i] & x)) << i;
    for (int k = 0; k < r; k++) tab_done[k] = 0;
    Y[0] = 0;
    sols_this = 0;
    if (naive_mode) search_naive(0); else search(0);
}

/* ---- choice of the flag (order of the t'-basis), from sample first stages.
   For coset c the value y = M c lies on the hyperplane of (de):
     1 in wD:     c . y = c . diag(M)
     1 = t'_q:    (c + e_q) . y = c . h      (h_q := 0)
   rho_c = fraction of that hyperplane allowed by the words of c.  Greedy:
   the next basis vector b minimises sum_{s in span} log2 rho_{b+s}.      */
static void choose_order(uint64_t *reps, long long nreps, int K, const char *outpath) {
    int ny = 1 << r;
    double *L = calloc(ny, sizeof(double));
    int used = 0;
    for (long long i = 0; i < nreps && used < K; i++, used++) {
        uint64_t x = reps[(i * 7919) % nreps];
        for (int w = 0; w < nwords; w++) base[w] = row_of(&W[w], x);
        uint32_t dg = 0;
        if (one_pos < 0)
            for (int j = 0; j < r; j++) dg |= (uint32_t)(((hbits >> j) & 1) ^ parity64(diagQ[j] & x)) << j;
        uint32_t hq = hbits & ~(one_pos >= 0 ? (1u << one_pos) : 0u);
        for (uint32_t c = 1; c < (uint32_t)ny; c++) {
            uint32_t mask = one_pos < 0 ? c : (c ^ (1u << one_pos));
            int val = one_pos < 0 ? __builtin_parity(c & dg) : __builtin_parity(c & hq);
            long long good = 0, tot = 0;
            for (int y = 0; y < ny; y++) {
                if (__builtin_parity(y & mask) != val) continue;
                tot++;
                good += coset_ok_direct(c, y);
            }
            double rho = (good > 0 ? (double)good : 0.5) / (double)tot;
            L[c] += log2(rho);
        }
    }
    if (used == 0) { free(L); return; }
    uint8_t *inV = calloc(ny, 1);
    uint32_t *V = malloc(ny * sizeof(uint32_t));
    int nv = 1; V[0] = 0; inV[0] = 1;
    uint32_t basis[MAXR];
    for (int k = 0; k < r; k++) {
        double best = 1e300; uint32_t bb = 0;
        for (uint32_t b = 1; b < (uint32_t)ny; b++) {
            if (inV[b]) continue;
            double sc = 0;
            for (int s = 0; s < nv; s++) sc += L[b ^ V[s]];
            if (sc < best - 1e-9) { best = sc; bb = b; }
        }
        basis[k] = bb;
        for (int s = 0; s < nv; s++) { V[nv + s] = bb ^ V[s]; inV[bb ^ V[s]] = 1; }
        nv *= 2;
    }
    if (one_pos >= 0) {
        /* keep 1 = t'_q as a basis vector without changing the flag */
        uint32_t eq = 1u << one_pos;
        uint8_t *inS = calloc(ny, 1);
        int ns = 1; uint32_t *S = malloc(ny * sizeof(uint32_t)); S[0] = 0; inS[0] = 1;
        for (int k = 0; k < r; k++) {
            for (int s = 0; s < ns; s++) { S[ns + s] = basis[k] ^ S[s]; inS[basis[k] ^ S[s]] = 1; }
            ns *= 2;
            if (inS[eq]) { basis[k] = eq; break; }
        }
        free(inS); free(S);
    }
    FILE *f = fopen(outpath, "w");
    for (int k = 0; k < r; k++) fprintf(f, "%x%s", basis[k], k + 1 < r ? " " : "\n");
    double cum = 0;
    for (int k = 0; k < r; k++) {
        /* log2 of expected nodes after level k (sample average) */
        double sc = 0;
        uint32_t lim = 1u << (k + 1);
        (void)lim;
        cum += 0;
        (void)sc;
    }
    fclose(f);
    printf("order chosen from %d sample first stages: ", used);
    for (int k = 0; k < r; k++) printf("%x ", basis[k]);
    printf("\n");
    free(L); free(inV); free(V);
}

/* brute force over every x and every M (small cases only) */
static long long brute_force(void) {
    int nfree = 0;
    int fi[200], fj[200];
    for (int i = 0; i < r; i++)
        for (int j = i; j < r; j++) {
            int isfree;
            if (one_pos < 0) isfree = (i != j);
            else isfree = (i == j) || (i != one_pos && j != one_pos);
            if (isfree) { fi[nfree] = i; fj[nfree] = j; nfree++; }
        }
    printf("brute force over 2^%d x 2^%d forms\n", a, nfree);
    if (a + nfree > 40) die("too large for brute force");
    long long count = 0;
    uint32_t Mc[1 << MAXR];
    for (uint64_t x = 0; x < (1ULL << a); x++) {
        for (int i = coset_len[0] ? 0 : 0; i < nwords; i++) base[i] = row_of(&W[i], x);
        int ok0 = 1;
        for (int i = 0; i < coset_len[0] && ok0; i++) if (is_bad(&W[coset_start[0] + i], base[coset_start[0] + i])) ok0 = 0;
        if (!ok0) continue;
        uint32_t dg = 0;
        for (int i = 0; i < r; i++) dg |= (uint32_t)(((hbits >> i) & 1) ^ parity64(diagQ[i] & x)) << i;
        for (uint64_t m = 0; m < (1ULL << nfree); m++) {
            uint32_t M[MAXR] = {0};
            for (int t = 0; t < nfree; t++)
                if ((m >> t) & 1) { M[fi[t]] |= 1u << fj[t]; M[fj[t]] |= 1u << fi[t]; }
            if (one_pos < 0) { for (int i = 0; i < r; i++) if ((dg >> i) & 1) M[i] |= 1u << i; }
            else for (int i = 0; i < r; i++) if (i != one_pos) {
                uint32_t b = ((M[i] >> i) & 1) ^ ((hbits >> i) & 1);
                if (b) { M[i] |= 1u << one_pos; M[one_pos] |= 1u << i; }
            }
            Mc[0] = 0;
            int ok = 1;
            for (uint32_t c = 1; c < (1u << r) && ok; c++) {
                int hb = 31 - __builtin_clz(c);
                Mc[c] = Mc[c ^ (1u << hb)] ^ M[hb];
                ok = coset_ok_direct(c, Mc[c]);
            }
            if (ok) count++;
        }
    }
    return count;
}

/* ------------------------------------------------------------ main */
int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage\n"); return 1; }
    int nosym = 0, stage1only = 0, brute = 0, choose_k = 0;
    const char *orderout = NULL;
    const char *evalx = NULL, *evalm = NULL;
    long long maxreps = -1, sample = -1;
    unsigned long long seed = 1;
    const char *dumpfs = NULL, *solpath = NULL;
    for (int i = 2; i < argc; i++) {
        if (!strcmp(argv[i], "-nosym")) nosym = 1;
        else if (!strcmp(argv[i], "-stage1only")) stage1only = 1;
        else if (!strcmp(argv[i], "-maxreps")) maxreps = atoll(argv[++i]);
        else if (!strcmp(argv[i], "-sample")) sample = atoll(argv[++i]);
        else if (!strcmp(argv[i], "-seed")) seed = strtoull(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "-dumpfs")) dumpfs = argv[++i];
        else if (!strcmp(argv[i], "-sols")) solpath = argv[++i];
        else if (!strcmp(argv[i], "-naive")) naive_mode = 1;
        else if (!strcmp(argv[i], "-eval")) { evalx = argv[++i]; evalm = argv[++i]; }
        else if (!strcmp(argv[i], "-plant")) { plant_x = argv[++i]; plant_m = argv[++i]; }
        else if (!strcmp(argv[i], "-choose")) { choose_k = atoi(argv[++i]); orderout = argv[++i]; }
        else if (!strcmp(argv[i], "-brute")) brute = 1;
        else if (!strcmp(argv[i], "-keep")) keep_prob = atof(argv[++i]);
        else if (!strcmp(argv[i], "-kseed")) keep_seed = strtoull(argv[++i], 0, 10);
        else die("unknown option");
    }
    double t0 = now();
    read_class(argv[1]);
    if (evalx) {
        /* verdict of every condition word for the form (x, M) */
        uint64_t x = strtoull(evalx, 0, 16);
        uint32_t M[MAXR]; int k = 0;
        char *tmp = strdup(evalm), *tok = strtok(tmp, ",");
        while (tok && k < r) { M[k++] = (uint32_t)strtoul(tok, 0, 16); tok = strtok(NULL, ","); }
        if (k != r) die("eval: need r columns");
        uint32_t Mc[1 << MAXR]; Mc[0] = 0;
        for (uint32_t c = 1; c < (1u << r); c++) { int hb = 31 - __builtin_clz(c); Mc[c] = Mc[c ^ (1u << hb)] ^ M[hb]; }
        for (int i = 0; i < nwords; i++) {
            const Word *w = &W[i];
            uint32_t y = Mc[w->c];
            uint32_t key = row_of(w, x) ^ w->Dlo[y & 63] ^ w->Dhi[y >> 6];
            printf("V %llx %d\n", (unsigned long long)w->v, is_bad(w, key));
        }
        return 0;
    }
    if (brute) {
        base = calloc(nwords, sizeof(uint32_t));
        long long cnt = brute_force();
        printf("BRUTE %s solutions=%lld time=%.1f\n", argv[1], cnt, now() - t0);
        return 0;
    }
    printf("class %s: n=%d r=%d p=%d a=%d one_pos=%d words=%d (first stage %d) |Z|=%d dimN_S=%d\n",
           argv[1], n, r, p, a, one_pos, nwords, nfs, nZ, dimNS);
    /* ---- stage 1 */
    int *ord = malloc((nfs + 1) * sizeof(int));
    for (int i = 0; i < nfs; i++) ord[i] = fs_idx[i];
    uint64_t total = 1ULL << a;
    long long nsol1 = 0, nreps = 0, orbit_sum = 0;
    size_t cap = 1024; uint64_t *reps = malloc(cap * sizeof(uint64_t)); long long *osz = malloc(cap * sizeof(long long));
    FILE *df = dumpfs ? fopen(dumpfs, "w") : NULL;
    for (uint64_t x = 0; x < total; x++) {
        int ok = 1;
        for (int i = 0; i < nfs; i++) {
            const Word *w = &W[ord[i]];
            if (is_bad(w, row_of(w, x))) {
                ok = 0;
                if (i > 0) { int t = ord[i]; ord[i] = ord[i - 1]; ord[i - 1] = t; }
                break;
            }
        }
        if (!ok) continue;
        nsol1++;
        if (df) fprintf(df, "%llx\n", (unsigned long long)x);
        int isrep = 1; long long stab = 0;
        if (!nosym) {
            for (int z = 0; z < nZ; z++) {
                uint64_t y = zapply(z, x);
                if (y < x) { isrep = 0; break; }
                if (y == x) stab++;
            }
        }
        if (!isrep) continue;
        if ((size_t)nreps == cap) { cap *= 2; reps = realloc(reps, cap * sizeof(uint64_t)); osz = realloc(osz, cap * sizeof(long long)); }
        reps[nreps] = x;
        osz[nreps] = nosym ? 1 : (nZ / stab);
        if (!nosym && nZ % stab) die("stabiliser does not divide |Z|");
        orbit_sum += osz[nreps];
        nreps++;
    }
    if (df) fclose(df);
    double t1 = now();
    printf("stage1: assignments=2^%d satisfying=%lld representatives=%lld orbit-size-sum=%lld %s  (%.1fs)\n",
           a, nsol1, nreps, orbit_sum,
           nosym ? "(no symmetry)" : (orbit_sum == nsol1 ? "OK" : "MISMATCH"), t1 - t0);
    if (!nosym && orbit_sum != nsol1) die("orbit sizes do not add up");
    if (stage1only) return 0;
    /* ---- stage 2 */
    words_per_coset = (1 << r) / 64; if (words_per_coset < 1) words_per_coset = 1;
    Atab = calloc((size_t)(1 << r) * words_per_coset, sizeof(uint64_t));
    base = calloc(nwords, sizeof(uint32_t));
    if (choose_k > 0) {
        if (nreps == 0) { printf("no first-stage assignment; no order needed\n"); return 0; }
        choose_order(reps, nreps, choose_k, orderout);
        return 0;
    }
    dens = calloc(1 << r, sizeof(uint32_t));
    for (int k = 0; k < r; k++) order_lvl[k] = malloc(sizeof(int) << k);
    if (solpath) solf = fopen(solpath, "w");
    long long todo = nreps;
    if (maxreps >= 0 && maxreps < todo) todo = maxreps;
    /* optional random sample of representatives (for time estimates) */
    if (sample >= 0 && sample < nreps) {
        unsigned long long st = seed * 6364136223846793005ULL + 1442695040888963407ULL;
        for (long long i = 0; i < sample; i++) {
            st = st * 6364136223846793005ULL + 1442695040888963407ULL;
            long long j = i + (long long)((st >> 33) % (unsigned long long)(nreps - i));
            uint64_t t = reps[i]; reps[i] = reps[j]; reps[j] = t;
            long long u = osz[i]; osz[i] = osz[j]; osz[j] = u;
        }
        todo = sample;
    }
    long long weighted = 0, reps_with_sol = 0;
    for (long long i = 0; i < todo; i++) {
        stage2(reps[i]);
        if (sols_this) { reps_with_sol++; weighted += sols_this * osz[i]; }
        if (solf && sols_this) { fprintf(solf, "REP x=%llx orbit=%lld sols=%lld\n", (unsigned long long)reps[i], osz[i], sols_this); fflush(solf); }
    }
    double t2 = now();
    printf("stage2: processed=%lld of %lld  solutions(at reps)=%lld  reps-with-solutions=%lld  solutions-times-orbit=%lld  (%.1fs)\n",
           todo, nreps, sols_total, reps_with_sol, weighted, t2 - t1);
    printf("nodes per level:");
    for (int k = 0; k <= r; k++) printf(" %lld", nodes[k]);
    printf("\ntests=%lld\n", tests_cnt);
    printf("RESULT %s solutions=%lld complete=%s time=%.1f\n", argv[1], sols_total,
           todo == nreps ? "yes" : "no", t2 - t0);
    if (solf) fclose(solf);
    return 0;
}
