/* codecheck.c -- direct weight computations, independent of the conditions.
 *
 * Mode "weights":  codecheck weights N K   then K lines "hi lo" (hex, a row of
 *   length N <= 128 as two 64-bit halves: bits 0..63 in lo, 64..127 in hi).
 *   Lists all 2^K codewords (Gray code) and prints the weight distribution.
 *
 * Mode "over":     codecheck over n K   then K lines "hex" (basis of D, n <= 64),
 *   then a line "m" and m lines "v s0" (hex).  For each pair prints
 *   min over s in s0 + D of wt(s) + wt(s xor v), i.e. the minimum weight of the
 *   words (s | s+v) of the length-2n code lying over v.
 * Compile: cc -O3 -o codecheck codecheck.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage\n"); return 1; }
    int N = atoi(argv[2]), K = atoi(argv[3]);
    if (!strcmp(argv[1], "weights")) {
        uint64_t *hi = malloc(K * 8), *lo = malloc(K * 8);
        for (int i = 0; i < K; i++) {
            unsigned long long h, l;
            if (scanf("%llx %llx", &h, &l) != 2) return 2;
            hi[i] = h; lo[i] = l;
        }
        long long dist[129] = {0};
        uint64_t ch = 0, cl = 0;
        dist[0]++;
        uint64_t total = 1ULL << K;
        for (uint64_t g = 1; g < total; g++) {
            int j = __builtin_ctzll(g);
            ch ^= hi[j]; cl ^= lo[j];
            dist[__builtin_popcountll(ch) + __builtin_popcountll(cl)]++;
        }
        for (int w = 0; w <= N; w++) if (dist[w]) printf("%d %lld\n", w, dist[w]);
        return 0;
    }
    if (!strcmp(argv[1], "over")) {
        int n = N;
        (void)n;
        uint64_t *b = malloc(K * 8);
        for (int i = 0; i < K; i++) { unsigned long long t; if (scanf("%llx", &t) != 1) return 2; b[i] = t; }
        uint64_t sz = 1ULL << K;
        uint64_t *words = malloc(sz * 8);
        words[0] = 0;
        uint64_t cur = 0;
        for (uint64_t g = 1; g < sz; g++) { cur ^= b[__builtin_ctzll(g)]; words[g] = cur; }
        int m;
        if (scanf("%d", &m) != 1) return 2;
        for (int q = 0; q < m; q++) {
            unsigned long long v, s0;
            if (scanf("%llx %llx", &v, &s0) != 2) return 2;
            int best = 1000;
            for (uint64_t g = 0; g < sz; g++) {
                uint64_t s = s0 ^ words[g];
                int w = __builtin_popcountll(s) + __builtin_popcountll(s ^ v);
                if (w < best) best = w;
            }
            printf("%d\n", best);
        }
        return 0;
    }
    return 1;
}
