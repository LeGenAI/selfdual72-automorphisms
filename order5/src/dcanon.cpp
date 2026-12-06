// dcanon.cpp
//
// Canonical form and automorphism group order of binary [56,21] codes D (the residual codes of the order-5 search),
// for the census of inequivalent forced residuals.
//
// Input: lines "TAG g_1 ... g_21" (the last 21 fields are generators, 56-bit hex, bit i = coordinate i).
// Output: lines "TAG KEY AUT W" where KEY is the reduced row echelon form (21 hex rows joined by '.') of D relabelled by
// the canonical labelling of the bipartite graph {coordinates} + {words of weight 16} (incidence), AUT = |Aut(D)| and
// W = number of weight-16 words.  The weight-16 words must span D (checked); the key is then a complete invariant of D
// up to coordinate permutations, without hashing.
//
// Build: clang++ -O3 -std=c++17 -I/opt/homebrew/include/nauty dcanon.cpp
//        /opt/homebrew/lib/libnauty.a -o dcanon

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

extern "C" {
#include "nausparse.h"
}

static std::vector<uint64_t> rref(std::vector<uint64_t> rows) {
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

int main(int argc, char** argv) {
    if (argc < 3) { fprintf(stderr, "usage: dcanon IN.txt OUT.txt\n"); return 1; }
    FILE* fi = fopen(argv[1], "r");
    FILE* fo = fopen(argv[2], "w");
    if (!fi || !fo) { fprintf(stderr, "cannot open files\n"); return 1; }
    char* buf = nullptr; size_t cap = 0; ssize_t len;
    long long done = 0;
    const int NC = 56;
    while ((len = getline(&buf, &cap, fi)) > 0) {
        std::vector<std::string> tok;
        char* save = nullptr;
        for (char* t = strtok_r(buf, " \t\n", &save); t; t = strtok_r(nullptr, " \t\n", &save)) tok.push_back(t);
        if (tok.size() < 22) continue;
        std::string tag = tok[0];
        for (size_t i = 1; i + 21 < tok.size(); i++) tag += "_" + tok[i];
        std::vector<uint64_t> gens;
        for (size_t i = tok.size() - 21; i < tok.size(); i++) gens.push_back(strtoull(tok[i].c_str(), nullptr, 16));
        std::vector<uint64_t> basis = rref(gens);
        if (basis.size() != 21) { fprintf(stderr, "%s: rank %zu\n", tag.c_str(), basis.size()); return 1; }
        // weight-16 words
        std::vector<uint64_t> W;
        uint64_t w = 0;
        for (uint64_t i = 1; i < (1ULL << 21); i++) { w ^= basis[__builtin_ctzll(i)]; if (__builtin_popcountll(w) == 16) W.push_back(w); }
        if (rref(W).size() != 21) { fprintf(stderr, "%s: weight-16 words do not span D\n", tag.c_str()); return 1; }
        int nv = NC + (int)W.size();
        size_t ne = 2 * W.size() * 16;
        SG_DECL(sg); SG_DECL(cg);
        SG_ALLOC(sg, nv, ne, "malloc");
        sg.nv = nv; sg.nde = ne;
        // degrees
        std::vector<int> deg(nv, 0);
        for (size_t t = 0; t < W.size(); t++) { deg[NC + t] = 16; for (uint64_t x = W[t]; x; x &= x - 1) deg[__builtin_ctzll(x)]++; }
        size_t pos = 0;
        for (int v = 0; v < nv; v++) { sg.v[v] = pos; sg.d[v] = deg[v]; pos += deg[v]; }
        std::vector<size_t> fill(nv, 0);
        for (size_t t = 0; t < W.size(); t++) {
            int u = NC + (int)t;
            for (uint64_t x = W[t]; x; x &= x - 1) {
                int c = __builtin_ctzll(x);
                sg.e[sg.v[u] + fill[u]++] = c;
                sg.e[sg.v[c] + fill[c]++] = u;
            }
        }
        std::vector<int> lab(nv), ptn(nv), orbits(nv);
        for (int v = 0; v < nv; v++) { lab[v] = v; ptn[v] = 1; }
        ptn[NC - 1] = 0; ptn[nv - 1] = 0;
        DEFAULTOPTIONS_SPARSEGRAPH(options);
        options.getcanon = TRUE;
        options.defaultptn = FALSE;
        statsblk stats;
        sparsenauty(&sg, lab.data(), ptn.data(), orbits.data(), &options, &stats, &cg);
        int inv[NC];
        for (int i = 0; i < NC; i++) inv[lab[i]] = i;
        std::vector<uint64_t> rel;
        for (uint64_t g : basis) { uint64_t r = 0; for (uint64_t x = g; x; x &= x - 1) r |= 1ULL << inv[__builtin_ctzll(x)]; rel.push_back(r); }
        rel = rref(rel);
        double aut = std::round((double)(stats.grpsize1 * std::pow(10.0L, (long double)stats.grpsize2)));
        fprintf(fo, "%s ", tag.c_str());
        for (size_t i = 0; i < rel.size(); i++) fprintf(fo, "%s%014llx", i ? "." : "", (unsigned long long)rel[i]);
        fprintf(fo, " %.0f %zu\n", aut, W.size());
        SG_FREE(sg); SG_FREE(cg);
        if (++done % 5000 == 0) { fflush(fo); fprintf(stderr, "[dcanon] %lld\n", done); }
    }
    free(buf);
    fclose(fi); fclose(fo);
    printf("dcanon: %lld codes -> %s\n", done, argv[2]);
    return 0;
}
