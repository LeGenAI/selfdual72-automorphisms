// Deduplicating collector for the random phase (cpp/hermitian_universal_census.cpp, mode random).
//
// Reads fixed-length records  key[16] aut(u32 LE) d(u8) G[k*n]  from stdin (several workers share
// one pipe), keeps the 128-bit keys in an open-addressing table, appends every new class to
// DIR/classes.bin and tracks the covered mass  sum |Mon_n| / |Aut|  against the exact target.
// An existing DIR/classes.bin is loaded first, so a run can be stopped and resumed.
// Every --report seconds one JSON line goes to DIR/progress.jsonl and stdout; the run ends when the
// coverage reaches --stop, after --max-seconds, or on SIGTERM/SIGINT, and writes DIR/summary.json.
//
// Build: c++ -O3 -std=c++17 random_collector.cpp -o random_collector
// Usage: random_collector --reclen 93 --mon M --target T --out DIR [--stop 0.99] [--max-seconds S]
//                         [--log2cap 28] [--report 60] [--keep-min-d D] [--keep-min-aut A]
// With --keep-min-d/--keep-min-aut only records with d >= D or |Aut| >= A are written (all keys are still
// deduplicated in memory); a resumed run then only knows the written keys.
#include <cerrno>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <map>
#include <string>
#include <vector>
#include <sys/stat.h>
#include <unistd.h>

typedef unsigned __int128 u128;

// 256-bit unsigned integers (four 64-bit limbs, little endian): masses exceed 2^128 at length 24 over GF(4)
struct U256 {
    uint64_t w[4] = {0, 0, 0, 0};
    void add(u128 x) {
        u128 c = x;
        for (int i = 0; i < 4 && c; i++) {
            u128 t = (u128)w[i] + (uint64_t)c;
            w[i] = (uint64_t)t;
            c = (c >> 64) + (t >> 64);
        }
        if (c) { fprintf(stderr, "U256 overflow\n"); exit(8); }
    }
    void mul_add(uint64_t m, uint64_t a) {
        u128 c = a;
        for (int i = 0; i < 4; i++) {
            u128 t = (u128)w[i] * m + c;
            w[i] = (uint64_t)t;
            c = t >> 64;
        }
        if (c) { fprintf(stderr, "U256 overflow\n"); exit(8); }
    }
    uint64_t divmod(uint64_t d) {
        u128 r = 0;
        for (int i = 3; i >= 0; i--) {
            u128 cur = (r << 64) | w[i];
            w[i] = (uint64_t)(cur / d);
            r = cur % d;
        }
        return (uint64_t)r;
    }
    bool zero() const { return !(w[0] | w[1] | w[2] | w[3]); }
    int cmp(const U256 &o) const {
        for (int i = 3; i >= 0; i--) if (w[i] != o.w[i]) return w[i] < o.w[i] ? -1 : 1;
        return 0;
    }
    U256 sub(const U256 &o) const {
        U256 r;
        uint64_t borrow = 0;
        for (int i = 0; i < 4; i++) {
            u128 a = (u128)w[i], b = (u128)o.w[i] + borrow;
            r.w[i] = (uint64_t)(a - b);
            borrow = a < b;
        }
        return r;
    }
    long double ld() const {
        long double v = 0;
        for (int i = 3; i >= 0; i--) v = v * 18446744073709551616.0L + (long double)w[i];
        return v;
    }
};

static U256 parse_u256(const char *s) {
    U256 v;
    for (; *s; s++) {
        if (*s < '0' || *s > '9') { fprintf(stderr, "bad integer\n"); exit(2); }
        v.mul_add(10, (uint64_t)(*s - '0'));
    }
    return v;
}

static std::string u256_str(U256 v) {
    if (v.zero()) return "0";
    std::string s;
    while (!v.zero()) s.push_back('0' + (int)v.divmod(10));
    return std::string(s.rbegin(), s.rend());
}

static u128 parse_u128(const char *s) {
    u128 v = 0;
    for (; *s; s++) {
        if (*s < '0' || *s > '9') { fprintf(stderr, "bad integer\n"); exit(2); }
        v = v * 10 + (unsigned)(*s - '0');
    }
    return v;
}

static volatile sig_atomic_t g_stop = 0;
static void on_signal(int) { g_stop = 1; }

struct Table {
    std::vector<uint64_t> a, b;
    uint64_t mask = 0, count = 0;
    explicit Table(int log2cap) : a(1ULL << log2cap, 0), b(1ULL << log2cap, 0), mask((1ULL << log2cap) - 1) {}
    // true if inserted (new)
    bool insert(const unsigned char *key) {
        uint64_t x, y;
        memcpy(&x, key, 8);
        memcpy(&y, key + 8, 8);
        if (!x && !y) { fprintf(stderr, "zero key\n"); exit(3); }
        for (uint64_t i = x & mask;; i = (i + 1) & mask) {
            if (!a[i] && !b[i]) {
                a[i] = x; b[i] = y;
                if (++count * 10 > (mask + 1) * 8) { fprintf(stderr, "table over 80%% full\n"); exit(4); }
                return true;
            }
            if (a[i] == x && b[i] == y) return false;
        }
    }
};

int main(int argc, char **argv) {
    int reclen = 0, log2cap = 28, keep_min_d = 0;
    long long keep_min_aut = 0;
    double stop = 0.99, max_seconds = 1e18, report = 60;
    const char *mon_s = nullptr, *target_s = nullptr, *dir = nullptr;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--reclen")) reclen = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--mon")) mon_s = argv[++i];
        else if (!strcmp(argv[i], "--target")) target_s = argv[++i];
        else if (!strcmp(argv[i], "--out")) dir = argv[++i];
        else if (!strcmp(argv[i], "--stop")) stop = atof(argv[++i]);
        else if (!strcmp(argv[i], "--max-seconds")) max_seconds = atof(argv[++i]);
        else if (!strcmp(argv[i], "--log2cap")) log2cap = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--report")) report = atof(argv[++i]);
        else if (!strcmp(argv[i], "--keep-min-d")) keep_min_d = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--keep-min-aut")) keep_min_aut = atoll(argv[++i]);
        else { fprintf(stderr, "unknown arg %s\n", argv[i]); return 2; }
    }
    if (reclen < 22 || !mon_s || !target_s || !dir) { fprintf(stderr, "missing arguments\n"); return 2; }
    const u128 mon = parse_u128(mon_s);
    const U256 target = parse_u256(target_s);
    struct sigaction sa;
    memset(&sa, 0, sizeof sa);
    sa.sa_handler = on_signal;
    sigaction(SIGTERM, &sa, nullptr);
    sigaction(SIGINT, &sa, nullptr);
    signal(SIGPIPE, SIG_IGN);

    Table tab(log2cap);
    U256 found;
    std::map<uint32_t, uint64_t> auts;
    uint64_t dist[256] = {0};
    std::vector<unsigned char> rec(reclen);
    auto account = [&](const unsigned char *r) {
        uint32_t au;
        memcpy(&au, r + 16, 4);
        if (!au || mon % au) { fprintf(stderr, "automorphism order %u does not divide |Mon|\n", au); exit(5); }
        found.add(mon / au);
        auts[au]++;
        dist[r[20]]++;
    };

    std::string binpath = std::string(dir) + "/classes.bin";
    uint64_t loaded = 0;
    if (FILE *f = fopen(binpath.c_str(), "rb")) {
        while (fread(rec.data(), 1, reclen, f) == (size_t)reclen) {
            if (tab.insert(rec.data())) { account(rec.data()); loaded++; }
        }
        fclose(f);
        struct stat st;
        if (!stat(binpath.c_str(), &st) && st.st_size % reclen) {
            if (truncate(binpath.c_str(), st.st_size - st.st_size % reclen)) { perror("truncate"); return 6; }
        }
    }
    FILE *fo = fopen(binpath.c_str(), "ab");
    if (!fo) { perror("classes.bin"); return 6; }
    static char obuf[1 << 22];
    setvbuf(fo, obuf, _IOFBF, sizeof obuf);
    FILE *fp = fopen((std::string(dir) + "/progress.jsonl").c_str(), "a");

    const time_t t0 = time(nullptr);
    time_t last = t0;
    uint64_t records_in = 0, interval_in = 0, interval_new = 0;
    auto coverage = [&]() { return found.cmp(target) == 0 ? 1.0 : (double)(found.ld() / target.ld()); };
    auto progress = [&](bool final_line) {
        fflush(fo);
        char line[1024];
        snprintf(line, sizeof line,
                 "{\"t_min\": %.1f, \"classes\": %llu, \"coverage\": %.10f, \"found_mass\": \"%s\", \"target_ge3\": \"%s\", "
                 "\"records_in\": %llu, \"interval_new_fraction\": %.6f, \"loaded_at_start\": %llu%s}\n",
                 difftime(time(nullptr), t0) / 60.0, (unsigned long long)tab.count, coverage(), u256_str(found).c_str(),
                 u256_str(target).c_str(), (unsigned long long)records_in,
                 interval_in ? (double)interval_new / (double)interval_in : 0.0, (unsigned long long)loaded,
                 final_line ? ", \"final\": true" : "");
        fputs(line, fp);
        fflush(fp);
        fputs(line, stdout);
        fflush(stdout);
        interval_in = interval_new = 0;
    };
    progress(false);

    size_t have = 0;
    while (!g_stop && coverage() < stop) {
        ssize_t r = read(0, rec.data() + have, reclen - have);
        if (r < 0) { if (errno == EINTR) continue; perror("read"); break; }
        if (r == 0) break;
        have += (size_t)r;
        if (have == (size_t)reclen) {
            have = 0;
            records_in++; interval_in++;
            if (tab.insert(rec.data())) {
                account(rec.data());
                interval_new++;
                uint32_t au;
                memcpy(&au, rec.data() + 16, 4);
                bool keep = (!keep_min_d && !keep_min_aut) || (keep_min_d && rec[20] >= keep_min_d) || (keep_min_aut && au >= keep_min_aut);
                if (keep && fwrite(rec.data(), 1, reclen, fo) != (size_t)reclen) { perror("write"); return 6; }
            }
        }
        time_t now = time(nullptr);
        if (difftime(now, last) >= report) { last = now; progress(false); }
        if (difftime(now, t0) >= max_seconds) break;
    }
    progress(true);
    fclose(fo);
    fclose(fp);

    FILE *fs = fopen((std::string(dir) + "/summary.json").c_str(), "w");
    fprintf(fs, "{\n \"classes_found_ge3\": %llu,\n \"found_mass\": \"%s\",\n \"target_ge3\": \"%s\",\n \"residual_mass\": \"%s\",\n"
                " \"coverage\": %.12f,\n \"records_in_this_run\": %llu,\n \"aut_distribution\": {",
            (unsigned long long)tab.count, u256_str(found).c_str(), u256_str(target).c_str(),
            u256_str(target.cmp(found) >= 0 ? target.sub(found) : U256()).c_str(), coverage(), (unsigned long long)records_in);
    bool first = true;
    for (auto &kv : auts) { fprintf(fs, "%s\"%u\": %llu", first ? "" : ", ", kv.first, (unsigned long long)kv.second); first = false; }
    fprintf(fs, "},\n \"distance_distribution\": {");
    first = true;
    for (int d = 0; d < 256; d++)
        if (dist[d]) { fprintf(fs, "%s\"%d\": %llu", first ? "" : ", ", d, (unsigned long long)dist[d]); first = false; }
    fprintf(fs, "}\n}\n");
    fclose(fs);
    if (found.cmp(target) > 0) { fprintf(stderr, "found mass exceeds target\n"); return 7; }
    return 0;
}
