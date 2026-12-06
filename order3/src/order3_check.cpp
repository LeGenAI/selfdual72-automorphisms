#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

using u32 = uint32_t;
using u64 = uint64_t;

namespace {

constexpr int N = 24;
constexpr u32 ALL24 = (u32(1) << N) - 1;

int pc(u32 x) { return __builtin_popcount(x); }
int bit(u32 x) { return __builtin_ctz(x); }

u32 compact_even_bits(u64 x) {
  x &= 0x5555555555555555ULL;
  x = (x | (x >> 1)) & 0x3333333333333333ULL;
  x = (x | (x >> 2)) & 0x0f0f0f0f0f0f0f0fULL;
  x = (x | (x >> 4)) & 0x00ff00ff00ff00ffULL;
  x = (x | (x >> 8)) & 0x0000ffff0000ffffULL;
  x = (x | (x >> 16)) & 0x00000000ffffffffULL;
  return u32(x);
}

u32 support_of(u64 packed) {
  return compact_even_bits(packed | (packed >> 1)) & ALL24;
}

u64 pack_row(const std::array<unsigned char, N>& row) {
  u64 x = 0;
  for (int i = 0; i < N; ++i) x |= u64(row[i]) << (2 * i);
  return x;
}

u64 mul_w(u64 packed) {
  // On a two-bit symbol ab (integer 0..3), multiplication by w is
  // 0->0, 1->2, 2->3, 3->1.
  constexpr u64 EVEN = 0x5555555555555555ULL;
  u64 a = packed & EVEN;
  u64 b = (packed >> 1) & EVEN;
  u64 out_a = b;
  u64 out_b = a ^ b;
  return out_a | (out_b << 1);
}

struct TemplateGolay {
  std::vector<u32> octads;
  std::vector<u32> dodecads;
  u32 root_octad = 0;
  std::array<int, 8> rcoord{};
  std::array<int, 16> xcoord{};

  TemplateGolay() { build(); }

  void build() {
    // The cyclic [23,12,7] Golay code with
    // g=x^11+x^9+x^7+x^6+x^5+x+1, extended by an overall parity bit.
    constexpr u32 g = (u32(1) << 11) | (u32(1) << 9) | (u32(1) << 7) |
                      (u32(1) << 6) | (u32(1) << 5) | (u32(1) << 1) | 1;
    std::array<u32, 12> rows{};
    for (int i = 0; i < 12; ++i) {
      u32 v = g << i;
      if (pc(v) & 1) v |= u32(1) << 23;
      rows[i] = v;
    }
    for (u32 a = 0; a < (u32(1) << 12); ++a) {
      u32 v = 0;
      for (int i = 0; i < 12; ++i)
        if ((a >> i) & 1) v ^= rows[i];
      int w = pc(v);
      if (w == 8) octads.push_back(v);
      if (w == 12) dodecads.push_back(v);
    }
    if (octads.size() != 759 || dodecads.size() != 2576)
      throw std::runtime_error("internal Golay construction failed");
    root_octad = octads.front();
    int ir = 0, ix = 0;
    for (int i = 0; i < N; ++i) {
      if ((root_octad >> i) & 1) rcoord[ir++] = i;
      else xcoord[ix++] = i;
    }
  }
};

struct Restrictions {
  std::vector<unsigned char> forbidden8;
  std::vector<unsigned char> forbidden12;
  size_t s8_count = 0, s10_count = 0, s12_count = 0;

  Restrictions() : forbidden8(size_t(1) << N, 0),
                   forbidden12(size_t(1) << N, 0) {}

  void build(const std::array<u64, 12>& rows) {
    std::array<u64, 24> basis{};
    for (int i = 0; i < 12; ++i) {
      basis[2 * i] = rows[i];
      basis[2 * i + 1] = mul_w(rows[i]);
    }
    std::vector<u32> s8, s10, s12;
    s8.reserve(200000);
    s10.reserve(1000000);
    s12.reserve(3000000);
    u64 word = 0;
    constexpr u32 TOTAL = u32(1) << 24;
    for (u32 i = 1; i < TOTAL; ++i) {
      word ^= basis[__builtin_ctz(i)];
      u32 s = support_of(word);
      int w = pc(s);
      if (w == 8) s8.push_back(s);
      else if (w == 10) s10.push_back(s);
      else if (w == 12) s12.push_back(s);
    }
    auto unique = [](std::vector<u32>& v) {
      std::sort(v.begin(), v.end());
      v.erase(std::unique(v.begin(), v.end()), v.end());
    };
    unique(s8); unique(s10); unique(s12);
    s8_count = s8.size(); s10_count = s10.size(); s12_count = s12.size();

    for (u32 t : s8) {
      forbidden8[t] = 1;
      u32 outside = ALL24 ^ t;
      for (u32 a = t; a; a &= a - 1) {
        u32 ai = a & -a;
        for (u32 b = outside; b; b &= b - 1)
          forbidden8[t ^ ai ^ (b & -b)] = 1;
      }
    }
    for (u32 t : s10) {
      for (u32 a = t; a; a &= a - 1) {
        u32 ai = a & -a;
        u32 rest = t ^ ai;
        for (u32 b = rest; b; b &= b - 1)
          forbidden8[t ^ ai ^ (b & -b)] = 1;
      }
    }
    for (u32 t : s12) forbidden12[t] = 1;
  }
};

struct Constraint {
  uint16_t xmask = 0;
  uint8_t rmask = 0;
  u32 rimage = 0;
  u32 ximage = 0;
  uint8_t remaining = 0;
};

struct Search {
  const TemplateGolay& tg;
  Restrictions& restrictions;
  std::vector<Constraint> cons;
  std::array<std::vector<int>, 16> adjacency;
  std::array<int, 16> mapped{};
  uint16_t assigned = 0;
  u32 used_targets = 0;
  u32 x_target_mask = 0;
  std::array<int, 16> last_count{};
  u64 nab = 0, nabc = 0, nodes = 0;
  const std::unordered_set<u32>* planted_octads = nullptr;
  bool planted_found = false;

  explicit Search(const TemplateGolay& t, Restrictions& r) : tg(t), restrictions(r) {
    build_constraints();
  }

  void build_constraints() {
    std::array<int, 24> ri{}, xi{};
    ri.fill(-1); xi.fill(-1);
    for (int i = 0; i < 8; ++i) ri[tg.rcoord[i]] = i;
    for (int i = 0; i < 16; ++i) xi[tg.xcoord[i]] = i;
    for (u32 o : tg.octads) {
      if (o == tg.root_octad) continue;
      Constraint c;
      for (u32 z = o; z; z &= z - 1) {
        int q = bit(z);
        if (ri[q] >= 0) c.rmask |= uint8_t(1) << ri[q];
        else c.xmask |= uint16_t(1) << xi[q];
      }
      c.remaining = pc(c.xmask);
      int id = int(cons.size());
      cons.push_back(c);
      for (int p = 0; p < 16; ++p)
        if ((c.xmask >> p) & 1) adjacency[p].push_back(id);
    }
    std::array<int, 9> counts{};
    for (const auto& c : cons) ++counts[pc(c.xmask)];
    if (counts[4] != 280 || counts[6] != 448 || counts[8] != 30)
      throw std::runtime_error("unexpected octad intersection numbers");
  }

  bool check_dodecads(const std::array<int, 24>& point_map) const {
    for (u32 d : tg.dodecads) {
      u32 image = 0;
      for (u32 z = d; z; z &= z - 1) image |= u32(1) << point_map[bit(z)];
      if (restrictions.forbidden12[image]) return false;
    }
    return true;
  }

  bool is_planted(const std::array<int, 24>& point_map) const {
    if (!planted_octads) return false;
    for (u32 o : tg.octads) {
      u32 image = 0;
      for (u32 z = o; z; z &= z - 1) image |= u32(1) << point_map[bit(z)];
      if (!planted_octads->count(image)) return false;
    }
    return true;
  }

  void leaf(const std::array<int, 8>& rmap) {
    ++nab;
    std::array<int, 24> point_map{};
    for (int i = 0; i < 8; ++i) point_map[tg.rcoord[i]] = rmap[i];
    for (int i = 0; i < 16; ++i) point_map[tg.xcoord[i]] = mapped[i];
    if (check_dodecads(point_map)) ++nabc;
    if (is_planted(point_map)) planted_found = true;
  }

  bool augment(int p, u32& seen, std::array<int, 24>& owner,
               const std::array<u32, 16>& domains) const {
    for (u32 d = domains[p] & ~seen; d; d &= d - 1) {
      u32 qb = d & -d;
      int q = bit(qb);
      seen |= qb;
      if (owner[q] < 0 || augment(owner[q], seen, owner, domains)) {
        owner[q] = p;
        return true;
      }
    }
    return false;
  }

  bool compute_domains(std::array<u32, 16>& domains) const {
    u32 unused = x_target_mask & ~used_targets;
    for (int p = 0; p < 16; ++p)
      domains[p] = ((assigned >> p) & 1) ? 0 : unused;

    // Unary propagation: every octad with one point left restricts that point.
    for (const Constraint& c : cons) if (c.remaining == 1) {
      int p = bit(c.xmask & ~assigned);
      u32 keep = 0;
      for (u32 q = domains[p]; q; q &= q - 1) {
        u32 qb = q & -q;
        if (!restrictions.forbidden8[c.rimage | c.ximage | qb]) keep |= qb;
      }
      domains[p] = keep;
      if (!keep) return false;
    }

    // Arc consistency for octads with two complement points left. Multiple
    // octads on the same pair are intersected by repeated passes.
    bool changed = true;
    while (changed) {
      changed = false;
      for (const Constraint& c : cons) if (c.remaining == 2) {
        uint16_t uv = c.xmask & ~assigned;
        int p = bit(uv);
        int u = bit(uv & (uv - 1));
        u32 dp = domains[p], du = domains[u];
        u32 kp = 0, ku = 0;
        for (u32 qs = dp; qs; qs &= qs - 1) {
          u32 qb = qs & -qs;
          for (u32 rs = du & ~qb; rs; rs &= rs - 1) {
            u32 rb = rs & -rs;
            if (!restrictions.forbidden8[c.rimage | c.ximage | qb | rb]) {
              kp |= qb; ku |= rb;
            }
          }
        }
        if (!kp || !ku) return false;
        if (kp != dp) { domains[p] = kp; changed = true; }
        if (ku != du) { domains[u] = ku; changed = true; }
      }
    }

    // Hall failure in the all-different constraint is also a sound prune.
    std::array<int, 24> owner;
    owner.fill(-1);
    for (int p = 0; p < 16; ++p) if (!((assigned >> p) & 1)) {
      u32 seen = 0;
      if (!augment(p, seen, owner, domains)) return false;
    }
    return true;
  }

  u32 unary_domain(int p) const {
    u32 domain = x_target_mask & ~used_targets;
    for (int ci : adjacency[p]) {
      const Constraint& c = cons[ci];
      if (c.remaining != 1) continue;
      u32 keep = 0;
      for (u32 q = domain; q; q &= q - 1) {
        u32 qb = q & -q;
        if (!restrictions.forbidden8[c.rimage | c.ximage | qb]) keep |= qb;
      }
      domain = keep;
      if (!domain) break;
    }
    return domain;
  }

  int structural_score(int p) const {
    int r2 = 0, r3 = 0, r4 = 0;
    for (int ci : adjacency[p]) {
      int r = cons[ci].remaining;
      r2 += (r == 2);
      r3 += (r == 3);
      r4 += (r == 4);
    }
    return 10000 * r2 + 100 * r3 + r4;
  }

  void assign_point(int p, int q) {
    u32 qb = u32(1) << q;
    assigned |= uint16_t(1) << p;
    used_targets |= qb;
    mapped[p] = q;
    for (int ci : adjacency[p]) {
      Constraint& c = cons[ci];
      if (c.remaining == 1) --last_count[p];
      --c.remaining;
      c.ximage |= qb;
      if (c.remaining == 1) {
        uint16_t u = c.xmask & ~assigned;
        ++last_count[bit(u)];
      }
    }
  }

  void unassign_point(int p, int q) {
    u32 qb = u32(1) << q;
    for (int k = int(adjacency[p].size()) - 1; k >= 0; --k) {
      Constraint& c = cons[adjacency[p][k]];
      if (c.remaining == 1) {
        uint16_t u = c.xmask & ~assigned;
        --last_count[bit(u)];
      }
      ++c.remaining;
      c.ximage ^= qb;
      if (c.remaining == 1) ++last_count[p];
    }
    assigned ^= uint16_t(1) << p;
    used_targets ^= qb;
  }

  void dfs(const std::array<int, 8>& rmap, int depth) {
    ++nodes;
#ifndef NDEBUG
    if ((nodes & ((u64(1) << 20) - 1)) == 0)
      std::cerr << "# progress nodes=" << nodes << " depth=" << depth << '\n';
#endif
    if (depth == 16) { leaf(rmap); return; }

    std::array<u32, 16> domains{};
    if (depth >= 7) {
      if (!compute_domains(domains)) return;
    } else {
      u32 unused = x_target_mask & ~used_targets;
      for (int p = 0; p < 16; ++p) {
        if ((assigned >> p) & 1) continue;
        domains[p] = last_count[p] ? unary_domain(p) : unused;
        if (!domains[p]) return;
      }
    }
    int best_p = -1, best_n = 99, best_score = -1;
    for (int p = 0; p < 16; ++p) {
      if ((assigned >> p) & 1) continue;
      int n = pc(domains[p]);
      int score = structural_score(p);
      if (n < best_n || (n == best_n && score > best_score)) {
        best_n = n; best_score = score; best_p = p;
      }
    }
    u32 best_domain = domains[best_p];
    for (u32 d = best_domain; d; d &= d - 1) {
      int q = bit(d);
      assign_point(best_p, q);
      dfs(rmap, depth + 1);
      unassign_point(best_p, q);
    }
  }

  void set_rimages(const std::array<int, 8>& rmap) {
    for (auto& c : cons) {
      c.rimage = 0;
      c.ximage = 0;
      c.remaining = pc(c.xmask);
      for (int i = 0; i < 8; ++i)
        if ((c.rmask >> i) & 1) c.rimage |= u32(1) << rmap[i];
    }
    assigned = 0; used_targets = 0; last_count.fill(0);
  }

  void run() {
    constexpr u32 P = 0x1f; // coordinates 0,1,2,3,4
    for (int a = 5; a < 22; ++a) for (int b = a + 1; b < 23; ++b)
      for (int c = b + 1; c < 24; ++c) {
        u32 root = P | (u32(1) << a) | (u32(1) << b) | (u32(1) << c);
        if (restrictions.forbidden8[root]) continue;
        std::array<int, 8> rmap{0,1,2,3,4,a,b,c};
        for (int parity = 0; parity < 2; ++parity) {
          if (parity) std::swap(rmap[5], rmap[6]);
          set_rimages(rmap);
          x_target_mask = ALL24 ^ root;
          int fixed_target = bit(x_target_mask);
          assign_point(0, fixed_target);
          dfs(rmap, 1);
          unassign_point(0, fixed_target);
          if (parity) std::swap(rmap[5], rmap[6]);
        }
      }
  }
};

struct AffineSearch {
  const TemplateGolay& tg;
  Restrictions& restrictions;
  std::array<int, 16> standard_at_vector{};
  std::array<int, 16> x_target{};
  std::array<int, 8> r_target{};
  std::array<u32, 32768> local_global{};
  u32 root_xmask = 0;
  std::array<int, 16> xmap{};
  std::array<int, 8> rmap{};
  std::array<uint16_t, 4> basis{};
  uint8_t standard_anchor_rmask = 0;
  u32 target_anchor = 0, target_anchor_complement = 0;
  std::array<std::vector<int>, 8> radj;
  std::vector<Constraint> mixed;
  std::vector<std::array<u64, 512>> e_bits;
  u64 nab = 0, nabc = 0, affine_structures = 0, affine_nodes = 0, r_nodes = 0;
  std::array<u64, 5> depth_nodes{};
  const std::unordered_set<u32>* planted_octads = nullptr;
  bool planted_found = false;

  AffineSearch(const TemplateGolay& t, Restrictions& r) : tg(t), restrictions(r) {
    build_standard_coordinates();
    build_mixed_constraints();
    e_bits.resize(5);
  }

  uint16_t local_xmask(u32 global) const {
    uint16_t m = 0;
    for (int i = 0; i < 16; ++i)
      if ((global >> tg.xcoord[i]) & 1) m |= uint16_t(1) << i;
    return m;
  }

  void build_standard_coordinates() {
    std::vector<uint16_t> v;
    for (u32 o : tg.octads) if ((o & tg.root_octad) == 0) {
      uint16_t m = local_xmask(o);
      if (m & 1) m ^= 0xffff;
      v.push_back(m >> 1);
    }
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
    if (v.size() != 15) throw std::runtime_error("standard affine space failed");
    std::vector<uint16_t> span{0};
    std::array<uint16_t, 4> b{};
    for (int k = 0; k < 4; ++k) {
      uint16_t x = 0;
      for (uint16_t q : v) {
        if (std::find(span.begin(), span.end(), q) == span.end()) { x = q; break; }
      }
      if (!x) throw std::runtime_error("standard affine rank failed");
      b[k] = x;
      size_t n = span.size();
      for (size_t i = 0; i < n; ++i) span.push_back(span[i] ^ x);
      std::sort(span.begin(), span.end());
    }
    standard_at_vector.fill(-1);
    for (int j = 0; j < 16; ++j) {
      int z = 0;
      for (int i = 0; i < 4; ++i)
        if (j && ((b[i] >> (j - 1)) & 1)) z |= 1 << i;
      if (standard_at_vector[z] != -1) throw std::runtime_error("repeated affine column");
      standard_at_vector[z] = j;
    }
  }

  void build_mixed_constraints() {
    std::array<int, 24> ri{}, xi{};
    ri.fill(-1); xi.fill(-1);
    for (int i = 0; i < 8; ++i) ri[tg.rcoord[i]] = i;
    for (int i = 0; i < 16; ++i) xi[tg.xcoord[i]] = i;
    for (u32 o : tg.octads) {
      int nr = pc(o & tg.root_octad);
      if (nr == 0 || nr == 8) continue;
      Constraint c;
      for (u32 z = o; z; z &= z - 1) {
        int q = bit(z);
        if (ri[q] >= 0) c.rmask |= uint8_t(1) << ri[q];
        else c.xmask |= uint16_t(1) << xi[q];
      }
      c.remaining = nr;
      int id = int(mixed.size());
      mixed.push_back(c);
      for (int p = 0; p < 8; ++p) if ((c.rmask >> p) & 1) radj[p].push_back(id);
    }
    if (mixed.size() != 728) throw std::runtime_error("mixed octad count failed");
    // Recover the zero fiber of the first two standard affine coordinates.
    uint16_t fiber0 = 0;
    for (int z = 0; z < 16; ++z) if ((z & 3) == 0)
      fiber0 |= uint16_t(1) << standard_at_vector[z];
    for (const auto& c : mixed) if (c.xmask == fiber0) {
      standard_anchor_rmask = c.rmask;
      break;
    }
    if (pc(standard_anchor_rmask) != 4)
      throw std::runtime_error("could not identify anchored plane direction");
  }

  void make_xmap() {
    std::array<int, 16> target_at_vector;
    target_at_vector.fill(-1);
    for (int j = 0; j < 16; ++j) {
      int z = 0;
      for (int i = 0; i < 4; ++i)
        if (j && ((basis[i] >> (j - 1)) & 1)) z |= 1 << i;
      if (target_at_vector[z] != -1) throw std::runtime_error("bad affine structure");
      target_at_vector[z] = x_target[j];
    }
    for (int z = 0; z < 16; ++z)
      xmap[standard_at_vector[z]] = target_at_vector[z];
    for (auto& c : mixed) {
      c.ximage = 0;
      c.rimage = 0;
      c.remaining = pc(c.rmask);
      for (int p = 0; p < 16; ++p)
        if ((c.xmask >> p) & 1) c.ximage |= u32(1) << xmap[p];
    }
  }

  bool check_dodecads() const {
    std::array<int, 24> pm{};
    for (int i = 0; i < 8; ++i) pm[tg.rcoord[i]] = rmap[i];
    for (int i = 0; i < 16; ++i) pm[tg.xcoord[i]] = xmap[i];
    for (u32 d : tg.dodecads) {
      u32 image = 0;
      for (u32 z = d; z; z &= z - 1) image |= u32(1) << pm[bit(z)];
      if (restrictions.forbidden12[image]) return false;
    }
    return true;
  }

  bool is_planted() const {
    if (!planted_octads) return false;
    std::array<int, 24> pm{};
    for (int i = 0; i < 8; ++i) pm[tg.rcoord[i]] = rmap[i];
    for (int i = 0; i < 16; ++i) pm[tg.xcoord[i]] = xmap[i];
    for (u32 o : tg.octads) {
      u32 image = 0;
      for (u32 z = o; z; z &= z - 1) image |= u32(1) << pm[bit(z)];
      if (!planted_octads->count(image)) return false;
    }
    return true;
  }

  void rdfs(uint8_t assigned, u32 used, int depth) {
    ++r_nodes;
    if (depth == 8) {
      u32 anchor_image = 0;
      for (int i = 0; i < 8; ++i)
        if ((standard_anchor_rmask >> i) & 1) anchor_image |= u32(1) << rmap[i];
      if (anchor_image != target_anchor && anchor_image != target_anchor_complement) return;
      ++nab;
      if (check_dodecads()) ++nabc;
      if (is_planted()) planted_found = true;
      return;
    }
    int best = -1, best_last = -1;
    for (int p = 0; p < 8; ++p) if (!((assigned >> p) & 1)) {
      int n = 0;
      for (int ci : radj[p]) if (mixed[ci].remaining == 1) ++n;
      if (n > best_last) { best_last = n; best = p; }
    }
    for (int q : r_target) if (!((used >> q) & 1)) {
      u32 qb = u32(1) << q;
      bool ok = true;
      for (int ci : radj[best]) {
        Constraint& c = mixed[ci];
        if (c.remaining == 1 && restrictions.forbidden8[c.ximage | c.rimage | qb]) {
          ok = false; break;
        }
      }
      if (!ok) continue;
      rmap[best] = q;
      for (int ci : radj[best]) {
        --mixed[ci].remaining;
        mixed[ci].rimage |= qb;
      }
      rdfs(assigned | (uint8_t(1) << best), used | qb, depth + 1);
      for (int k = int(radj[best].size()) - 1; k >= 0; --k) {
        Constraint& c = mixed[radj[best][k]];
        ++c.remaining;
        c.rimage ^= qb;
      }
    }
  }

  void accept_affine() {
    ++affine_structures;
    make_xmap();
    rdfs(0, 0, 0);
  }

  bool direction_allowed(uint16_t a, uint16_t b, u32 anchor, u32 anchor_complement) const {
    u32 ga = local_global[a], gb = local_global[b];
    const std::array<u32, 4> fibers{
      root_xmask ^ (ga | gb), ga & ~gb, gb & ~ga, ga & gb
    };
    for (u32 q : fibers) {
      if (restrictions.forbidden8[anchor | q] ||
          restrictions.forbidden8[anchor_complement | q]) return false;
    }
    return true;
  }

  void extend_from_anchor(const std::vector<uint16_t>& span,
                          const std::vector<uint16_t>& eligible) {
    auto& bits = e_bits[2];
    bits.fill(0);
    for (uint16_t y : eligible) bits[y >> 6] |= u64(1) << (y & 63);
    for (uint16_t x : eligible) {
      bool canonical = true;
      for (uint16_t s : span) if ((x ^ s) < x) { canonical = false; break; }
      if (!canonical) continue;
      std::vector<uint16_t> child;
      child.reserve(eligible.size() / 2);
      for (uint16_t y : eligible) {
        uint16_t z = y ^ x;
        if ((bits[z >> 6] >> (z & 63)) & 1) child.push_back(y);
      }
      std::vector<uint16_t> span3 = span;
      for (uint16_t s : span) span3.push_back(s ^ x);
      basis[2] = x;
      ++affine_nodes;
      ++depth_nodes[3];
      for (uint16_t y : child) {
        if (y <= x) continue;
        bool ycanonical = true;
        for (uint16_t s : span3) if ((y ^ s) < y) { ycanonical = false; break; }
        if (!ycanonical) continue;
        basis[3] = y;
        ++affine_nodes;
        ++depth_nodes[4];
        accept_affine();
      }
    }
  }

  void affine_dfs(int k, const std::vector<uint16_t>& span,
                  const std::vector<uint16_t>& eligible, uint16_t last) {
    ++affine_nodes;
    ++depth_nodes[k];
    if (k == 4) { accept_affine(); return; }
    auto& parent_bits = e_bits[k];
    parent_bits.fill(0);
    for (uint16_t y : eligible) parent_bits[y >> 6] |= u64(1) << (y & 63);
    for (uint16_t x : eligible) {
      if (x <= last) continue;
      bool canonical = true;
      for (uint16_t s : span) if ((x ^ s) < x) { canonical = false; break; }
      if (!canonical) continue;
      if (k == 1 && !direction_allowed(basis[0], x,
                                       target_anchor, target_anchor_complement)) continue;
      std::vector<uint16_t> child;
      child.reserve(eligible.size() / 2);
      for (uint16_t y : eligible) {
        uint16_t z = y ^ x;
        if ((parent_bits[z >> 6] >> (z & 63)) & 1) child.push_back(y);
      }
      std::vector<uint16_t> child_span = span;
      for (uint16_t s : span) child_span.push_back(s ^ x);
      basis[k] = x;
      if (k == 1) {
        ++affine_nodes;
        ++depth_nodes[2];
        extend_from_anchor(child_span, child);
      } else {
        affine_dfs(k + 1, child_span, child, x);
      }
    }
  }

  void run_root(u32 root) {
    int ir = 0, ix = 0;
    for (int q = 0; q < 24; ++q) {
      if ((root >> q) & 1) r_target[ir++] = q;
      else x_target[ix++] = q;
    }
    std::array<u32, 256> global_partition{};
    std::array<int, 256> partition_score{};
    partition_score.fill(1000000);
    std::vector<u32> tetrads;
    tetrads.reserve(1820);
    for (int m = 0; m < 0x10000; ++m) if (pc(u32(m)) == 4) {
      u32 q = 0;
      for (int i = 0; i < 16; ++i) if ((m >> i) & 1) q |= u32(1) << x_target[i];
      tetrads.push_back(q);
    }
    for (int m = 0; m < 256; ++m) if (pc(u32(m)) == 4 && (m & 1)) {
      u32 a = 0;
      for (int i = 0; i < 8; ++i) if ((m >> i) & 1) a |= u32(1) << r_target[i];
      global_partition[m] = a;
      int score = 0;
      for (u32 q : tetrads)
        score += !restrictions.forbidden8[a | q] && !restrictions.forbidden8[(root ^ a) | q];
      partition_score[m] = score;
    }
    int anchor_local = 0;
    for (int m = 0; m < 256; ++m)
      if (partition_score[m] < partition_score[anchor_local]) anchor_local = m;
    target_anchor = global_partition[anchor_local];
    target_anchor_complement = root ^ target_anchor;
    root_xmask = ALL24 ^ root;
    local_global.fill(0);
    for (uint16_t v = 1; v < 0x8000; ++v) {
      uint16_t low = v & -v;
      int j = bit(low) + 1;
      local_global[v] = local_global[v ^ low] | (u32(1) << x_target[j]);
    }
    std::vector<uint16_t> eligible;
    eligible.reserve(6435);
    for (uint16_t v = 1; v < 0x8000; ++v) if (pc(v) == 8) {
      u32 a = local_global[v];
      u32 b = (ALL24 ^ root) ^ a;
      if (!restrictions.forbidden8[a] && !restrictions.forbidden8[b]) eligible.push_back(v);
    }
    std::vector<uint16_t> span{0};
    affine_dfs(0, span, eligible, 0);
  }

  void run() {
    constexpr u32 P = 0x1f;
#ifndef NDEBUG
    int roots = 0;
#endif
    for (int a = 5; a < 22; ++a) for (int b = a + 1; b < 23; ++b)
      for (int c = b + 1; c < 24; ++c) {
        u32 root = P | (u32(1) << a) | (u32(1) << b) | (u32(1) << c);
        if (!restrictions.forbidden8[root]) {
          run_root(root);
#ifndef NDEBUG
          if ((++roots % 10) == 0)
            std::cerr << "# roots=" << roots << " affine=" << affine_structures
                      << " anodes=" << affine_nodes << " depths="
                      << depth_nodes[0] << ',' << depth_nodes[1] << ','
                      << depth_nodes[2] << ',' << depth_nodes[3] << ','
                      << depth_nodes[4] << '\n';
#endif
        }
      }
  }
};

struct MaskBits {
  std::array<u64, 1024> words{};

  bool test(uint16_t m) const { return (words[m >> 6] >> (m & 63)) & 1; }
  void set(uint16_t m) { words[m >> 6] |= u64(1) << (m & 63); }
  void clear(uint16_t m) { words[m >> 6] &= ~(u64(1) << (m & 63)); }
};

struct TetradChoices {
  std::array<u32, 65537> offset{};
  std::vector<uint16_t> data;
  std::vector<uint16_t> tetrads;
  std::vector<uint16_t> octads;
  std::vector<u32> pentads24;
  std::array<uint16_t, 65536> tetrad_rank{};

  TetradChoices() {
    tetrad_rank.fill(0xffff);
    for (u32 mask = 0; mask < 65536; ++mask) {
      offset[mask] = u32(data.size());
      int w = pc(mask);
      if (w == 4) {
        tetrad_rank[mask] = uint16_t(tetrads.size());
        tetrads.push_back(uint16_t(mask));
      }
      if (w == 8) octads.push_back(uint16_t(mask));
      if (w != 8 && w != 12 && w != 16) continue;
      u32 first = mask & -mask;
      std::array<int, 15> points{};
      int n = 0;
      for (u32 z = mask ^ first; z; z &= z - 1) points[n++] = bit(z);
      for (int i = 0; i < n - 2; ++i)
        for (int j = i + 1; j < n - 1; ++j)
          for (int k = j + 1; k < n; ++k)
            data.push_back(uint16_t(first | (u32(1) << points[i]) |
                                    (u32(1) << points[j]) | (u32(1) << points[k])));
    }
    offset[65536] = u32(data.size());
    for (int a = 0; a < 20; ++a) for (int b = a + 1; b < 21; ++b)
      for (int c = b + 1; c < 22; ++c) for (int d = c + 1; d < 23; ++d)
        for (int e = d + 1; e < 24; ++e)
          pentads24.push_back((u32(1) << a) | (u32(1) << b) | (u32(1) << c) |
                              (u32(1) << d) | (u32(1) << e));
  }

  std::pair<const uint16_t*, const uint16_t*> operator[](uint16_t mask) const {
    return {data.data() + offset[mask], data.data() + offset[u32(mask) + 1]};
  }

};

struct CosetAlgebra {
  std::array<std::array<uint8_t, 162>, 162> sum{};
  std::array<std::array<u64, 3>, 162> later_compatible{};
  std::array<std::array<uint16_t, 512>, 9> third_image{};
  static constexpr std::array<std::array<uint8_t, 3>, 6> permutations{{
      {{0, 1, 2}}, {{0, 2, 1}}, {{1, 0, 2}},
      {{1, 2, 0}}, {{2, 0, 1}}, {{2, 1, 0}}
  }};

  static int id(int a, int b, int c, int d, int parity) {
    return (((a * 3 + b) * 3 + c) * 3 + d) * 2 + parity;
  }

  static uint16_t canonical(uint16_t h, uint16_t b0, uint16_t b1) {
    uint16_t best = 0xffff;
    const std::array<uint16_t, 4> span{0, b0, b1, uint16_t(b0 ^ b1)};
    for (uint16_t s : span) {
      uint16_t x = h ^ s;
      best = std::min(best, x);
      best = std::min(best, uint16_t(x ^ 0xffff));
    }
    return best;
  }

  CosetAlgebra() {
    constexpr std::array<uint16_t, 4> cell{0x000f, 0x00f0, 0x0f00, 0xf000};
    constexpr uint16_t b0 = 0xf0f0, b1 = 0xff00;
    std::array<std::array<uint16_t, 3>, 4> pair{};
    for (int i = 0; i < 4; ++i) {
      u32 z = cell[i];
      uint16_t first = uint16_t(z & -z);
      z ^= first;
      for (int j = 0; j < 3; ++j) {
        uint16_t next = uint16_t(z & -z);
        z ^= next;
        pair[i][j] = first | next;
      }
    }
    std::array<uint16_t, 162> rep{};
    std::array<int16_t, 65536> by_key{};
    by_key.fill(-1);
    for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b)
      for (int c = 0; c < 3; ++c) for (int d = 0; d < 3; ++d)
        for (int parity = 0; parity < 2; ++parity) {
          int k = id(a, b, c, d, parity);
          rep[k] = pair[0][a] | pair[1][b] | pair[2][c] | pair[3][d];
          if (parity) rep[k] ^= cell[3];
          uint16_t key = canonical(rep[k], b0, b1);
          if (by_key[key] >= 0) throw std::runtime_error("duplicate coset algebra key");
          by_key[key] = int16_t(k);
        }
    for (int i = 0; i < 162; ++i) for (int j = 0; j < 162; ++j) {
      uint16_t x = rep[i] ^ rep[j];
      bool balanced = true;
      for (uint16_t q : cell) if (pc(uint16_t(x & q)) != 2) balanced = false;
      if (!balanced) {
        sum[i][j] = 255;
      } else {
        int16_t k = by_key[canonical(x, b0, b1)];
        if (k < 0) throw std::runtime_error("coset algebra is not closed");
        sum[i][j] = uint8_t(k);
        if (i < j && j < k) later_compatible[i][j >> 6] |= u64(1) << (j & 63);
      }
    }
    for (int r = 0; r < 9; ++r) for (int mask = 0; mask < 512; ++mask) {
      int ar = r / 3, br = r % 3;
      uint16_t image = 0;
      for (int s = 0; s < 9; ++s) if ((mask >> s) & 1) {
        int as = s / 3, bs = s % 3;
        if (ar != as && br != bs)
          image |= uint16_t(1) << (3 * (3 - ar - as) + (3 - br - bs));
      }
      third_image[r][mask] = image;
    }
  }

  bool root_triple_exists(uint16_t a, uint16_t b, uint16_t c) const {
    if (pc(a) > pc(b)) std::swap(a, b);
    if (pc(a) > pc(c)) std::swap(a, c);
    while (a) {
      int r = __builtin_ctz(a);
      a &= a - 1;
      if (third_image[r][b] & c) return true;
    }
    return false;
  }

  bool mask_completion_exists(const std::array<uint16_t, 18>& good) const {
    uint16_t root_union = 0;
    std::array<uint8_t, 3> c_seen{}, d_seen{};
    for (int c = 0; c < 3; ++c) for (int d = 0; d < 3; ++d) {
      uint16_t both = good[2 * (3 * c + d)] | good[2 * (3 * c + d) + 1];
      root_union |= both;
      c_seen[c] |= both != 0;
      d_seen[d] |= both != 0;
    }
    if (!c_seen[0] || !c_seen[1] || !c_seen[2] ||
        !d_seen[0] || !d_seen[1] || !d_seen[2]) return false;
    if (!(root_union & 0x007) || !(root_union & 0x038) || !(root_union & 0x1c0) ||
        !(root_union & 0x049) || !(root_union & 0x092) || !(root_union & 0x124))
      return false;
    constexpr std::array<std::array<uint8_t, 3>, 4> parity{{
        {{0, 0, 0}}, {{0, 1, 1}}, {{1, 0, 1}}, {{1, 1, 0}}
    }};
    for (const auto& perm : permutations) for (const auto& p : parity) {
      uint16_t a = good[2 * perm[0] + p[0]];
      uint16_t b = good[2 * (3 + perm[1]) + p[1]];
      uint16_t c = good[2 * (6 + perm[2]) + p[2]];
      if (a && b && c && root_triple_exists(a, b, c)) return true;
    }
    return false;
  }
};

std::array<std::array<u32, 2>, 3> four_set_pairs(u32 cell) {
  std::array<std::array<u32, 2>, 3> out{};
  u32 first = cell & -cell;
  u32 rest = cell ^ first;
  for (int m = 0; m < 3; ++m) {
    u32 next = rest & -rest;
    rest ^= next;
    out[m][0] = first | next;
    out[m][1] = cell ^ out[m][0];
  }
  return out;
}

std::array<u64, 3> reference_quad_flags(
    const std::array<u32, 4>& cell, const std::unordered_set<u32>& octads) {
  std::array<std::array<std::array<u32, 2>, 3>, 4> pair{};
  for (int i = 0; i < 4; ++i) pair[i] = four_set_pairs(cell[i]);
  std::array<u64, 3> flags{};
  for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b)
    for (int c = 0; c < 3; ++c) for (int d = 0; d < 3; ++d)
      for (int parity = 0; parity < 2; ++parity) {
        bool good = true;
        for (int sa = 0; sa < 2; ++sa) for (int sb = 0; sb < 2; ++sb)
          for (int sc = 0; sc < 2; ++sc) {
            int sd = parity ^ sa ^ sb ^ sc;
            u32 h = pair[0][a][sa] | pair[1][b][sb] |
                    pair[2][c][sc] | pair[3][d][sd];
            good &= octads.count(h) != 0;
          }
        if (good) {
          int id = CosetAlgebra::id(a, b, c, d, parity);
          flags[id >> 6] |= u64(1) << (id & 63);
        }
      }
  return flags;
}

std::array<u64, 3> reference_mixed_word_flags(
    const std::array<u32, 4>& cell, const std::unordered_set<u32>& octads) {
  constexpr u64 GROUP_BASE = 0x111111111ULL;
  std::array<std::array<std::array<u32, 2>, 3>, 4> pair{};
  for (int i = 0; i < 4; ++i) pair[i] = four_set_pairs(cell[i]);
  std::array<std::array<u64, 6>, 6> word{};
  for (int ci = 0; ci < 6; ++ci) for (int di = 0; di < 6; ++di)
    for (int ma = 0; ma < 3; ++ma) for (int mb = 0; mb < 3; ++mb)
      for (int sa = 0; sa < 2; ++sa) for (int sb = 0; sb < 2; ++sb) {
        int pos = 4 * (3 * ma + mb) + 2 * sa + sb;
        u32 h = pair[0][ma][sa] | pair[1][mb][sb] |
                pair[2][ci / 2][ci & 1] | pair[3][di / 2][di & 1];
        if (octads.count(h)) word[ci][di] |= u64(1) << pos;
      }
  std::array<u64, 3> flags{};
  for (int mc = 0; mc < 3; ++mc) for (int md = 0; md < 3; ++md) {
    u64 even = GROUP_BASE, odd = GROUP_BASE;
    for (int sc = 0; sc < 2; ++sc) for (int sd = 0; sd < 2; ++sd) {
      u64 w = word[2 * mc + sc][2 * md + sd];
      u64 same = w & (w >> 3);
      u64 different = (w >> 1) & (w >> 2);
      if (sc ^ sd) { even &= different; odd &= same; }
      else { even &= same; odd &= different; }
    }
    for (int parity = 0; parity < 2; ++parity) {
      u64 root = parity ? odd : even;
      while (root) {
        int root_matching = __builtin_ctzll(root) >> 2;
        root &= root - 1;
        int id = CosetAlgebra::id(root_matching / 3, root_matching % 3,
                                  mc, md, parity);
        flags[id >> 6] |= u64(1) << (id & 63);
      }
    }
  }
  return flags;
}

int reference_quad_completions(const std::array<u64, 3>& flags,
                               const CosetAlgebra& algebra) {
  int count = 0;
  for (int f = 0; f < 162; ++f) if ((flags[f >> 6] >> (f & 63)) & 1)
    for (int word = 0; word < 3; ++word) {
      u64 candidates = flags[word] & algebra.later_compatible[f][word];
      while (candidates) {
        int g = 64 * word + __builtin_ctzll(candidates);
        candidates &= candidates - 1;
        int h = algebra.sum[f][g];
        count += (flags[h >> 6] >> (h & 63)) & 1;
      }
    }
  return count;
}

std::array<uint16_t, 18> packed_quad_flags(const std::array<u64, 3>& flags) {
  std::array<uint16_t, 18> good{};
  for (int id = 0; id < 162; ++id) if ((flags[id >> 6] >> (id & 63)) & 1) {
    int x = id;
    int parity = x % 2; x /= 2;
    int d = x % 3; x /= 3;
    int c = x % 3; x /= 3;
    int b = x % 3; x /= 3;
    int a = x;
    good[2 * (3 * c + d) + parity] |= uint16_t(1) << (3 * a + b);
  }
  return good;
}

void verify_reference_quads(const TemplateGolay& tg, const TetradChoices& choices,
                            const CosetAlgebra& algebra) {
  std::unordered_set<u32> octads(tg.octads.begin(), tg.octads.end());
  std::array<u32, 8> rp{};
  for (int i = 0; i < 8; ++i) rp[i] = u32(1) << tg.rcoord[i];
  int sextets = 0, quadruples = 0;
  for (int am = 0; am < 256; ++am) if ((am & 1) && pc(u32(am)) == 4) {
    u32 a = 0;
    for (int i = 0; i < 8; ++i) if ((am >> i) & 1) a |= rp[i];
    u32 ac = tg.root_octad ^ a;
    std::array<u32, 6> cells{};
    cells[0] = a;
    cells[1] = ac;
    int nq = 0;
    for (uint16_t q : choices.tetrads) {
      u32 gq = 0;
      for (u32 z = q; z; z &= z - 1) gq |= u32(1) << tg.xcoord[bit(z)];
      if (octads.count(a | gq) && octads.count(ac | gq)) {
        if (nq == 4) throw std::runtime_error("reference sextet has too many cells");
        cells[2 + nq++] = gq;
      }
    }
    if (nq != 4 || (cells[2] | cells[3] | cells[4] | cells[5]) != (ALL24 ^ tg.root_octad))
      throw std::runtime_error("reference sextet construction failed");
    for (int i = 2; i < 5; ++i) for (int j = i + 1; j < 6; ++j) {
      std::array<u32, 4> mixed_cells{cells[0], cells[1], cells[i], cells[j]};
      if (reference_quad_flags(mixed_cells, octads) !=
          reference_mixed_word_flags(mixed_cells, octads))
        throw std::runtime_error("reference mixed-word reduction disagrees");
    }
    ++sextets;
    for (int omit0 = 0; omit0 < 5; ++omit0) for (int omit1 = omit0 + 1; omit1 < 6; ++omit1) {
      if (!octads.count(cells[omit0] | cells[omit1]))
        throw std::runtime_error("reference sextet pair is not an octad");
      std::array<u32, 4> four{};
      int n = 0;
      for (int i = 0; i < 6; ++i) if (i != omit0 && i != omit1) four[n++] = cells[i];
      for (int i = 0; i < 3; ++i) for (int j = i + 1; j < 4; ++j)
        if (!octads.count(four[i] | four[j]))
          throw std::runtime_error("reference direction octad missing");
      auto flags = reference_quad_flags(four, octads);
      if (reference_quad_completions(flags, algebra) != 1)
        throw std::runtime_error("reference four-cell coset algebra check failed");
      if (!algebra.mask_completion_exists(packed_quad_flags(flags)))
        throw std::runtime_error("packed four-cell coset algebra check failed");
      ++quadruples;
    }
  }
  if (sextets != 35 || quadruples != 525)
    throw std::runtime_error("reference sextet check count failed");

  // The packed predicate is also checked on sparse negative and positive
  // instances, rather than only on the 525 genuine reference quadruples.
  u64 state = 0x6a09e667f3bcc909ULL;
  for (int trial = 0; trial < 4096; ++trial) {
    std::array<u64, 3> flags{};
    for (int id = 0; id < 162; ++id) {
      state ^= state << 7; state ^= state >> 9; state ^= state << 8;
      if ((state & 15) == 0) flags[id >> 6] |= u64(1) << (id & 63);
    }
    bool old_answer = reference_quad_completions(flags, algebra) != 0;
    bool packed_answer = algebra.mask_completion_exists(packed_quad_flags(flags));
    if (old_answer != packed_answer)
      throw std::runtime_error("packed coset predicate disagrees with reference");
  }
}

struct FastSearch {
  const TemplateGolay& tg;
  Restrictions& restrictions;
  const TetradChoices& choices;
  const CosetAlgebra& algebra;
  bool fixed_pentad;
  bool no_quad;
  bool round3;
  std::array<int, 16> standard_at_vector{};
  std::array<int, 16> x_target{};
  std::array<int, 8> r_target{};
  std::array<u32, 65536> local_global{};
  std::array<int, 16> xmap{};
  std::array<int, 8> rmap{};
  std::array<int, 16> target_at_vector{};
  std::array<u32, 8> root_domain{};
  std::array<int, 8> root_order{};
  std::array<std::vector<int>, 8> completed_at;
  std::array<uint16_t, 4> basis{};
  uint8_t standard_anchor_rmask = 0;
  u32 target_anchor = 0, target_anchor_complement = 0;
  std::array<std::vector<int>, 8> radj;
  std::vector<Constraint> mixed;
  std::vector<uint16_t> mixed_vmask;
  std::vector<u32> ximage_cache;
  std::vector<u32> ximage_stamp;
  u32 affine_stamp = 0;
  std::array<std::array<u32, 24>, 24> pair_stamp{};
  std::array<std::array<uint8_t, 24>, 24> pair_value{};
  MaskBits hgood, qgood;
  alignas(64) std::array<uint8_t, 65536> hgood_byte{};
  alignas(64) std::array<uint8_t, 65536> qgood_byte{};
  alignas(64) std::array<u64, 65536> quad_word{};
  std::array<u64, 51728> quad_cache{};
  u64 nab = 0, nabc = 0;
  u32 chosen_pentad = 0;
  u64 roots = 0, q0_nodes = 0, q1_nodes = 0, q2_nodes = 0;
  u64 quad1_tested = 0, quad1_passed = 0;
  u64 quad2_tested = 0, quad2_passed = 0;
  u64 quad_cache_hits = 0, quad_cache_misses = 0;
  u64 quad_cache_true_hits = 0;
  u64 u_survivors = 0, cosets_tested = 0, good_cosets = 0;
  u64 affine_structures = 0, r_nodes = 0;
  std::array<u64, 9> r_depth{};
  double table_seconds = 0.0, enumerate_seconds = 0.0;
  const std::vector<std::unordered_set<u32>>* planted_codes = nullptr;
  std::vector<uint8_t>* planted_seen = nullptr;
  bool planted_found = false;

  FastSearch(const TemplateGolay& t, Restrictions& r, const TetradChoices& c,
             const CosetAlgebra& a, bool fixed, bool disable_quad, bool use_round3)
      : tg(t), restrictions(r), choices(c), algebra(a), fixed_pentad(fixed),
        no_quad(disable_quad), round3(use_round3) {
    build_standard_coordinates();
    build_mixed_constraints();
  }

  uint16_t local_xmask(u32 global) const {
    uint16_t m = 0;
    for (int i = 0; i < 16; ++i)
      if ((global >> tg.xcoord[i]) & 1) m |= uint16_t(1) << i;
    return m;
  }

  void build_standard_coordinates() {
    std::vector<uint16_t> vectors;
    for (u32 o : tg.octads) if ((o & tg.root_octad) == 0) {
      uint16_t m = local_xmask(o);
      if (m & 1) m ^= 0xffff;
      vectors.push_back(m >> 1);
    }
    std::sort(vectors.begin(), vectors.end());
    vectors.erase(std::unique(vectors.begin(), vectors.end()), vectors.end());
    if (vectors.size() != 15) throw std::runtime_error("standard affine space failed");
    std::vector<uint16_t> span{0};
    std::array<uint16_t, 4> b{};
    for (int k = 0; k < 4; ++k) {
      uint16_t x = 0;
      for (uint16_t q : vectors)
        if (std::find(span.begin(), span.end(), q) == span.end()) { x = q; break; }
      if (!x) throw std::runtime_error("standard affine rank failed");
      b[k] = x;
      size_t n = span.size();
      for (size_t i = 0; i < n; ++i) span.push_back(span[i] ^ x);
      std::sort(span.begin(), span.end());
    }
    standard_at_vector.fill(-1);
    for (int j = 0; j < 16; ++j) {
      int z = 0;
      for (int i = 0; i < 4; ++i)
        if (j && ((b[i] >> (j - 1)) & 1)) z |= 1 << i;
      if (standard_at_vector[z] != -1) throw std::runtime_error("repeated affine column");
      standard_at_vector[z] = j;
    }
  }

  void build_mixed_constraints() {
    std::array<int, 24> ri{}, xi{};
    ri.fill(-1); xi.fill(-1);
    for (int i = 0; i < 8; ++i) ri[tg.rcoord[i]] = i;
    for (int i = 0; i < 16; ++i) xi[tg.xcoord[i]] = i;
    for (u32 o : tg.octads) {
      int nr = pc(o & tg.root_octad);
      if (nr == 0 || nr == 8) continue;
      Constraint c;
      for (u32 z = o; z; z &= z - 1) {
        int q = bit(z);
        if (ri[q] >= 0) c.rmask |= uint8_t(1) << ri[q];
        else c.xmask |= uint16_t(1) << xi[q];
      }
      c.remaining = nr;
      int id = int(mixed.size());
      mixed.push_back(c);
      uint16_t vm = 0;
      for (int z = 0; z < 16; ++z)
        if ((c.xmask >> standard_at_vector[z]) & 1) vm |= uint16_t(1) << z;
      mixed_vmask.push_back(vm);
      for (int p = 0; p < 8; ++p) if ((c.rmask >> p) & 1) radj[p].push_back(id);
    }
    if (mixed.size() != 728) throw std::runtime_error("mixed octad count failed");
    uint16_t fiber0 = 0;
    for (int z = 0; z < 16; ++z) if ((z & 3) == 0)
      fiber0 |= uint16_t(1) << standard_at_vector[z];
    for (const auto& c : mixed) if (c.xmask == fiber0) {
      standard_anchor_rmask = c.rmask;
      break;
    }
    if (pc(standard_anchor_rmask) != 4)
      throw std::runtime_error("could not identify anchored plane direction");
    ximage_cache.resize(mixed.size());
    ximage_stamp.assign(mixed.size(), 0);
    int oi = 0;
    for (int p = 0; p < 8; ++p)
      if ((standard_anchor_rmask >> p) & 1) root_order[oi++] = p;
    for (int p = 0; p < 8; ++p)
      if (!((standard_anchor_rmask >> p) & 1)) root_order[oi++] = p;
    std::array<int, 8> position{};
    for (int i = 0; i < 8; ++i) position[root_order[i]] = i;
    for (int ci = 0; ci < int(mixed.size()); ++ci) {
      int last = 0;
      for (int p = 0; p < 8; ++p)
        if ((mixed[ci].rmask >> p) & 1) last = std::max(last, position[p]);
      completed_at[last].push_back(ci);
    }
  }

  void prepare_xmap() {
    target_at_vector.fill(-1);
    for (int j = 0; j < 16; ++j) {
      int z = 0;
      for (int i = 0; i < 4; ++i) if ((basis[i] >> j) & 1) z |= 1 << i;
      if (target_at_vector[z] != -1) throw std::runtime_error("bad fast affine structure");
      target_at_vector[z] = x_target[j];
    }
    if (++affine_stamp == 0) {
      ximage_stamp.assign(mixed.size(), 0);
      ++affine_stamp;
    }
  }

  void finish_xmap() {
    for (int z = 0; z < 16; ++z)
      xmap[standard_at_vector[z]] = target_at_vector[z];
  }

  u32 constraint_ximage(int ci) {
    if (ximage_stamp[ci] == affine_stamp) return ximage_cache[ci];
    u32 image = 0;
    for (u32 z = mixed_vmask[ci]; z; z &= z - 1)
      image |= u32(1) << target_at_vector[bit(z)];
    ximage_cache[ci] = image;
    ximage_stamp[ci] = affine_stamp;
    return image;
  }

  bool first_pair_allowed(int q, int r) {
    int a = std::min(q, r), b = std::max(q, r);
    if (pair_stamp[a][b] == affine_stamp) return pair_value[a][b];
    u32 root_image = (u32(1) << a) | (u32(1) << b);
    bool ok = true;
    for (int ci : completed_at[1])
      if (restrictions.forbidden8[constraint_ximage(ci) | root_image]) {
        ok = false;
        break;
      }
    pair_stamp[a][b] = affine_stamp;
    pair_value[a][b] = ok;
    return ok;
  }

  bool check_dodecads() const {
    std::array<int, 24> pm{};
    for (int i = 0; i < 8; ++i) pm[tg.rcoord[i]] = rmap[i];
    for (int i = 0; i < 16; ++i) pm[tg.xcoord[i]] = xmap[i];
    for (u32 d : tg.dodecads) {
      u32 image = 0;
      for (u32 z = d; z; z &= z - 1) image |= u32(1) << pm[bit(z)];
      if (restrictions.forbidden12[image]) return false;
    }
    return true;
  }

  void mark_planted() {
    if (!planted_codes) return;
    std::array<int, 24> pm{};
    for (int i = 0; i < 8; ++i) pm[tg.rcoord[i]] = rmap[i];
    for (int i = 0; i < 16; ++i) pm[tg.xcoord[i]] = xmap[i];
    for (size_t code = 0; code < planted_codes->size(); ++code) {
      bool same = true;
      for (u32 o : tg.octads) {
        u32 image = 0;
        for (u32 z = o; z; z &= z - 1) image |= u32(1) << pm[bit(z)];
        if (!(*planted_codes)[code].count(image)) {
          same = false;
          break;
        }
      }
      if (same) (*planted_seen)[code] = 1;
    }
  }

  void rdfs(u32 used, int depth) {
    ++r_nodes;
    ++r_depth[depth];
    if (depth == 8) {
      ++nab;
      finish_xmap();
      if (check_dodecads()) ++nabc;
      mark_planted();
      return;
    }
    int p = root_order[depth];
    for (u32 domain = root_domain[p] & ~used; domain; domain &= domain - 1) {
      u32 qb = domain & -domain;
      int q = bit(qb);
      rmap[p] = q;
      if (depth == 1 && !first_pair_allowed(rmap[root_order[0]], q)) continue;
      bool ok = true;
      if (depth != 1) for (int ci : completed_at[depth]) {
        const Constraint& c = mixed[ci];
        u32 root_image = 0;
        for (u32 z = c.rmask; z; z &= z - 1)
          root_image |= u32(1) << rmap[bit(z)];
        if (restrictions.forbidden8[constraint_ximage(ci) | root_image]) {
          ok = false;
          break;
        }
      }
      if (!ok) continue;
      rdfs(used | qb, depth + 1);
    }
  }

  void accept_affine() {
    ++affine_structures;
    prepare_xmap();
    for (int orientation = 0; orientation < 2; ++orientation) {
      for (int p = 0; p < 8; ++p) {
        bool in_anchor = (standard_anchor_rmask >> p) & 1;
        if (orientation) in_anchor = !in_anchor;
        root_domain[p] = in_anchor ? target_anchor : target_anchor_complement;
      }
      rdfs(0, 0);
    }
  }

  static std::array<std::array<u32, 2>, 3> global_cell_pairs(u32 cell) {
    std::array<std::array<u32, 2>, 3> out{};
    u32 first = cell & -cell;
    u32 rest = cell ^ first;
    for (int m = 0; m < 3; ++m) {
      u32 next = rest & -rest;
      rest ^= next;
      out[m][0] = first | next;
      out[m][1] = cell ^ out[m][0];
    }
    return out;
  }

  // Test whether the four cells A, A^c, qi, qj can be the planes of one
  // direction in an allowed AG(4,2).  For fixed matching choices, the coset
  // parity is the xor of the four selected pair-sides.  quad_word stores the
  // allowed predicate for all 36 root-pair choices in parallel.
  bool mixed_quad_exists_r3(uint16_t qi, uint16_t qj) const {
#ifdef PROFILE_QUAD_CALLS_ONLY
    (void)qi; (void)qj;
    return false;
#else
    constexpr u64 GROUP_BASE = 0x111111111ULL;
    std::array<uint16_t, 6> ci{}, cj{};
    uint16_t fi = uint16_t(qi & -qi), fj = uint16_t(qj & -qj);
    uint16_t ri = qi ^ fi, rj = qj ^ fj;
    for (int m = 0; m < 3; ++m) {
      uint16_t ni = uint16_t(ri & -ri), nj = uint16_t(rj & -rj);
      ri ^= ni; rj ^= nj;
      ci[2 * m] = fi | ni; ci[2 * m + 1] = qi ^ ci[2 * m];
      cj[2 * m] = fj | nj; cj[2 * m + 1] = qj ^ cj[2 * m];
    }
    std::array<u64, 3> good_flag{};
    std::array<uint8_t, 162> good;
    int ngood = 0;
    for (int mi = 0; mi < 3; ++mi) for (int mj = 0; mj < 3; ++mj) {
      uint16_t ci0 = ci[2 * mi], ci1 = ci[2 * mi + 1];
      uint16_t cj0 = cj[2 * mj], cj1 = cj[2 * mj + 1];
      u64 w00 = quad_word[ci0 | cj0];
      u64 w01 = quad_word[ci0 | cj1];
      u64 w10 = quad_word[ci1 | cj0];
      u64 w11 = quad_word[ci1 | cj1];
      u64 s00 = w00 & (w00 >> 3), d00 = (w00 >> 1) & (w00 >> 2);
      u64 s01 = w01 & (w01 >> 3), d01 = (w01 >> 1) & (w01 >> 2);
      u64 s10 = w10 & (w10 >> 3), d10 = (w10 >> 1) & (w10 >> 2);
      u64 s11 = w11 & (w11 >> 3), d11 = (w11 >> 1) & (w11 >> 2);
      u64 even = GROUP_BASE & s00 & d01 & d10 & s11;
      u64 odd = GROUP_BASE & d00 & s01 & s10 & d11;
      for (int parity = 0; parity < 2; ++parity) {
        u64 root_matchings = parity ? odd : even;
        while (root_matchings) {
          int root_bit = __builtin_ctzll(root_matchings);
          root_matchings &= root_matchings - 1;
          int root_matching = root_bit >> 2;
          int ma = root_matching / 3;
          int mb = root_matching % 3;
          int id = CosetAlgebra::id(ma, mb, mi, mj, parity);
          good_flag[id >> 6] |= u64(1) << (id & 63);
          good[ngood++] = uint8_t(id);
        }
      }
    }
#ifdef PROFILE_QUAD_FLAGS_ONLY
    return false;
#endif
    for (int i = 0; i < ngood; ++i) {
      int f = good[i];
      for (int word = 0; word < 3; ++word) {
        u64 candidates = good_flag[word] & algebra.later_compatible[f][word];
        while (candidates) {
          int g = 64 * word + __builtin_ctzll(candidates);
          candidates &= candidates - 1;
          int fg = algebra.sum[f][g];
          if ((good_flag[fg >> 6] >> (fg & 63)) & 1) return true;
        }
      }
    }
    return false;
#endif
  }

  static uint16_t pack_root_matchings(u64 sparse) {
    u32 lo = u32(sparse);
    lo = (lo | (lo >> 3)) & 0x03030303U;
    lo = (lo | (lo >> 6)) & 0x000f000fU;
    lo = (lo | (lo >> 12)) & 0x000000ffU;
    return uint16_t(lo | ((sparse >> 24) & 0x100));
  }

  bool mixed_quad_exists_fast(uint16_t qi, uint16_t qj) const {
#ifdef PROFILE_QUAD_CALLS_ONLY
    (void)qi; (void)qj;
    return false;
#else
    constexpr u64 GROUP_BASE = 0x111111111ULL;
    std::array<uint16_t, 6> ci{}, cj{};
    uint16_t fi = uint16_t(qi & -qi), fj = uint16_t(qj & -qj);
    uint16_t ri = qi ^ fi, rj = qj ^ fj;
    for (int m = 0; m < 3; ++m) {
      uint16_t ni = uint16_t(ri & -ri), nj = uint16_t(rj & -rj);
      ri ^= ni; rj ^= nj;
      ci[2 * m] = fi | ni; ci[2 * m + 1] = qi ^ ci[2 * m];
      cj[2 * m] = fj | nj; cj[2 * m + 1] = qj ^ cj[2 * m];
    }
    std::array<uint16_t, 18> good{};
    for (int mi = 0; mi < 3; ++mi) for (int mj = 0; mj < 3; ++mj) {
      uint16_t ci0 = ci[2 * mi], ci1 = ci[2 * mi + 1];
      uint16_t cj0 = cj[2 * mj], cj1 = cj[2 * mj + 1];
      u64 w00 = quad_word[ci0 | cj0];
      u64 w01 = quad_word[ci0 | cj1];
      u64 w10 = quad_word[ci1 | cj0];
      u64 w11 = quad_word[ci1 | cj1];
      u64 s00 = w00 & (w00 >> 3), d00 = (w00 >> 1) & (w00 >> 2);
      u64 s01 = w01 & (w01 >> 3), d01 = (w01 >> 1) & (w01 >> 2);
      u64 s10 = w10 & (w10 >> 3), d10 = (w10 >> 1) & (w10 >> 2);
      u64 s11 = w11 & (w11 >> 3), d11 = (w11 >> 1) & (w11 >> 2);
      u64 even = GROUP_BASE & s00 & d01 & d10 & s11;
      u64 odd = GROUP_BASE & d00 & s01 & s10 & d11;
      good[2 * (3 * mi + mj)] = pack_root_matchings(even);
      good[2 * (3 * mi + mj) + 1] = pack_root_matchings(odd);
    }
#ifdef PROFILE_QUAD_FLAGS_ONLY
    return false;
#endif
    return algebra.mask_completion_exists(good);
#endif
  }

  bool mixed_quad_exists(uint16_t qi, uint16_t qj) const {
    return round3 ? mixed_quad_exists_r3(qi, qj)
                  : mixed_quad_exists_fast(qi, qj);
  }

  bool cached_mixed_quad_exists(uint16_t qi, uint16_t qj) {
    unsigned a = choices.tetrad_rank[qi], b = choices.tetrad_rank[qj];
    if (a > b) std::swap(a, b);
    size_t key = size_t(b) * (b - 1) / 2 + a;
    int shift = 2 * (key & 31);
    size_t word = key >> 5;
    unsigned cached = (quad_cache[word] >> shift) & 3;
    if (cached) {
      ++quad_cache_hits;
      bool answer = cached == 2;
      quad_cache_true_hits += answer;
      return answer;
    }
    ++quad_cache_misses;
    bool answer = mixed_quad_exists(qi, qj);
    quad_cache[word] |= u64(answer ? 2 : 1) << shift;
    return answer;
  }

  void extend_partition(uint16_t q0, uint16_t q1, uint16_t q2, uint16_t q3) {
    const uint16_t b0 = q1 | q3;
    const uint16_t b1 = q2 | q3;
    std::array<std::array<uint16_t, 3>, 4> pair{};
    const std::array<uint16_t, 4> cell{q0, q1, q2, q3};
    for (int i = 0; i < 4; ++i) {
      u32 z = cell[i];
      uint16_t first = uint16_t(z & -z);
      z ^= first;
      for (int j = 0; j < 3; ++j) {
        uint16_t next = uint16_t(z & -z);
        z ^= next;
        pair[i][j] = first | next;
      }
    }
    std::array<uint16_t, 9> left{}, right{};
    for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
      left[3 * a + b] = pair[0][a] | pair[1][b];
      right[3 * a + b] = pair[2][a] | pair[3][b];
    }
    std::array<uint16_t, 162> good_rep{};
    std::array<u64, 3> good_flag{};
    std::array<uint8_t, 162> good{};
    std::array<uint8_t, 162> flag{};
    std::array<uint16_t, 162> all_rep{};
    const uint8_t* __restrict hg = hgood_byte.data();
    uint16_t b01 = b0 ^ b1;
    int key = 0;
    for (int ab = 0; ab < 9; ++ab) {
      for (int cd = 0; cd < 9; ++cd) {
      uint16_t x0 = left[ab] | right[cd];
      uint16_t x1 = x0 ^ q3;
      all_rep[key] = x0;
      flag[key++] = hg[x0] & hg[x0 ^ b0] & hg[x0 ^ b1] & hg[x0 ^ b01];
      all_rep[key] = x1;
      flag[key++] = hg[x1] & hg[x1 ^ b0] & hg[x1 ^ b1] & hg[x1 ^ b01];
      }
    }
    int ngood = 0;
    for (key = 0; key < 162; ++key) if (flag[key]) {
      good_flag[key >> 6] |= u64(1) << (key & 63);
      good[ngood] = uint8_t(key);
      good_rep[ngood++] = all_rep[key];
    }
    cosets_tested += 162;
    good_cosets += ngood;
#ifndef PROFILE_FLAGS_ONLY
    for (int i = 0; i < ngood; ++i) for (int j = i + 1; j < ngood; ++j) {
      int f = good[i], g = good[j];
      int fg = algebra.sum[f][g];
      if (fg == 255 || g >= fg || !((good_flag[fg >> 6] >> (fg & 63)) & 1)) continue;
      basis[0] = b0;
      basis[1] = b1;
      basis[2] = good_rep[i];
      basis[3] = good_rep[j];
      for (int k = 0; k < 4; ++k) if (basis[k] & 1) basis[k] ^= 0xffff;
#ifdef PROFILE_NO_ROOT
      ++affine_structures;
#else
      accept_affine();
#endif
    }
#endif
  }

  void enumerate_partitions() {
    auto full_range = choices[0xffff];
    for (const uint16_t* p0 = full_range.first; p0 != full_range.second; ++p0) {
      uint16_t q0 = *p0;
      ++q0_nodes;
      if (!qgood_byte[q0]) continue;
      uint16_t rem1 = q0 ^ 0xffff;
      auto r1 = choices[rem1];
      for (const uint16_t* p1 = r1.first; p1 != r1.second; ++p1) {
        uint16_t q1 = *p1;
        ++q1_nodes;
        if (!qgood_byte[q1] || !hgood_byte[q0 | q1]) continue;
        if (!no_quad) {
          ++quad1_tested;
          if (!cached_mixed_quad_exists(q0, q1)) continue;
          ++quad1_passed;
        }
#ifdef PROFILE_QUAD1_ONLY
        continue;
#endif
        uint16_t rem2 = rem1 ^ q1;
        auto r2 = choices[rem2];
        for (const uint16_t* p2 = r2.first; p2 != r2.second; ++p2) {
          uint16_t q2 = *p2;
          ++q2_nodes;
          uint16_t q3 = rem2 ^ q2;
          if (!qgood_byte[q2] || !qgood_byte[q3] ||
              !hgood_byte[q0 | q2] || !hgood_byte[q0 | q3]) continue;
          if (!no_quad) {
            ++quad2_tested;
            if (!cached_mixed_quad_exists(q0, q2) || !cached_mixed_quad_exists(q0, q3) ||
                !cached_mixed_quad_exists(q1, q2) || !cached_mixed_quad_exists(q1, q3) ||
                !cached_mixed_quad_exists(q2, q3)) continue;
            ++quad2_passed;
          }
          ++u_survivors;
#ifndef PROFILE_PARTITIONS_ONLY
          extend_partition(q0, q1, q2, q3);
#endif
        }
      }
    }
  }

  void prepare_root(u32 root) {
    int ir = 0, ix = 0;
    for (int q = 0; q < 24; ++q) {
      if ((root >> q) & 1) r_target[ir++] = q;
      else x_target[ix++] = q;
    }
    local_global.fill(0);
    for (u32 m = 1; m < 65536; ++m) {
      u32 low = m & -m;
      local_global[m] = local_global[m ^ low] | (u32(1) << x_target[bit(low)]);
    }
    hgood.words.fill(0);
    qgood.words.fill(0);
    hgood_byte.fill(0);
    qgood_byte.fill(0);
    for (uint16_t m : choices.octads) {
      u32 a = local_global[m];
      if (!restrictions.forbidden8[a] &&
          !restrictions.forbidden8[(ALL24 ^ root) ^ a]) {
        hgood.set(uint16_t(m));
        hgood_byte[m] = 1;
      }
    }
    std::array<u32, 256> global_partition{};
    std::array<int, 256> partition_score{};
    partition_score.fill(1000000);
    for (int m = 0; m < 256; ++m) if (pc(u32(m)) == 4 && (m & 1)) {
      u32 a = 0;
      for (int i = 0; i < 8; ++i) if ((m >> i) & 1) a |= u32(1) << r_target[i];
      global_partition[m] = a;
      int score = 0;
      for (uint16_t q : choices.tetrads) {
        u32 gq = local_global[q];
        score += !restrictions.forbidden8[a | gq] &&
                 !restrictions.forbidden8[(root ^ a) | gq];
      }
      partition_score[m] = score;
    }
    int anchor_local = 0;
    for (int m = 0; m < 256; ++m)
      if (partition_score[m] < partition_score[anchor_local]) anchor_local = m;
    int minimum_partition_score = partition_score[anchor_local];
    int best_density = 1000000;
    if (!no_quad) for (int m = 0; m < 256; ++m) if (partition_score[m] <= minimum_partition_score + 8) {
      const auto ap = global_cell_pairs(global_partition[m]);
      const auto bp = global_cell_pairs(root ^ global_partition[m]);
      int density = 0;
      for (int sample = 0; sample < 8; ++sample) {
        uint16_t w = choices.tetrads[(sample * choices.tetrads.size()) / 8];
        u32 gw = local_global[w];
        for (int ma = 0; ma < 3; ++ma) for (int mb = 0; mb < 3; ++mb)
          for (int sa = 0; sa < 2; ++sa) for (int sb = 0; sb < 2; ++sb)
            density += !restrictions.forbidden8[ap[ma][sa] | bp[mb][sb] | gw];
      }
      if (density < best_density) {
        best_density = density;
        anchor_local = m;
      }
    }
    target_anchor = global_partition[anchor_local];
    target_anchor_complement = root ^ target_anchor;
    for (uint16_t m : choices.tetrads) {
      u32 q = local_global[m];
      if (!restrictions.forbidden8[target_anchor | q] &&
          !restrictions.forbidden8[target_anchor_complement | q]) {
        qgood.set(m);
        qgood_byte[m] = 1;
      }
    }
    if (!no_quad) {
      quad_cache.fill(0);
      quad_word.fill(0);
      const auto ap = global_cell_pairs(target_anchor);
      const auto bp = global_cell_pairs(target_anchor_complement);
      for (uint16_t w : choices.tetrads) {
        u64 allowed = 0;
        u32 gw = local_global[w];
        for (int ma = 0; ma < 3; ++ma) for (int mb = 0; mb < 3; ++mb)
          for (int sa = 0; sa < 2; ++sa) for (int sb = 0; sb < 2; ++sb) {
            int pos = 4 * (3 * ma + mb) + 2 * sa + sb;
            if (!restrictions.forbidden8[ap[ma][sa] | bp[mb][sb] | gw])
              allowed |= u64(1) << pos;
          }
        quad_word[w] = allowed;
      }
    }
  }

  void run_root(u32 root) {
    auto start = std::chrono::steady_clock::now();
    prepare_root(root);
    table_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    start = std::chrono::steady_clock::now();
    enumerate_partitions();
    enumerate_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  }

  void run() {
    if (fixed_pentad) {
      chosen_pentad = 0x1f;
    } else {
    std::vector<std::pair<int, u32>> pentad_candidates;
    pentad_candidates.reserve(choices.pentads24.size());
    for (u32 p : choices.pentads24) {
      std::array<int, 19> outside{};
      int n = 0, allowed = 0;
      for (int q = 0; q < 24; ++q) if (!((p >> q) & 1)) outside[n++] = q;
      for (int i = 0; i < 17; ++i) for (int j = i + 1; j < 18; ++j)
        for (int k = j + 1; k < 19; ++k) {
          u32 root = p | (u32(1) << outside[i]) | (u32(1) << outside[j]) |
                     (u32(1) << outside[k]);
          allowed += !restrictions.forbidden8[root];
        }
      pentad_candidates.push_back({allowed, p});
    }
    std::sort(pentad_candidates.begin(), pentad_candidates.end());
    std::vector<std::pair<u64, u32>> proxy_candidates;
    int candidate_count = 0;
    if (no_quad) {
      candidate_count = std::min(64, int(pentad_candidates.size()));
    } else {
      while (candidate_count < int(pentad_candidates.size()) && candidate_count < 64 &&
             pentad_candidates[candidate_count].first == pentad_candidates.front().first)
        ++candidate_count;
    }
    for (int candidate = 0; candidate < candidate_count; ++candidate) {
      u32 p = pentad_candidates[candidate].second;
      std::array<int, 19> p_outside{};
      int pn = 0;
      for (int q = 0; q < 24; ++q) if (!((p >> q) & 1)) p_outside[pn++] = q;
      u64 score = 0;
      for (int i = 0; i < 17; ++i) for (int j = i + 1; j < 18; ++j)
        for (int k = j + 1; k < 19; ++k) {
          u32 root = p | (u32(1) << p_outside[i]) | (u32(1) << p_outside[j]) |
                     (u32(1) << p_outside[k]);
          if (restrictions.forbidden8[root]) continue;
          std::array<int, 16> x{};
          int xn = 0;
          for (int q = 0; q < 24; ++q) if (!((root >> q) & 1)) x[xn++] = q;
          int good = 0;
          for (int sample = 0; sample < 64; ++sample) {
            uint16_t m = choices.octads[(sample * choices.octads.size()) / 64];
            u32 image = 0;
            for (u32 z = m; z; z &= z - 1) image |= u32(1) << x[bit(z)];
            good += !restrictions.forbidden8[image] &&
                    !restrictions.forbidden8[(ALL24 ^ root) ^ image];
          }
          score += no_quad ? u64(good) * good * good : u64(good) * good;
        }
      proxy_candidates.push_back({score, p});
    }
    std::sort(proxy_candidates.begin(), proxy_candidates.end());
    chosen_pentad = proxy_candidates.front().second;
    }
    std::array<int, 19> outside{};
    int n = 0;
    for (int q = 0; q < 24; ++q)
      if (!((chosen_pentad >> q) & 1)) outside[n++] = q;
    for (int i = 0; i < 17; ++i) for (int j = i + 1; j < 18; ++j)
      for (int k = j + 1; k < 19; ++k) {
        u32 root = chosen_pentad | (u32(1) << outside[i]) |
                   (u32(1) << outside[j]) | (u32(1) << outside[k]);
        if (restrictions.forbidden8[root]) continue;
        ++roots;
        run_root(root);
      }
  }
};

std::array<u64, 12> matrix_from_record(const unsigned char* rec) {
  std::array<u64, 12> rows{};
  for (int i = 0; i < 12; ++i) {
    std::array<unsigned char, 24> row{};
    for (int j = 0; j < 24; ++j) {
      int e = 24 * i + j;
      row[j] = (rec[21 + e / 4] >> (2 * (e % 4))) & 3;
    }
    rows[i] = pack_row(row);
  }
  return rows;
}

std::array<u64, 12> read_text_matrix(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open matrix: " + path);
  std::array<u64, 12> rows{};
  std::string s;
  for (int i = 0; i < 12; ++i) {
    if (!(in >> s) || s.size() != 24) throw std::runtime_error("bad matrix file");
    std::array<unsigned char, 24> row{};
    for (int j = 0; j < 24; ++j) {
      if (s[j] < '0' || s[j] > '3') throw std::runtime_error("bad matrix digit");
      row[j] = s[j] - '0';
    }
    rows[i] = pack_row(row);
  }
  return rows;
}

u64 splitmix64(u64& x) {
  u64 z = (x += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

u32 permute_mask(u32 m, const std::array<int, 24>& perm) {
  u32 out = 0;
  for (u32 z = m; z; z &= z - 1) out |= u32(1) << perm[bit(z)];
  return out;
}

std::unordered_set<u32> plant(const TemplateGolay& tg, Restrictions& r, u64 seed) {
  std::array<int, 24> perm{};
  std::iota(perm.begin(), perm.end(), 0);
  for (int i = 23; i > 0; --i) {
    int j = int(splitmix64(seed) % u64(i + 1));
    std::swap(perm[i], perm[j]);
  }
  std::unordered_set<u32> planted;
  planted.reserve(1024);
  for (u32 o : tg.octads) {
    u32 q = permute_mask(o, perm);
    r.forbidden8[q] = 0;
    planted.insert(q);
  }
  for (u32 d : tg.dodecads) r.forbidden12[permute_mask(d, perm)] = 0;
  return planted;
}

struct Args {
  std::string classes, list, matrix;
  u64 from = 0, to = 0;
  u64 seed = 0x72c0deULL;
  u32 index = 0;
  int plants = 0;
  bool have_range = false, have_index = false, safe = false, fixed_pentad = false;
  bool no_quad = false, round3 = false;
};

Args parse_args(int argc, char** argv) {
  Args a;
  for (int i = 1; i < argc; ++i) {
    std::string s = argv[i];
    auto value = [&]() -> std::string {
      if (++i == argc) throw std::runtime_error("missing value after " + s);
      return argv[i];
    };
    if (s == "--classes") a.classes = value();
    else if (s == "--list") a.list = value();
    else if (s == "--matrix") a.matrix = value();
    else if (s == "--from") { a.from = std::stoull(value()); a.have_range = true; }
    else if (s == "--to") { a.to = std::stoull(value()); a.have_range = true; }
    else if (s == "--index") { a.index = u32(std::stoul(value())); a.have_index = true; }
    else if (s == "--planted") a.plants = 1;
    else if (s == "--plant") a.plants = std::stoi(value());
    else if (s == "--seed") a.seed = std::stoull(value());
    else if (s == "--safe") a.safe = true;
    else if (s == "--no-quad") a.no_quad = true;
    else if (s == "--r3") a.round3 = true;
    else if (s == "--fixed-pentad") a.fixed_pentad = true;
    else throw std::runtime_error("unknown argument: " + s);
  }
  if (!a.matrix.empty()) {
    if (!a.classes.empty() || !a.list.empty()) throw std::runtime_error("choose matrix or classes/list");
  } else {
    if (a.classes.empty() || (!a.have_index && (a.list.empty() || !a.have_range || a.to < a.from)))
      throw std::runtime_error("need --classes and either --index I or --list --from A --to B");
  }
  if (a.plants < 0 || a.plants > 6) throw std::runtime_error("--plant must be between 0 and 6");
  if (a.round3 && a.no_quad) throw std::runtime_error("choose --r3 or --no-quad, not both");
  return a;
}

void solve_one(u32 index, const std::array<u64, 12>& rows, int plants, u64 seed,
               bool safe, bool fixed_pentad, bool no_quad, bool round3,
               const TemplateGolay& tg) {
  auto start = std::chrono::steady_clock::now();
  Restrictions restrictions;
  restrictions.build(rows);
  double restriction_sec =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  std::unordered_set<u32> planted_octads;
  std::vector<std::unordered_set<u32>> planted_codes;
  if (plants) {
    planted_octads.reserve(size_t(plants) * 800);
    planted_codes.reserve(plants);
    for (int j = 0; j < plants; ++j) {
      auto one = plant(tg, restrictions,
                       seed ^ index ^ (0x9e3779b97f4a7c15ULL * u64(j)));
      planted_octads.insert(one.begin(), one.end());
      planted_codes.push_back(std::move(one));
    }
  }
  if (safe) {
    AffineSearch search(tg, restrictions);
    if (plants) search.planted_octads = &planted_octads;
    search.run();
    double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::cout << index << ' ' << search.nab << ' ' << search.nabc << '\n';
    std::cout.flush();
    std::cerr << "# safe index=" << index << " seconds=" << sec
              << " restriction_seconds=" << restriction_sec
              << " affine_structures=" << search.affine_structures
              << " affine_nodes=" << search.affine_nodes << " depths="
              << search.depth_nodes[0] << ',' << search.depth_nodes[1] << ','
              << search.depth_nodes[2] << ',' << search.depth_nodes[3] << ','
              << search.depth_nodes[4] << " r_nodes=" << search.r_nodes
              << " supports=" << restrictions.s8_count << ',' << restrictions.s10_count
              << ',' << restrictions.s12_count;
    if (plants) std::cerr << " planted_found=" << (search.planted_found ? "yes" : "NO");
    std::cerr << '\n';
    if (plants && (search.nab != u64(plants) || search.nabc != u64(plants)))
      throw std::runtime_error("safe planted count differs from requested k");
    return;
  }
  static const TetradChoices choices;
  static const CosetAlgebra algebra;
  static const bool reference_quads_verified = [&]() {
    verify_reference_quads(tg, choices, algebra);
    return true;
  }();
  (void)reference_quads_verified;
  FastSearch search(tg, restrictions, choices, algebra, fixed_pentad, no_quad, round3);
  std::vector<uint8_t> planted_seen(plants, 0);
  if (plants) {
    search.planted_codes = &planted_codes;
    search.planted_seen = &planted_seen;
  }
  search.run();
  if (plants)
    search.planted_found =
        std::find(planted_seen.begin(), planted_seen.end(), 0) == planted_seen.end();
  double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  std::cout << index << ' ' << search.nab << ' ' << search.nabc << '\n';
  std::cout.flush();
  std::cerr << "# fast index=" << index << " seconds=" << sec
            << " restriction_seconds=" << restriction_sec
            << " table_seconds=" << search.table_seconds
            << " enumerate_seconds=" << search.enumerate_seconds
            << " pentad=" << search.chosen_pentad
            << " roots=" << search.roots << " qnodes=" << search.q0_nodes << ','
            << search.q1_nodes << ',' << search.q2_nodes
            << " quad1=" << search.quad1_tested << ',' << search.quad1_passed
            << " quad2=" << search.quad2_tested << ',' << search.quad2_passed
            << " qcache=" << search.quad_cache_hits << ',' << search.quad_cache_misses
            << ',' << search.quad_cache_true_hits
            << " U=" << search.u_survivors << " cosets=" << search.cosets_tested
            << " good_cosets=" << search.good_cosets
            << " affine_structures=" << search.affine_structures
            << " r_nodes=" << search.r_nodes << " rdepth=";
  for (int d = 0; d <= 8; ++d) std::cerr << (d ? "," : "") << search.r_depth[d];
  std::cerr
            << " supports=" << restrictions.s8_count << ',' << restrictions.s10_count
            << ',' << restrictions.s12_count;
  if (plants) std::cerr << " planted_found=" << (search.planted_found ? "yes" : "NO");
  std::cerr << '\n';
  if (plants && (search.nab != u64(plants) || search.nabc != u64(plants) ||
                 std::find(planted_seen.begin(), planted_seen.end(), 0) != planted_seen.end()))
    throw std::runtime_error("fast planted count differs from requested k");
}

} // namespace

int main(int argc, char** argv) {
  try {
    Args args = parse_args(argc, argv);
    TemplateGolay tg;
    if (!args.matrix.empty()) {
      solve_one(0, read_text_matrix(args.matrix), args.plants, args.seed,
                args.safe, args.fixed_pentad, args.no_quad, args.round3, tg);
      return 0;
    }
    std::ifstream list(args.list, std::ios::binary);
    std::ifstream classes(args.classes, std::ios::binary);
    if (!classes) throw std::runtime_error("cannot open classes");
    if (args.have_index) {
      std::array<unsigned char, 93> rec{};
      classes.seekg(std::streamoff(93) * args.index);
      classes.read(reinterpret_cast<char*>(rec.data()), rec.size());
      if (!classes) throw std::runtime_error("class index is out of bounds");
      solve_one(args.index, matrix_from_record(rec.data()), args.plants, args.seed,
                args.safe, args.fixed_pentad, args.no_quad, args.round3, tg);
      return 0;
    }
    if (!list) throw std::runtime_error("cannot open list");
    list.seekg(0, std::ios::end);
    u64 entries = u64(list.tellg()) / 4;
    if (args.to > entries) throw std::runtime_error("list range is out of bounds");
    for (u64 pos = args.from; pos < args.to; ++pos) {
      unsigned char ib[4];
      list.seekg(std::streamoff(4 * pos));
      list.read(reinterpret_cast<char*>(ib), 4);
      u32 index = u32(ib[0]) | (u32(ib[1]) << 8) | (u32(ib[2]) << 16) | (u32(ib[3]) << 24);
      std::array<unsigned char, 93> rec{};
      classes.seekg(std::streamoff(93) * index);
      classes.read(reinterpret_cast<char*>(rec.data()), rec.size());
      if (!classes) throw std::runtime_error("class index is out of bounds");
      solve_one(index, matrix_from_record(rec.data()), args.plants, args.seed,
                args.safe, args.fixed_pentad, args.no_quad, args.round3, tg);
    }
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << '\n';
    return 1;
  }
}
