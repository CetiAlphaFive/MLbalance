// SPEC 26: survival forests.  Plain C++ (no R API): the growth (surv.cpp) runs in workers.
#ifndef FRF_SURV_H
#define FRF_SURV_H
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <vector>

namespace frf {

// Rule codes.  Mode 0 (ranger): kSvLogrank, kSvC, kSvCIgnoreTies, kSvExtra (logrank on
// SPEC 17 draws), kSvMaxstat (SPEC 30.6).  Mode 1 (grf): kSvGrf, kSvGrfFast.
enum : int {
  kSvLogrank = 0,
  kSvC = 1,
  kSvCIgnoreTies = 2,
  kSvExtra = 3,
  kSvMaxstat = 4,
  kSvGrf = 10,
  kSvGrfFast = 11
};

struct SurvSpec {
  int mode = 0;               // 0 ranger, 1 grf
  int rule = kSvLogrank;
  uint32_t D = 0;             // grid size
  const int* tix = nullptr;   // ranger: a_i in 0..D (SPEC 26.2); grf: Y.relabeled in 0..D
  const int* status = nullptr;  // 0 / 1
  const double* time = nullptr;  // raw times (ranger: pure check, C rule)
  double alpha = 0.0;         // grf: failures per child >= max(ceil(m alpha), 1)
};

// Per-builder scratch (sized at the first tree).
struct SurvScratch {
  std::vector<uint32_t> ev;        // ranger: the node's event time indices, ascending
  std::vector<uint32_t> g;         // per local row: g_i (0..K)
  std::vector<uint8_t> e;          // per local row: event
  std::vector<uint32_t> w;         // per local row: weight
  std::vector<uint64_t> cN, dN;    // node: per g, sum w and sum w e
  std::vector<double> Yd;          // node at-risk per g (double), 1..K
  std::vector<double> nw, dw;      // grf: d/Y and (Y - d) / (Y - 1) * d / Y^2
  std::vector<double> lam;         // Lambda per g (cumulated d/Y)
  std::vector<uint64_t> cL, dL;    // left, per g
  std::vector<uint64_t> cA, dA;    // scratch sums, per g
  std::vector<uint64_t> cNA, dNA;  // the variable's missing rows, per g
  std::vector<uint64_t> cat;       // factor: per category x (K + 1): c then d blocks
  std::vector<double> fsum, fw;    // factor: score sums, weights per category
  std::vector<uint32_t> code;      // per local row: code
  std::vector<std::pair<uint32_t, uint32_t>> ord;  // (code, local row)
  std::vector<uint32_t> list, bin;  // present codes; per code: 1 + index (zero between)
  std::vector<double> lsum, fl;     // grf fast: per local row lambda; per-code sums
  std::vector<int64_t> diff;       // C rule: per split position
  std::vector<uint64_t> nleft;     // C rule: left counts per split position
  uint32_t K = 0;                  // number of node event levels
  uint64_t N = 0;                  // node weight
  uint64_t F = 0;                  // grf: failures in the node
  uint64_t mf = 0;                 // grf: failures per child
  double gamma = 0.0;              // grf fast: sum of Lambda over the node
};

// Harrell's C (ranger's computeConcordanceIndex) of m rows: c2 = twice the concordance,
// P = the permissible pairs, both exact integers.  O(m log m).  idx, rk, bit: scratch.
struct CIndexScratch {
  std::vector<uint32_t> idx, rk;
  std::vector<int64_t> bit;
  std::vector<double> rv;
};
inline void harrell_c(const double* time, const int* status, const double* risk, size_t m,
                      CIndexScratch& s, int64_t& c2, int64_t& P) {
  c2 = 0;
  P = 0;
  if (m < 2) return;
  // risk ranks (exact equality = equal rank)
  s.rv.assign(risk, risk + m);
  std::sort(s.rv.begin(), s.rv.end());
  s.rv.erase(std::unique(s.rv.begin(), s.rv.end()), s.rv.end());
  const size_t R = s.rv.size();
  s.rk.resize(m);
  for (size_t i = 0; i < m; ++i)
    s.rk[i] = static_cast<uint32_t>(std::lower_bound(s.rv.begin(), s.rv.end(), risk[i]) -
                                    s.rv.begin());
  s.idx.resize(m);
  std::iota(s.idx.begin(), s.idx.end(), 0u);
  std::sort(s.idx.begin(), s.idx.end(), [&](uint32_t a, uint32_t b) {
    return time[a] < time[b] || (time[a] == time[b] && a < b);
  });
  s.bit.assign(R + 1, 0);
  auto add = [&](uint32_t r) {
    for (size_t k = r + 1; k <= R; k += k & (0 - k)) ++s.bit[k];
  };
  auto prefix = [&](uint32_t r) {  // number inserted with rank < r
    int64_t a = 0;
    for (size_t k = r; k > 0; k -= k & (0 - k)) a += s.bit[k];
    return a;
  };
  int64_t inserted = 0;
  size_t hi = m;
  while (hi > 0) {
    size_t lo = hi - 1;
    const double tg = time[s.idx[lo]];
    while (lo > 0 && time[s.idx[lo - 1]] == tg) --lo;
    // rows idx[lo, hi) share the time tg; every inserted row has a larger time
    int64_t ev = 0, ce = 0;
    for (size_t q = lo; q < hi; ++q) {
      const uint32_t i = s.idx[q];
      if (status[i] != 1) {
        ++ce;
        continue;
      }
      ++ev;
      const uint32_t r = s.rk[i];
      const int64_t less = prefix(r);
      const int64_t eq = prefix(r + 1) - less;
      P += inserted;
      c2 += 2 * less + eq;
    }
    if (ev > 0 && ce > 0) {  // tied times, one event and one censored: 0.5 on equal risk
      P += ev * ce;
      // equal-risk event / censored pairs within the group (sort the group by rank)
      std::vector<std::pair<uint32_t, uint8_t>> gr;
      gr.reserve(hi - lo);
      for (size_t q = lo; q < hi; ++q) {
        const uint32_t i = s.idx[q];
        gr.emplace_back(s.rk[i], static_cast<uint8_t>(status[i] == 1));
      }
      std::sort(gr.begin(), gr.end());
      for (size_t a = 0; a < gr.size();) {
        size_t b = a;
        int64_t e1 = 0, c1 = 0;
        while (b < gr.size() && gr[b].first == gr[a].first) {
          if (gr[b].second) ++e1;
          else ++c1;
          ++b;
        }
        c2 += e1 * c1;
        a = b;
      }
    }
    for (size_t q = lo; q < hi; ++q) add(s.rk[s.idx[q]]);
    inserted += static_cast<int64_t>(hi - lo);
    hi = lo;
  }
}

}  // namespace frf
#endif
