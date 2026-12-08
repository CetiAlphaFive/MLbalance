// Permutation importance (SPEC 12): Breiman's OOB mean decrease in accuracy, per tree.
// Plain C++ only (no R API): runs in worker threads, one tree per call, results written
// to the tree's own slots (so the output never depends on the thread count).
//
// Fast path.  Permuting x_j can only change the prediction of an OOB row whose path
// passes a node splitting on j.  One base descent records every OOB row's path as
// (row position a, node k) entries, in row order then depth order, bucketed by the node's
// variable (a stable counting sort).  For variable j the bucket is walked in that order:
// at each j-node on a row's path the permuted value either takes the same branch (the
// path is unchanged down to the row's next j-node, its next entry) or the other one (the
// row re-descends from the other child with the permuted x_j, at every deeper j-node
// too, and its later entries are skipped).  So the changed rows are met in increasing
// row order, as SPEC 12 sums them, and the work per tree is O(n_t * depth) entries plus
// the re-descents, not p * n_t * depth.
#ifndef FRF_IMPORTANCE_H
#define FRF_IMPORTANCE_H

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>

#include "descent.h"
#include "forest.h"
#include "rng.h"

namespace frf {

// SPEC 29.2: one summed row's term (local importance), kept per tree.
struct LocalTerm {
  uint32_t row;
  uint32_t var;
  double term;
};

struct PermScratch {
  std::vector<uint32_t> O;     // OOB rows, ascending
  std::vector<double> base;    // the tree's own prediction per position a
  std::vector<uint64_t> ent;   // path entries (a << 32 | k), row then depth order
  std::vector<uint32_t> evar;  // the variable of each entry
  std::vector<uint64_t> bkt;   // entries bucketed by variable (stable)
  std::vector<uint32_t> off;   // bucket offsets, p + 1
  std::vector<uint32_t> pi;    // the permutation pi_tj
};

// From node k down to a leaf, with x_j replaced by xj.
template <int kMode, class View>
inline uint32_t descend_sub(const View& t, const double* x, size_t ld, size_t row, uint32_t j,
                            double xj, uint32_t k) {
  for (uint32_t left = t.left(k); left != 0; left = t.left(k)) {
    const uint32_t v = t.var(k);
    k = left + go_right<kMode>(t, k, v == j ? xj : x[v * ld + row]);
  }
  return k;
}

// Tree t's d_tj for every j into d[0..p) (NaN when n_t = 0); returns n_t.  x is the raw
// training matrix (column-major, ld = n; factor columns hold 0-based level indices, a
// missing value is NaN), descended as the OOB predictions are (kMode as descent.h).
// src (debug only, else null): resized to n_t * p, column j = the 1-based rows O_t[pi(a)].
template <int kMode, class View>
uint32_t perm_tree(const View& tv, const Tree& tr, const double* x, size_t n, size_t p,
                   const int* ycls, const double* yreg, uint64_t tk, PermScratch& s, double* d,
                   std::vector<int32_t>* src, bool honest = false,
                   const double* lprob = nullptr, uint32_t K = 0,
                   std::vector<LocalTerm>* loc = nullptr) {
  // SPEC 20.3 (lprob set): the prediction is the leaf's proportion of the row's own class,
  // and the per-row term is (1 - p_perm)^2 - (1 - p_base)^2 (ranger's probability trees).
  // O_t: the rows with w_i = 0, increasing.
  s.O.clear();
  for (size_t wd = 0; wd < tr.oob_bits.size(); ++wd) {
    uint64_t bits = tr.oob_bits[wd];
    while (bits) {
      s.O.push_back(static_cast<uint32_t>(wd * 64 + __builtin_ctzll(bits)));
      bits &= bits - 1;
    }
  }
  (void)n;

  // Base descent: each row's own prediction, and its path entries.  SPEC 13 (honest):
  // a row whose own prediction is empty (NaN leaf) leaves O_t, with its entries.
  const uint32_t n0 = static_cast<uint32_t>(s.O.size());
  s.base.resize(n0);
  s.ent.clear();
  s.evar.clear();
  uint32_t kept = 0;
  for (uint32_t q = 0; q < n0; ++q) {
    const size_t i = s.O[q];
    const size_t e_mark = s.ent.size();
    uint32_t k = 0;
    for (uint32_t left = tv.left(k); left != 0; left = tv.left(k)) {
      const uint32_t v = tv.var(k);
      s.ent.push_back(static_cast<uint64_t>(kept) << 32 | k);
      s.evar.push_back(v);
      k = left + go_right<kMode>(tv, k, x[v * n + i]);
    }
    const double bv = tv.value(k);
    if (honest && bv != bv) {
      s.ent.resize(e_mark);
      s.evar.resize(e_mark);
      continue;
    }
    s.O[kept] = static_cast<uint32_t>(i);
    s.base[kept++] = lprob != nullptr ? lprob[static_cast<size_t>(k) * K + ycls[i]] : bv;
  }
  s.O.resize(kept);
  const uint32_t nt = kept;
  if (src != nullptr) src->assign(static_cast<size_t>(nt) * p, 0);
  if (nt == 0) {
    for (size_t j = 0; j < p; ++j) d[j] = std::numeric_limits<double>::quiet_NaN();
    return 0;
  }
  // Stable counting sort of the entries by variable.
  s.off.assign(p + 1, 0);
  for (uint32_t v : s.evar) ++s.off[v + 1];
  for (size_t j = 0; j < p; ++j) s.off[j + 1] += s.off[j];
  s.bkt.resize(s.ent.size());
  {
    std::vector<uint32_t>& pos = s.pi;  // reused as the fill cursors
    pos.assign(s.off.begin(), s.off.end() - 1);
    for (size_t e = 0; e < s.ent.size(); ++e) s.bkt[pos[s.evar[e]]++] = s.ent[e];
  }

  s.pi.resize(nt);
  for (size_t j = 0; j < p; ++j) {
    const uint32_t e0 = s.off[j], e1 = s.off[j + 1];
    if (e0 == e1 && src == nullptr) {  // no node splits on j: nothing can change
      d[j] = 0.0;
      continue;
    }
    // pi_tj: Fisher-Yates from the high index down (SPEC 12, 9c).
    uint32_t* pi = s.pi.data();
    std::iota(pi, pi + nt, 0u);
    Stream st(perm_key(tk, j));
    for (uint32_t a = nt - 1; a > 0; --a) {
      const uint32_t b = st.bounded(a + 1);
      const uint32_t tmp = pi[a];
      pi[a] = pi[b];
      pi[b] = tmp;
    }
    if (src != nullptr) {
      int32_t* sj = src->data() + j * nt;
      for (uint32_t a = 0; a < nt; ++a) sj[a] = static_cast<int32_t>(s.O[pi[a]]) + 1;
    }
    const double* xj = x + j * n;
    int64_t count = 0;  // classification: sum of [base = y] - [perm = y]
    double sum = 0.0;   // regression
    uint32_t skip = 0xFFFFFFFFu;
    for (uint32_t e = e0; e < e1; ++e) {
      const uint32_t a = static_cast<uint32_t>(s.bkt[e] >> 32);
      if (a == skip) continue;
      const uint32_t k = static_cast<uint32_t>(s.bkt[e]);
      const size_t i = s.O[a];
      const double xp = xj[s.O[pi[a]]];
      const uint32_t rp = go_right<kMode>(tv, k, xp);
      if (rp == go_right<kMode>(tv, k, xj[i])) continue;  // same branch: next j-node
      skip = a;
      const uint32_t leaf = descend_sub<kMode>(tv, x, n, i, static_cast<uint32_t>(j), xp,
                                               tv.left(k) + rp);
      const double yb = s.base[a];
      if (lprob != nullptr) {  // SPEC 20.3
        const double pn = lprob[static_cast<size_t>(leaf) * K + ycls[i]];
        if (pn == yb) continue;
        if (honest && pn != pn) continue;
        const double e1p = 1.0 - pn;
        const double e0p = 1.0 - yb;
        const double tm = e1p * e1p - e0p * e0p;
        sum += tm;
        if (loc != nullptr) loc->push_back({static_cast<uint32_t>(i), static_cast<uint32_t>(j), tm});
        continue;
      }
      const double yn = tv.value(leaf);
      if (yn == yb) continue;  // unchanged prediction: not summed
      if (honest && yn != yn) continue;  // SPEC 13: landed in an empty leaf: unchanged
      if (ycls != nullptr) {
        const double y = static_cast<double>(ycls[i]);
        const int64_t c = static_cast<int64_t>(yb == y) - static_cast<int64_t>(yn == y);
        count += c;
        if (loc != nullptr && c != 0)
          loc->push_back({static_cast<uint32_t>(i), static_cast<uint32_t>(j), static_cast<double>(c)});
      } else {
        const double e1d = yn - yreg[i];
        const double e0d = yb - yreg[i];
        const double tm = e1d * e1d - e0d * e0d;
        sum += tm;
        if (loc != nullptr) loc->push_back({static_cast<uint32_t>(i), static_cast<uint32_t>(j), tm});
      }
    }
    d[j] = ycls != nullptr && lprob == nullptr ? static_cast<double>(count) / nt : sum / nt;
  }
  return nt;
}

}  // namespace frf

#endif
