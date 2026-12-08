// Tree descent kernels shared by predict() and OOB aggregation (SPEC sections 6, 11.3).
// Plain C++ only (no R API): runs in worker threads.
//
// Two variants, each in two flavours (kNA):
//   - descend_generic: one row at a time.
//   - descend_lockstep: kDescentLanes rows descend together, one level per lane per
//     round, the child chosen by index (left + !(x <= value)).
// kNA = false: go left iff x <= value.  NaN <= value is false, so a missing value goes
// right: exactly "NA goes right".  Used whenever the input has no missing value, whatever
// the NA-direction bits (bit 30 is set on about half the nodes of every forest).
// kNA = true: a missing x goes to the node's NA direction (bit 30 / flags bit 0).
// The caller picks kNA from the DATA (any missing value in the rows it descends), not from
// the flag bits, so complete input keeps the v0.2 path (SPEC 11.6).  Factor splits (bit
// 31) take kMode 2.
// kMode 2 (trees with a factor split, bit 31 / flags bit 1): as kNA, and at a factor node
// a non-missing x is a 0-based level index; it goes LEFT iff its bit is set in the node's
// bitset (value = word offset into the tree's bits).  Callers map every factor value to a
// training level index or NaN (unseen levels are missing, SPEC 11.4).
// Both call emit(row, leaf) exactly once per row; the ORDER of the emits across rows is
// unspecified, so callers accumulate per row and must run trees in tree order (SPEC 9b).
#ifndef FRF_DESCENT_H
#define FRF_DESCENT_H

#include <cstddef>
#include <cstdint>

#include "forest.h"

namespace frf {

// Lanes in the lockstep descent.  TUNED on arm64 (X925, 1-thread predict_100k):
// G = 4 1.75 s, 8 1.05 s, 16 0.93 s, 32 0.96 s.  A25 (x86) found 8 and 16 about equal;
// re-check on x86.
constexpr unsigned kDescentLanes = 16;

// True iff an internal node is a factor split (bit 31): such a tree needs a descent that
// reads bitsets.  (None exist before the factor round.)  Bit 30 (NA direction) is not
// tested here: the data, not the flags, picks the NA-aware descent.
inline bool nodes_have_factor(const Node* nd, size_t m) {
  uint32_t f = 0;
  for (size_t k = 0; k < m; ++k) f |= nd[k].left != 0 ? nd[k].var_flags & kFactorBit : 0u;
  return f != 0;
}

// Node views: the same fields from either the packed 16-byte records or the R-side
// vectors (struct of arrays; fl = forest$flags, bit 0 = NA goes right).
struct PackedView {
  const Node* nd;
  uint32_t left(uint32_t k) const { return nd[k].left; }
  uint32_t var(uint32_t k) const { return nd[k].var_flags & kVarMask; }
  double value(uint32_t k) const { return nd[k].value; }
  uint32_t na_right(uint32_t k) const { return (nd[k].var_flags >> 30) & 1u; }
  const uint32_t* bits = nullptr;  // the tree's bitsets (kMode 2)
  bool factor(uint32_t k) const { return (nd[k].var_flags & kFactorBit) != 0; }
  uint32_t bit(uint32_t k, uint32_t c) const {
    return (bits[static_cast<size_t>(nd[k].value) + (c >> 5)] >> (c & 31u)) & 1u;
  }
};
struct SoaView {
  const int* l;
  const int* v;
  const double* val;
  const int* fl;
  uint32_t left(uint32_t k) const { return static_cast<uint32_t>(l[k]); }
  uint32_t var(uint32_t k) const { return static_cast<uint32_t>(v[k]) & kVarMask; }
  double value(uint32_t k) const { return val[k]; }
  uint32_t na_right(uint32_t k) const { return static_cast<uint32_t>(fl[k]) & 1u; }
  const uint32_t* bits = nullptr;  // the tree's bitsets (kMode 2), tree-local
  bool factor(uint32_t k) const { return (static_cast<uint32_t>(fl[k]) & 2u) != 0; }
  uint32_t bit(uint32_t k, uint32_t c) const {
    return (bits[static_cast<size_t>(val[k]) + (c >> 5)] >> (c & 31u)) & 1u;
  }
};

// The child index offset (0 = left, 1 = right) for value xv at node k.  kNA: branch-free
// (missing values come in no pattern): !(NaN <= v) is 1, so a missing value goes right
// unless the node sends NA left: right = gt ^ (missing & !na_right).
template <int kNA, class View>
inline uint32_t go_right(const View& t, uint32_t k, double xv) {
  if constexpr (kNA == 2) {
    if (t.factor(k)) {
      if (xv != xv) return t.na_right(k);
      return t.bit(k, static_cast<uint32_t>(xv)) ^ 1u;
    }
  }
  const uint32_t gt = static_cast<uint32_t>(!(xv <= t.value(k)));
  if constexpr (kNA != 0) {
    const uint32_t miss = static_cast<uint32_t>(xv != xv);
    return gt ^ (miss & (t.na_right(k) ^ 1u));
  }
  return gt;
}

// One row from node k down to its leaf.  x is column-major with leading dimension ld.
template <int kNA = 0, class View>
inline uint32_t descend_one(const View& t, const double* x, size_t ld, size_t row, uint32_t k) {
  if constexpr (kNA != 0) {
    for (uint32_t left = t.left(k); left != 0; left = t.left(k))
      k = left + go_right<kNA>(t, k, x[t.var(k) * ld + row]);
  } else {
    for (uint32_t left = t.left(k); left != 0; left = t.left(k))
      k = x[t.var(k) * ld + row] <= t.value(k) ? left : left + 1;
  }
  return k;
}

// rows: row_at(q) for q in [0, m).
template <int kNA = 0, class View, class RowAt, class Emit>
inline void descend_generic(const View& t, const double* x, size_t ld, size_t m, RowAt row_at,
                            Emit emit) {
  for (size_t q = 0; q < m; ++q) {
    const size_t r = row_at(q);
    emit(r, descend_one<kNA>(t, x, ld, r, 0));
  }
}

template <int kNA = 0, class View, class RowAt, class Emit>
inline void descend_lockstep(const View& t, const double* x, size_t ld, size_t m, RowAt row_at,
                             Emit emit) {
  constexpr unsigned G = kDescentLanes;
  if (m < G) {
    descend_generic<kNA>(t, x, ld, m, row_at, emit);
    return;
  }
  size_t row[G];
  uint32_t k[G];
  for (unsigned l = 0; l < G; ++l) {
    row[l] = row_at(l);
    k[l] = 0;
  }
  size_t next = G;
  for (;;) {
    for (unsigned l = 0; l < G; ++l) {
      const uint32_t kl = k[l];
      const uint32_t left = t.left(kl);
      if (left != 0) {
        if constexpr (kNA != 0)
          k[l] = left + go_right<kNA>(t, kl, x[t.var(kl) * ld + row[l]]);
        else
          k[l] = left + static_cast<uint32_t>(!(x[t.var(kl) * ld + row[l]] <= t.value(kl)));
        continue;
      }
      emit(row[l], kl);
      if (next == m) {  // no rows left to refill: drain the other lanes one at a time
        for (unsigned j = 0; j < G; ++j)
          if (j != l) emit(row[j], descend_one<kNA>(t, x, ld, row[j], k[j]));
        return;
      }
      row[l] = row_at(next++);
      k[l] = 0;
    }
  }
}

}  // namespace frf

#endif
