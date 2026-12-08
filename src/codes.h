// Feature codes (SPEC section 2): per-column integer codes in the narrowest width.
#ifndef FRF_CODES_H
#define FRF_CODES_H

#include <cstddef>
#include <cstdint>
#include <vector>

#include "parallel.h"

namespace frf {

// Column-major codes, each column stored contiguously in its own width
// (uint8 / uint16 / uint32).  Code value n_codes[j] is the NA code (SPEC 11.2): a missing
// training value (NaN) gets it; the codes of the other values are built from the
// non-missing values only.  An all-missing column has n_codes = 0 (every code is 0).
struct CodeMatrix {
  size_t n = 0, p = 0;
  std::vector<uint8_t> buf8;
  std::vector<uint16_t> buf16;
  std::vector<uint32_t> buf32;
  std::vector<uint8_t> width;     // 1, 2 or 4 bytes, per column
  std::vector<size_t> offset;     // start of column j in its width's buffer
  std::vector<uint32_t> n_codes;  // number of codes (U_j in exact mode)
  std::vector<uint8_t> has_na;    // 1 iff the column has a missing value (an NA code)
  bool any_na = false;            // some column has a missing value
  std::vector<uint8_t> is_factor; // 1 iff an unordered factor column (SPEC 11.2): code =
                                  // 0-based level index, n_codes = k_j, never binned
  bool any_factor = false;
  // Code edges: lo[j][c] / hi[j][c] = smallest / largest training value in code c.
  std::vector<std::vector<double>> lo, hi;
  uint32_t max_codes = 0;

  const uint8_t* col8(size_t j) const { return buf8.data() + offset[j]; }
  const uint16_t* col16(size_t j) const { return buf16.data() + offset[j]; }
  const uint32_t* col32(size_t j) const { return buf32.data() + offset[j]; }

  uint32_t code(size_t j, size_t i) const {
    switch (width[j]) {
      case 1: return buf8[offset[j] + i];
      case 2: return buf16[offset[j] + i];
      default: return buf32[offset[j] + i];
    }
  }
};

// Builds the codes of x (n x p, column-major; values finite or NaN = missing, checked
// by the caller).  max_bins = 0: exact mode, code = index in the sorted distinct values.
// max_bins = B > 0: binned mode (SPEC section 2) for columns with more than B distinct
// values.  Columns are processed by up to n_threads workers; returns false if
// interrupted (the matrix is then incomplete).
// fac_k: nullptr, or per column -1 (numeric / ordinal) or k_j >= 0 (factor column: x holds
// the 0-based level index, NaN if missing; code = that index, NA code = k_j).
bool build_codes(const double* x, size_t n, size_t p, uint32_t max_bins, int n_threads,
                 PollFn poll, CodeMatrix& out, const int* fac_k = nullptr);

// Width rule of SPEC section 2 (the +1 reserves the NA code).
inline uint8_t code_width(uint64_t n_codes) {
  if (n_codes + 1 <= 256u) return 1;
  if (n_codes + 1 <= 65536u) return 2;
  return 4;
}

// Calls f(const C* column) with the column's codes in their native type.
template <class F>
inline auto with_column(const CodeMatrix& cm, size_t j, F&& f) {
  switch (cm.width[j]) {
    case 1: return f(cm.col8(j));
    case 2: return f(cm.col16(j));
    default: return f(cm.col32(j));
  }
}

}  // namespace frf

#endif
