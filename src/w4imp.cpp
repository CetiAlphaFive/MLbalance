// SPEC 29: the permutations for corrected importance and standard errors.  Nothing here uses R's RNG.
//   which = 0: the corrected-importance shadow rows (29.1), key mix64(seed64 ^ TAG_SHADOW);
//   which = 1: the infjack calibration trees (29.3), key mix64(mix64(seed64 ^ TAG_SE) ^ mix64(c)).
// Both are a forward Fisher-Yates of 0..n-1 (k = 0..n-2: j = k + bounded(n - k), swap),
// returned 1-based.
#include "fpcontract.h"  // first: see the header
#include <cpp11.hpp>

#include <cstdint>
#include <cstdlib>
#include <vector>

#include "rng.h"

using namespace frf;

namespace {
uint64_t w4_seed64(SEXP seed) {
  if (TYPEOF(seed) == STRSXP) return std::strtoull(CHAR(STRING_ELT(seed, 0)) + 2, nullptr, 16);
  return static_cast<uint64_t>(static_cast<int64_t>(REAL(seed)[0]));
}
}  // namespace

[[cpp11::register]]
cpp11::integers cpp_w4_perm(SEXP seed, int which, int c, int n) {
  if (n < 1 || which < 0 || which > 1 || c < 0) cpp11::stop("frf: bad permutation request");
  const uint64_t s64 = w4_seed64(seed);
  const uint64_t key = which == 0 ? mix64(s64 ^ TAG_SHADOW)
                                  : mix64(mix64(s64 ^ TAG_SE) ^ mix64(static_cast<uint64_t>(c)));
  Stream s(key);
  std::vector<int> perm(static_cast<size_t>(n));
  for (int k = 0; k < n; ++k) perm[static_cast<size_t>(k)] = k;
  for (int k = 0; k + 1 < n; ++k) {
    const int j = k + static_cast<int>(s.bounded(static_cast<uint32_t>(n - k)));
    const int t = perm[static_cast<size_t>(k)];
    perm[static_cast<size_t>(k)] = perm[static_cast<size_t>(j)];
    perm[static_cast<size_t>(j)] = t;
  }
  cpp11::writable::integers out(static_cast<R_xlen_t>(n));
  for (int k = 0; k < n; ++k) out[k] = perm[static_cast<size_t>(k)] + 1;
  return out;
}
