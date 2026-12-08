// SPEC 28.1: the Altmann permutation draws for importance_pvalues().  Permutation i
// (1-based) is a forward Fisher-Yates on the stream of key_i, and the refit seed is
// mix64(key_i ^ TAG_ALTMANN) as "0x" + 16 hex digits.  Nothing here uses R's RNG.
#include "fpcontract.h"  // first: see the header
#include <cpp11.hpp>

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "rng.h"

using namespace frf;

namespace {
uint64_t pv_seed64(SEXP seed) {
  if (TYPEOF(seed) == STRSXP) return std::strtoull(CHAR(STRING_ELT(seed, 0)) + 2, nullptr, 16);
  return static_cast<uint64_t>(static_cast<int64_t>(REAL(seed)[0]));
}
}  // namespace

[[cpp11::register]]
cpp11::list cpp_altmann_perm(SEXP seed, int i, int n) {
  if (i < 1 || n < 1) cpp11::stop("frf: bad Altmann permutation request");
  const uint64_t key = mix64(mix64(pv_seed64(seed) ^ TAG_ALTMANN) ^ mix64(static_cast<uint64_t>(i)));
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
  char buf[19];
  std::snprintf(buf, sizeof buf, "0x%016llx",
                static_cast<unsigned long long>(mix64(key ^ TAG_ALTMANN)));
  using namespace cpp11::literals;
  return cpp11::writable::list({"perm"_nm = out, "seed"_nm = std::string(buf)});
}

// SPEC 28.5: holdoutRF's halves.  Row r is in half 1 when the top bit of stream element r
// of key = mix64(seed64 ^ TAG_HOLDOUTRF) is 1; the two forests' seeds are
// mix64(key ^ mix64(1)) and mix64(key ^ mix64(2)).
[[cpp11::register]]
cpp11::list cpp_holdout_halves(SEXP seed, int n) {
  if (n < 1) cpp11::stop("frf: bad holdoutRF request");
  const uint64_t key = mix64(pv_seed64(seed) ^ TAG_HOLDOUTRF);
  Stream s(key);
  cpp11::writable::integers w(static_cast<R_xlen_t>(n));
  for (int r = 0; r < n; ++r) w[r] = static_cast<int>(s.next() >> 63);
  cpp11::writable::strings seeds(2);
  for (int h = 0; h < 2; ++h) {
    char buf[19];
    std::snprintf(buf, sizeof buf, "0x%016llx",
                  static_cast<unsigned long long>(mix64(key ^ mix64(static_cast<uint64_t>(h + 1)))));
    seeds[h] = std::string(buf);
  }
  using namespace cpp11::literals;
  return cpp11::writable::list({"w"_nm = w, "seeds"_nm = seeds});
}
