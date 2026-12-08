// Deterministic randomness for frf (SPEC section 7).
//
// Every random draw comes from a counter-based stream keyed by a 64-bit key that
// depends only on (seed, tree, path to the node).  Nothing here has global or
// thread-local state, so results never depend on scheduling or thread count.
#ifndef FRF_RNG_H
#define FRF_RNG_H

#include <cmath>
#include <cstdint>

namespace frf {

constexpr uint64_t kGolden = 0x9E3779B97F4A7C15ULL;

// SplitMix64 finalizer, exactly as in SPEC section 7.
inline uint64_t mix64(uint64_t z) {
  z += kGolden;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

// Tags: distinct odd 64-bit constants (defined only here).
constexpr uint64_t TAG_ROOT    = 0xA0761D6478BD642FULL;
constexpr uint64_t TAG_LEFT    = 0xE7037ED1A0B428DBULL;
constexpr uint64_t TAG_RIGHT   = 0x8EBC6AF09C88C6E3ULL;
constexpr uint64_t TAG_BOOT    = 0x589965CC75374CC3ULL;
constexpr uint64_t TAG_PREDICT = 0x1D8E4E27C47D124FULL;
constexpr uint64_t TAG_PERM    = 0xC2B2AE3D27D4EB4FULL;  // SPEC 12 (permutation importance)
constexpr uint64_t TAG_HONEST  = 0x165667B19E3779F9ULL;  // SPEC 13 (honest split)
constexpr uint64_t TAG_GROUP   = 0x27D4EB2F165667C5ULL;  // SPEC 14.3 (CI group half-samples)
constexpr uint64_t TAG_NUIS_Y  = 0x85EBCA77C2B2AE63ULL;  // SPEC 14.2 (Y.hat forest seed)
constexpr uint64_t TAG_NUIS_W  = 0x9FB21C651E98DF25ULL;  // SPEC 14.2 (W.hat forest seed)
constexpr uint64_t TAG_DEBIAS  = 0xD6E8FEB86659FD93ULL;  // SPEC 14.8 (debiasing forest seed)
constexpr uint64_t TAG_CLUSTER = 0xC6A4A7935BD1E995ULL;  // SPEC 16.2 (rows within a cluster)
constexpr uint64_t TAG_TUNE    = 0x4CF5AD432745937FULL;  // SPEC 16.7 (tuning designs)
constexpr uint64_t TAG_NUIS_Z  = 0xED46ECDA77186F73ULL;  // SPEC 23.2 (Z.hat forest seed)
constexpr uint64_t TAG_COMPLIANCE = 0x1C7BD905A672F125ULL;  // SPEC 23.5 (compliance forest seed)
constexpr uint64_t TAG_QREG    = 0xA85C13105B486C07ULL;  // SPEC 24.1 (quantreg leaf draws)
constexpr uint64_t TAG_QOOB    = 0xA2CC7D253D8EECEFULL;  // SPEC 24.1 (quantreg OOB draws)
constexpr uint64_t TAG_QSUB    = 0x9E5B840BEBEFBF09ULL;  // SPEC 24.1 (quantreg OOB subsample)
constexpr uint64_t TAG_CASEW   = 0x2545F4914F6CDD1DULL;  // SPEC 22.3 (case-weighted draw)
constexpr uint64_t TAG_ALTMANN = 0x3C6EF372FE94F82BULL;  // SPEC 28.1 (Altmann permutations)
constexpr uint64_t TAG_HOLDOUTRF = 0x6A09E667F3BCC909ULL;  // SPEC 28.5 (holdoutRF halves)
constexpr uint64_t TAG_SHADOW  = 0x7137449123EF65CDULL;  // SPEC 29.1 (corrected-importance shadows)
constexpr uint64_t TAG_SE      = 0xB5C0FBCFEC4D3B2FULL;  // SPEC 29.3 (infjack calibration trees)
constexpr uint64_t TAG_NUIS_S  = 0x3B8F5A1C9D2E7046ULL;  // SPEC 27.3 (S survival forest seed)
constexpr uint64_t TAG_NUIS_C  = 0x71D4C2E98A6B0F35ULL;  // SPEC 27.3 (C censoring forest seed)
constexpr uint64_t TAG_NUIS_SY = 0x5E2A97B3C04D18F9ULL;  // SPEC 27.3 (SY survival forest seed)

// Keys.  t and row are 0-based.
inline uint64_t tree_key(uint64_t seed64, uint64_t t) { return mix64(seed64 ^ mix64(t + 1)); }
inline uint64_t root_key(uint64_t tk) { return mix64(tk ^ TAG_ROOT); }
inline uint64_t boot_key(uint64_t tk) { return mix64(tk ^ TAG_BOOT); }
inline uint64_t casew_key(uint64_t tk) { return mix64(tk ^ TAG_CASEW); }
inline uint64_t left_key(uint64_t k) { return mix64(k ^ TAG_LEFT); }
inline uint64_t right_key(uint64_t k) { return mix64(k ^ TAG_RIGHT); }
// Permutation importance (SPEC 12): the stream of variable j (0-based) in tree t.
// SPEC 13: the J1 / J2 permutation of the distinct in-bag rows.
inline uint64_t honest_key(uint64_t tk) { return mix64(tk ^ TAG_HONEST); }
inline uint64_t perm_key(uint64_t tk, uint64_t j) { return mix64(tk ^ mix64(TAG_PERM ^ (j + 1))); }
// SPEC 14.3: the key of CI group g (0-based); its half-sample uses boot_key(group_key).
inline uint64_t group_key(uint64_t seed64, uint64_t g) {
  return mix64(seed64 ^ TAG_GROUP ^ mix64(g + 1));
}
// Forest-level vote ties (OOB and predict): keyed by (seed, PREDICT_TAG, row index).
// SPEC 16.2: the stream of cluster c's row draw in tree t.
inline uint64_t cluster_key(uint64_t tk, uint64_t c) { return mix64(tk ^ TAG_CLUSTER ^ mix64(c + 1)); }
inline uint64_t predict_key(uint64_t seed64, uint64_t row) {
  return mix64(mix64(seed64 ^ TAG_PREDICT) ^ mix64(row + 1));
}

// Stream from key k: element i is mix64(k + i * kGolden), i = 0, 1, 2, ...
class Stream {
 public:
  explicit Stream(uint64_t key) : key_(key), i_(0) {}
  Stream() : key_(0), i_(0) {}

  uint64_t next() {
    uint64_t v = mix64(key_ + i_ * kGolden);
    ++i_;
    return v;
  }

  // Uniform integer in [0, range), range in [1, 2^32 - 1].  Lemire's multiply-shift
  // with rejection, 32-bit form (64-bit product).  Each 32-bit draw is the upper half
  // of one stream element.
  uint32_t bounded(uint32_t range) {
    uint32_t x = static_cast<uint32_t>(next() >> 32);
    uint64_t m = static_cast<uint64_t>(x) * static_cast<uint64_t>(range);
    uint32_t l = static_cast<uint32_t>(m);
    if (l < range) {
      const uint32_t t = (0u - range) % range;
      while (l < t) {
        x = static_cast<uint32_t>(next() >> 32);
        m = static_cast<uint64_t>(x) * static_cast<uint64_t>(range);
        l = static_cast<uint32_t>(m);
      }
    }
    return static_cast<uint32_t>(m >> 32);
  }

 private:
  uint64_t key_;
  uint64_t i_;
};

// Uniform double in [0, 1) from one stream element (its upper 53 bits).
inline double uniform01(Stream& s) { return static_cast<double>(s.next() >> 11) * 0x1.0p-53; }

// log Gamma(x), x > 0: Stirling series with upward recursion below 7 (numpy's loggam;
// libm's lgamma writes the global signgam, so it is not used in workers).
inline double loggam(double x) {
  static const double a[10] = {8.333333333333333e-02, -2.777777777777778e-03,
                               7.936507936507937e-04, -5.952380952380952e-04,
                               8.417508417508418e-04, -1.917526917526918e-03,
                               6.410256410256410e-03, -2.955065359477124e-02,
                               1.796443723688307e-01, -1.39243221690590e+00};
  if (x == 1.0 || x == 2.0) return 0.0;
  const int n = x < 7.0 ? static_cast<int>(7 - x) : 0;
  double x0 = x + n;
  const double x2 = (1.0 / x0) * (1.0 / x0);
  double gl0 = a[9];
  for (int k = 8; k >= 0; --k) gl0 = gl0 * x2 + a[k];
  double gl = gl0 / x0 + 0.5 * 1.8378770664093453 + (x0 - 0.5) * std::log(x0) - x0;
  for (int k = 1; k <= n; ++k) {
    gl -= std::log(x0 - 1.0);
    x0 -= 1.0;
  }
  return gl;
}

// SPEC 15.3: an exact Poisson(lam) draw from the stream (numpy's algorithms): for lam < 10
// the multiplication (Knuth) method; otherwise Hormann's PTRS transformed rejection
// (Hormann 1993).  Deterministic in the stream; libm exp / log / sqrt only.
inline uint64_t poisson_draw(Stream& s, double lam) {
  if (lam <= 0) return 0;
  if (lam < 10) {
    const double enlam = std::exp(-lam);
    uint64_t x = 0;
    double prod = 1.0;
    for (;;) {
      prod *= uniform01(s);
      if (prod > enlam) ++x;
      else return x;
    }
  }
  const double slam = std::sqrt(lam), loglam = std::log(lam);
  const double b = 0.931 + 2.53 * slam;
  const double a = -0.059 + 0.02483 * b;
  const double invalpha = 1.1239 + 1.1328 / (b - 3.4);
  const double vr = 0.9277 - 3.6224 / (b - 2);
  for (;;) {
    const double U = uniform01(s) - 0.5;
    const double V = uniform01(s);
    const double us = 0.5 - std::fabs(U);
    const double kd = std::floor((2 * a / us + b) * U + lam + 0.43);
    if (us >= 0.07 && V <= vr) return static_cast<uint64_t>(kd);
    if (kd < 0 || (us < 0.013 && V > us)) continue;
    if (std::log(V) + std::log(invalpha) - std::log(a / (us * us) + b) <=
        -lam + kd * loglam - loggam(kd + 1))
      return static_cast<uint64_t>(kd);
  }
}

}  // namespace frf

#endif
