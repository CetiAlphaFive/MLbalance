// Forest-level aggregation shared by OOB and predict (SPEC section 6).
#ifndef FRF_AGGREGATE_H
#define FRF_AGGREGATE_H

#include <cstdint>

#include "rng.h"

namespace frf {

// Majority vote over K classes; ties uniform at random from the stream keyed by
// (seed, PREDICT_TAG, row).  Returns a 0-based class.
template <class V>
inline uint32_t vote_argmax(const V* votes, uint32_t K, uint64_t seed64, uint64_t row) {
  V best = votes[0];
  uint32_t n_best = 1;
  for (uint32_t k = 1; k < K; ++k) {
    if (votes[k] > best) {
      best = votes[k];
      n_best = 1;
    } else if (votes[k] == best) {
      ++n_best;
    }
  }
  uint32_t pick = 0;
  if (n_best > 1) {
    Stream s(predict_key(seed64, row));
    pick = s.bounded(n_best);
  }
  for (uint32_t k = 0; k < K; ++k) {
    if (votes[k] == best) {
      if (pick == 0) return k;
      --pick;
    }
  }
  return 0;  // not reached
}

}  // namespace frf

#endif
