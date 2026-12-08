// SPEC 25.2 / 25.4: local linear forests (grf's LocalLinearPredictionStrategy and
// LLRegressionRelabelingStrategy).  The ridge solve is an LDL^T written to behave as
// Eigen's LDLT, which grf calls.  Plain C++ (no R API).
#ifndef FRF_LLF_H
#define FRF_LLF_H

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#include "leaves.h"

namespace frf {

// LDL^T of the d x d symmetric matrix A (row-major; only the lower triangle is read after
// the call), in place: L below the diagonal (unit diagonal implied), D on the diagonal,
// tr the transpositions.  As Eigen's left-looking LDLT: at step k the pivot is the
// remaining diagonal entry of largest magnitude (the first on ties; those entries are
// still the original ones), and a pivot of exactly 0 leaves its column of L undivided.
// tmp: d doubles of scratch.
inline void ldlt_factor(uint32_t d, double* A, uint32_t* tr, double* tmp) {
  for (uint32_t k = 0; k < d; ++k) {
    uint32_t idx = k;
    double best = std::fabs(A[k * d + k]);
    for (uint32_t i = k + 1; i < d; ++i) {
      const double v = std::fabs(A[i * d + i]);
      if (v > best) {
        best = v;
        idx = i;
      }
    }
    tr[k] = idx;
    if (idx != k) {
      for (uint32_t j = 0; j < d; ++j) std::swap(A[k * d + j], A[idx * d + j]);
      for (uint32_t j = 0; j < d; ++j) std::swap(A[j * d + k], A[j * d + idx]);
    }
    if (k > 0) {
      for (uint32_t l = 0; l < k; ++l) tmp[l] = A[l * d + l] * A[k * d + l];
      double s = 0.0;
      for (uint32_t l = 0; l < k; ++l) s += A[k * d + l] * tmp[l];
      A[k * d + k] -= s;
      for (uint32_t i = k + 1; i < d; ++i) {
        double s2 = 0.0;
        for (uint32_t l = 0; l < k; ++l) s2 += A[i * d + l] * tmp[l];
        A[i * d + k] -= s2;
      }
    }
    const double akk = A[k * d + k];
    if (akk != 0.0)
      for (uint32_t i = k + 1; i < d; ++i) A[i * d + k] /= akk;
  }
}

// Solves with the factorisation in place on x (d entries).  A D_k with |D_k| <= DBL_MIN
// gives a zero component (Eigen's rule).
inline void ldlt_solve(uint32_t d, const double* A, const uint32_t* tr, double* x) {
  for (uint32_t k = 0; k < d; ++k)
    if (tr[k] != k) std::swap(x[k], x[tr[k]]);
  for (uint32_t i = 0; i < d; ++i) {
    double s = x[i];
    for (uint32_t l = 0; l < i; ++l) s -= A[i * d + l] * x[l];
    x[i] = s;
  }
  const double tol = std::numeric_limits<double>::min();
  for (uint32_t i = 0; i < d; ++i) {
    const double di = A[i * d + i];
    x[i] = std::fabs(di) > tol ? x[i] / di : 0.0;
  }
  for (uint32_t i = d; i-- > 0;) {
    double s = x[i];
    for (uint32_t l = i + 1; l < d; ++l) s -= A[l * d + i] * x[l];
    x[i] = s;
  }
  for (uint32_t k = d; k-- > 0;)
    if (tr[k] != k) std::swap(x[k], x[tr[k]]);
}

// SPEC 25.2's penalty on M (a copy of M0), never on the intercept (index 0), nor on index
// skip (SPEC 32.3: the causal treatment; skip = d penalises every other entry).
inline void ll_penalize(uint32_t d, const double* M0, double* M, double lambda,
                        bool weight_penalty, uint32_t skip) {
  for (size_t e = 0; e < static_cast<size_t>(d) * d; ++e) M[e] = M0[e];
  if (!weight_penalty) {
    double tr = 0.0;
    for (uint32_t k = 0; k < d; ++k) tr += M0[k * d + k];
    const double c = tr / static_cast<double>(d);
    for (uint32_t k = 1; k < d; ++k)
      if (k != skip) M[k * d + k] += lambda * c;
  } else {
    for (uint32_t k = 1; k < d; ++k)
      if (k != skip) M[k * d + k] += lambda * M0[k * d + k];
  }
}

// SPEC 25.2: the local linear prediction inputs.
struct LLInput {
  const double* y = nullptr;       // n training outcomes
  const double* ctrain = nullptr;  // n x q correction variables (column-major)
  const double* ctest = nullptr;   // nq x q (column-major)
  const double* w = nullptr;       // SPEC 32.3: n centred treatments (causal), or none
  uint32_t q = 0;
  std::vector<double> lambdas;
  bool weight_penalty = false;
  bool variance = false;
  uint32_t G = 1;                  // CI group size (variance)
};

// Predictions (nq x L, column-major) and, with in.variance, the variance (nq).  Rows of xq
// as forest_weights (leaves.h).  Returns true when interrupted.
bool ll_predict(const ForestView& F, const LeafSamples& LS, const double* xq, size_t nq,
                bool has_na, bool oob, int threads, PollFn poll, const LLInput& in,
                double* pred, double* var);

}  // namespace frf

#endif
