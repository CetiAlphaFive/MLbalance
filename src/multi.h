// SPEC 23.3 / 23.4: the vector path (grf's multi_causal_train and multi_regression_forest).
#ifndef FRF_MULTI_H
#define FRF_MULTI_H

#include <cstdint>
#include <vector>

namespace frf {

// Modes of the vector path.
enum : int {
  kMultiCausal = 1,  // SPEC 23.3: multi-arm / lm forests (relabelling, leaf solve)
  kMultiReg = 2,     // SPEC 23.4: multi-output regression (no relabelling)
  kMultiProb = 3,    // SPEC 23.4: kMultiReg with the probability-forest criterion
  kMultiQuant = 4,   // SPEC 24.3: quantile relabelling (M = 1, D classes), kMultiProb's criterion
  kLLSplit = 5       // SPEC 25.4: kMultiReg (M = 1) split on ridge residuals
};

struct MultiSpec {
  int mode = kMultiCausal;
  uint32_t K = 0;         // treatments (kMultiCausal), else 0
  uint32_t M = 0;         // outcomes
  uint32_t D = 0;         // pseudo-outcome components: K * M (kMultiCausal), else M
  uint32_t LW = 0;        // leaf statistics per node
  const double* y = nullptr;  // n x M, row-major (centred outcomes for kMultiCausal)
  const double* w = nullptr;  // n x K, row-major (centred treatments; kMultiCausal)
  std::vector<double> g;      // D gradient weights (kMultiCausal)
  bool stabilize = false;     // kMultiCausal: grf's MultiCausalSplittingRule
  std::vector<double> qcut;   // kMultiQuant: the sorted unique quantiles (D = size + 1)
  // kLLSplit (SPEC 25.4): the split variables (n x llq, row-major), the ridge penalty,
  // the cutoff and the overall beta (llq + 1; empty when the cutoff is 0)
  const double* llx = nullptr;
  uint32_t llq = 0;
  double ll_lambda = 0.0;
  bool ll_weight_penalty = false;
  uint64_t ll_cutoff = 0;
  std::vector<double> ll_beta;
};

inline uint32_t multi_leaf_width(int mode, uint32_t K, uint32_t M) {
  return mode == kMultiCausal ? M + K + K * M + K * K + 1 : M + 1;
}

// Gaussian elimination with partial pivoting (the first largest |pivot| in row order) on
// the n x n row-major A (destroyed); B (n x r, row-major) becomes A^-1 B.  det gets the
// determinant.  Returns false (B unspecified) on an exactly zero pivot (det = 0).
bool lu_solve(uint32_t n, double* A, double* B, uint32_t r, double* det);

// Per-node scratch of the vector path.  A row's accumulator (width A): n, rows with
// omega > 0, omega, omega rho (D), then with the stabilised rule small-w counts (K),
// omega w (K), omega w^2 (K).
struct MultiScratch {
  uint32_t K = 0, M = 0, D = 0, A = 0;
  bool stab = false;
  std::vector<double> racc;   // local row x A
  std::vector<double> node;   // A: the node's totals
  std::vector<double> left, na, tmp;  // A
  std::vector<double> qacc;   // present code x A
  std::vector<uint32_t> bin;  // per code: present index + 1, zero between calls
  std::vector<uint32_t> qcode;
  std::vector<uint32_t> list;
  std::vector<uint32_t> rcode;  // local row: its code in the variable being searched
  std::vector<double> minc;   // K: alpha * size_node_k
  std::vector<double> ybar, wbar, Amat, Ainv, Bmat, beta, dw, aw;  // relabelling
  uint32_t kmin = 1;          // unstabilised: max(ceil(alpha n), 1)
  std::vector<double> qy, qc; // kMultiQuant: the node's sorted outcomes and cutoffs
  std::vector<double> llfit, llM, llP, llb, lltmp;  // kLLSplit: fitted values, ridge
  std::vector<uint32_t> lltr;
};

// SPEC 24.3 (quantile.cpp): the node's quantile classes as one-hot rows of racc (width A,
// D classes); returns sum rho^2 (= m).
double quant_relabel(const MultiSpec& S, MultiScratch& X, const uint32_t* rows, uint32_t m);

}  // namespace frf

#endif
