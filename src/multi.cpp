// SPEC 23.3 / 23.4: the vector path.  Multi-arm and lm forests (grf 2.6.1's
// MultiCausalRelabelingStrategy with MultiCausalSplittingRule or MultiRegressionSplittingRule)
// and frf's internal multi-output regression forest (MultiRegressionSplittingRule, or the
// ProbabilitySplittingRule criterion).  Sampling, honesty, pruning, the mtry draw, the tie
// rule, MIA and factor partitions are the causal path's (TreeBuilder); the split search is
// a generic one over per-code accumulators of width A (multi.h).
#include "fpcontract.h"  // first: see the header
#include "multi.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <numeric>

#include "grow.h"
#include "llf.h"

namespace frf {

namespace {
inline double mmidpoint(double p, double q) {
  const double m = p + (q - p) / 2;
  return m >= q ? p : m;
}
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
inline void addv(double* a, const double* b, uint32_t n) {
  for (uint32_t i = 0; i < n; ++i) a[i] += b[i];
}
}  // namespace

bool lu_solve(uint32_t n, double* A, double* B, uint32_t r, double* det) {
  double d = 1.0;
  for (uint32_t c = 0; c < n; ++c) {
    uint32_t piv = c;
    double best = std::fabs(A[c * n + c]);
    for (uint32_t i = c + 1; i < n; ++i) {
      const double v = std::fabs(A[i * n + c]);
      if (v > best) {
        best = v;
        piv = i;
      }
    }
    if (best == 0) {
      *det = 0.0;
      return false;
    }
    if (piv != c) {
      for (uint32_t j = 0; j < n; ++j) std::swap(A[c * n + j], A[piv * n + j]);
      for (uint32_t j = 0; j < r; ++j) std::swap(B[c * r + j], B[piv * r + j]);
      d = -d;
    }
    const double p = A[c * n + c];
    d *= p;
    for (uint32_t i = c + 1; i < n; ++i) {
      const double f = A[i * n + c] / p;
      for (uint32_t j = c; j < n; ++j) A[i * n + j] -= f * A[c * n + j];
      for (uint32_t j = 0; j < r; ++j) B[i * r + j] -= f * B[c * r + j];
    }
  }
  for (uint32_t c = n; c-- > 0;) {
    for (uint32_t j = 0; j < r; ++j) {
      double v = B[c * r + j];
      for (uint32_t k = c + 1; k < n; ++k) v -= A[c * n + k] * B[k * r + j];
      B[c * r + j] = v / A[c * n + c];
    }
  }
  *det = d;
  return true;
}

void TreeBuilder::multi_init() {
  const MultiSpec& S = *d_.mspec;
  ms_ = std::make_shared<MultiScratch>();
  MultiScratch& X = *ms_;
  X.K = S.mode == kMultiCausal ? S.K : 0;
  X.M = S.M;
  X.D = S.D;
  X.stab = S.mode == kMultiCausal && S.stabilize;
  X.A = 3 + X.D + (X.stab ? 3 * X.K : 0);
  const size_t n = d_.n, A = X.A, K = X.K, M = X.M;
  X.racc.resize(n * A);
  X.qacc.resize((n + 1) * A);
  for (auto* v : {&X.node, &X.left, &X.na, &X.tmp}) v->assign(A, 0.0);
  X.bin.assign(static_cast<size_t>(d_.codes->max_codes) + 2, 0);
  X.list.resize(n + 1);
  X.rcode.resize(n);
  X.minc.assign(K, 0.0);
  X.ybar.assign(M, 0.0);
  X.wbar.assign(K, 0.0);
  X.Amat.assign(K * K, 0.0);
  X.Ainv.assign(K * K, 0.0);
  X.Bmat.assign(K * M, 0.0);
  X.beta.assign(K * M, 0.0);
  X.dw.assign(K, 0.0);
  X.aw.assign(K, 0.0);
  if (S.mode == kLLSplit) {
    const size_t d = S.llq + 1;
    X.llfit.assign(n, 0.0);
    X.llM.assign(d * d, 0.0);
    X.llP.assign(d * d, 0.0);
    X.llb.assign(d, 0.0);
    X.lltmp.assign(d, 0.0);
    X.lltr.assign(d, 0);
  }
  lsw_ = S.LW;
}

// SPEC 23.3: (m_y[M], m_w[K], m_wy[K x M], m_ww[K x K], m_1); SPEC 23.4: (m_y[M], m_1).
// Matrices column-major (k fastest).
void TreeBuilder::multi_accum(uint32_t r, double* s) const {
  const MultiSpec& S = *d_.mspec;
  const uint32_t M = S.M;
  const double om = d_.sw ? d_.sw[r] : 1.0;
  const double* y = S.y + static_cast<size_t>(r) * M;
  for (uint32_t m = 0; m < M; ++m) s[m] += om * y[m];
  if (S.mode == kMultiCausal) {
    const uint32_t K = S.K;
    const double* w = S.w + static_cast<size_t>(r) * K;
    double* sw = s + M;
    double* swy = sw + K;
    double* sww = swy + K * M;
    for (uint32_t k = 0; k < K; ++k) sw[k] += om * w[k];
    for (uint32_t m = 0; m < M; ++m)
      for (uint32_t k = 0; k < K; ++k) swy[k + K * m] += om * (w[k] * y[m]);
    for (uint32_t l = 0; l < K; ++l)
      for (uint32_t k = 0; k < K; ++k) sww[k + K * l] += om * (w[k] * w[l]);
  }
  s[S.LW - 1] += om;
}

// Means over the m estimation rows (NaN when empty); value = the leaf's own first
// estimate (informational only).
void TreeBuilder::multi_set_leaf(uint32_t node, double m, const double* sums, Tree& out) {
  const MultiSpec& S = *d_.mspec;
  const uint32_t LW = S.LW;
  double* ls = &out.lstats[static_cast<size_t>(LW) * node];
  double value = kNaN;
  if (m == 0) {
    for (uint32_t c = 0; c < LW; ++c) ls[c] = kNaN;
  } else {
    for (uint32_t c = 0; c < LW; ++c) ls[c] = sums[c] / m;
    const double a1 = ls[LW - 1];
    if (std::fabs(sums[LW - 1]) > 1e-16) {
      if (S.mode != kMultiCausal) {
        value = ls[0] / a1;
      } else {
        const uint32_t K = S.K, M = S.M;
        std::vector<double> Mt(static_cast<size_t>(K) * K), R(K);
        const double* aw = ls + M;
        const double* awy = aw + K;
        const double* aww = awy + K * M;
        for (uint32_t k = 0; k < K; ++k) {
          for (uint32_t l = 0; l < K; ++l) Mt[k * K + l] = aww[k + K * l] * a1 - aw[k] * aw[l];
          R[k] = awy[k] * a1 - aw[k] * ls[0];
        }
        double det;
        if (lu_solve(K, Mt.data(), R.data(), 1, &det)) value = R[0];
      }
    }
  }
  out.nodes[node].left = 0;
  out.nodes[node].var_flags = 0;
  out.nodes[node].value = value;
  out.split_code[node] = kNoValue32;
}

void TreeBuilder::multi_leaf(uint32_t node, uint32_t begin, uint32_t end, Tree& out) {
  std::vector<double> s(lsw_, 0.0);
  for (uint32_t i = begin; i < end; ++i) multi_accum(rows_[i], s.data());
  multi_set_leaf(node, static_cast<double>(end - begin), s.data(), out);
}

void TreeBuilder::grow_multi(uint32_t t, Tree& out) {
  out.nodes.clear();
  out.split_code.clear();
  out.bits.clear();
  out.decrease.clear();
  out.dbg = TreeDebug();
  out.hon = Tree::Honest();
  out.nodes.push_back(Node{0, 0, 0.0});
  out.split_code.push_back(kNoValue32);
  out.lstats.assign(lsw_, kNaN);
  fix_node_ = kNoValue32;
  const uint64_t tk = tree_key(P_.seed64, t);
  const uint32_t m = sample_grf(t, tk, out);
  stack_.clear();
  if (P_.honesty && n_est_ == 0) {  // SPEC 13, s = d: one leaf estimated from J1
    multi_leaf(0, 0, m, out);
    return;
  }
  stack_.push_back(StackItem{0, 0, m, 0, root_key(tk)});
  while (!stack_.empty()) {
    const StackItem item = stack_.back();
    stack_.pop_back();
    process_multi(item, out);
  }
  relayout_bits(out);
  if (P_.honesty) honest_estimate(out);
}

// SPEC 23.3 / 23.4: the node's pseudo-outcomes and per-row accumulators, node totals,
// tolerance and admissibility thresholds.  Returns true when the relabelling stops the node.
bool TreeBuilder::multi_relabel(const uint32_t* rows, uint32_t m) {
  const MultiSpec& S = *d_.mspec;
  MultiScratch& X = *ms_;
  const uint32_t K = X.K, M = X.M, D = X.D, A = X.A;
  const double* sw = d_.sw;
  const bool mc = S.mode == kMultiCausal;
  double* ybar = X.ybar.data();
  double* wbar = X.wbar.data();
  double W = 0.0;
  if (mc) {
    if (m <= K) return true;
    std::fill(X.ybar.begin(), X.ybar.end(), 0.0);
    std::fill(X.wbar.begin(), X.wbar.end(), 0.0);
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t r = rows[i];
      const double om = sw ? sw[r] : 1.0;
      const double* y = S.y + static_cast<size_t>(r) * M;
      const double* w = S.w + static_cast<size_t>(r) * K;
      W += om;
      for (uint32_t a = 0; a < M; ++a) ybar[a] += om * y[a];
      for (uint32_t k = 0; k < K; ++k) wbar[k] += om * w[k];
    }
    if (!(W > 1e-16)) return true;
    for (uint32_t a = 0; a < M; ++a) ybar[a] /= W;
    for (uint32_t k = 0; k < K; ++k) wbar[k] /= W;
    double* Am = X.Amat.data();
    double* Bm = X.Bmat.data();
    double* dw = X.dw.data();
    std::fill(X.Amat.begin(), X.Amat.end(), 0.0);
    std::fill(X.Bmat.begin(), X.Bmat.end(), 0.0);
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t r = rows[i];
      const double om = sw ? sw[r] : 1.0;
      const double* y = S.y + static_cast<size_t>(r) * M;
      const double* w = S.w + static_cast<size_t>(r) * K;
      for (uint32_t k = 0; k < K; ++k) dw[k] = w[k] - wbar[k];
      for (uint32_t k = 0; k < K; ++k) {
        for (uint32_t l = 0; l < K; ++l) Am[k * K + l] += om * (dw[k] * dw[l]);
        for (uint32_t a = 0; a < M; ++a) Bm[k * M + a] += om * (dw[k] * (y[a] - ybar[a]));
      }
    }
    // A^-1 (identity solved through a copy of A) and det A
    std::vector<double>& Ai = X.Ainv;
    std::fill(Ai.begin(), Ai.end(), 0.0);
    for (uint32_t k = 0; k < K; ++k) Ai[k * K + k] = 1.0;
    std::vector<double> Ac(X.Amat);
    double det = 0.0;
    if (!lu_solve(K, Ac.data(), Ai.data(), K, &det) || !(std::fabs(det) >= 1e-10)) return true;
    double* beta = X.beta.data();
    for (uint32_t k = 0; k < K; ++k)
      for (uint32_t a = 0; a < M; ++a) {
        double v = 0.0;
        for (uint32_t l = 0; l < K; ++l) v += Ai[k * K + l] * Bm[l * M + a];
        beta[k * M + a] = v;
      }
  }
  // SPEC 25.4: fitted values of the node's ridge (or the overall beta below the cutoff)
  const bool ll = S.mode == kLLSplit;
  if (ll) {
    const uint32_t q = S.llq, d = q + 1;
    double* fit = X.llfit.data();
    if (static_cast<uint64_t>(m) < S.ll_cutoff) {
      const double* be = S.ll_beta.data();
      for (uint32_t i = 0; i < m; ++i) {
        const double* xr = S.llx + static_cast<size_t>(rows[i]) * q;
        double v = be[0];
        for (uint32_t c = 0; c < q; ++c) v += xr[c] * be[c + 1];
        fit[i] = v;
      }
    } else {
      double* Mm = X.llM.data();
      double* bb = X.llb.data();
      std::fill(X.llM.begin(), X.llM.end(), 0.0);
      std::fill(X.llb.begin(), X.llb.end(), 0.0);
      for (uint32_t i = 0; i < m; ++i) {
        const uint32_t r = rows[i];
        const double* xr = S.llx + static_cast<size_t>(r) * q;
        const double yr = S.y[r];
        for (uint32_t a = 0; a < d; ++a) {
          const double da = a == 0 ? 1.0 : xr[a - 1];
          for (uint32_t b = a; b < d; ++b) Mm[a * d + b] += da * (b == 0 ? 1.0 : xr[b - 1]);
          bb[a] += da * yr;
        }
      }
      for (uint32_t a = 0; a < d; ++a)
        for (uint32_t b = 0; b < a; ++b) Mm[a * d + b] = Mm[b * d + a];
      std::vector<double>& Mp = X.llP;  // the penalised copy
      ll_penalize(d, Mm, Mp.data(), S.ll_lambda, S.ll_weight_penalty, d);
      ldlt_factor(d, Mp.data(), X.lltr.data(), X.lltmp.data());
      ldlt_solve(d, Mp.data(), X.lltr.data(), bb);
      for (uint32_t i = 0; i < m; ++i) {
        const double* xr = S.llx + static_cast<size_t>(rows[i]) * q;
        double v = bb[0];
        for (uint32_t c = 0; c < q; ++c) v += xr[c] * bb[c + 1];
        fit[i] = v;
      }
    }
  }
  // per-row accumulators: 1, omega > 0, omega, omega rho (D) [, small (K), omega w, omega w^2]
  double SS = 0.0;
  double* aw = X.aw.data();
  double* dw = X.dw.data();
  const double* g = S.g.data();
  if (S.mode == kMultiQuant) SS = quant_relabel(S, X, rows, m);  // SPEC 24.3
  for (uint32_t i = 0; i < (S.mode == kMultiQuant ? 0u : m); ++i) {
    const uint32_t r = rows[i];
    const double om = sw ? sw[r] : 1.0;
    const double* y = S.y + static_cast<size_t>(r) * M;
    double* ra = X.racc.data() + static_cast<size_t>(i) * A;
    ra[0] = 1.0;
    ra[1] = om > 0 ? 1.0 : 0.0;
    ra[2] = om;
    double* rr = ra + 3;
    if (mc) {
      const double* w = S.w + static_cast<size_t>(r) * K;
      const double* Ai = X.Ainv.data();
      const double* beta = X.beta.data();
      for (uint32_t k = 0; k < K; ++k) dw[k] = w[k] - wbar[k];
      for (uint32_t k = 0; k < K; ++k) {
        double v = 0.0;
        for (uint32_t l = 0; l < K; ++l) v += Ai[k * K + l] * dw[l];
        aw[k] = v;
      }
      for (uint32_t a = 0; a < M; ++a) {
        double res = y[a] - ybar[a];
        for (uint32_t k = 0; k < K; ++k) res -= dw[k] * beta[k * M + a];
        for (uint32_t k = 0; k < K; ++k) {
          const uint32_t j = k + K * a;
          const double rho = aw[k] * res * g[j];
          rr[j] = om * rho;
          SS += om * (rho * rho);
        }
      }
      if (X.stab) {
        double* sm = rr + D;
        for (uint32_t k = 0; k < K; ++k) {
          sm[k] = w[k] < wbar[k] ? 1.0 : 0.0;
          sm[K + k] = om * w[k];
          sm[2 * K + k] = om * (w[k] * w[k]);
        }
      }
    } else if (ll) {
      const double rho = X.llfit[i] - y[0];  // grf's sign: prediction - outcome
      rr[0] = om * rho;
      SS += om * (rho * rho);
    } else {
      for (uint32_t a = 0; a < M; ++a) {
        rr[a] = om * y[a];
        SS += om * (y[a] * y[a]);
      }
    }
  }
  double* N = X.node.data();
  std::fill(X.node.begin(), X.node.end(), 0.0);
  for (uint32_t i = 0; i < m; ++i) addv(N, X.racc.data() + static_cast<size_t>(i) * A, A);
  tol_ = 1e-12 * SS;
  if (X.stab) {
    const double* Z = N + 3 + D + K;
    const double* Z2 = Z + K;
    for (uint32_t k = 0; k < K; ++k) X.minc[k] = P_.alpha * (Z2[k] - Z[k] * Z[k] / N[2]);
  }
  const double kk = std::ceil(P_.alpha * static_cast<double>(m));
  X.kmin = kk < 1.0 ? 1u : static_cast<uint32_t>(kk);
  return false;
}

// One candidate from its left side L (accumulator of width A); the right side is the node
// minus it.  Counts (n, small w, alpha) are row counts; Omega and the sums omega-weighted.
void TreeBuilder::multi_eval(uint32_t pos, uint32_t a, uint32_t b, uint32_t na, const double* L) {
  const MultiScratch& X = *ms_;
  const double* N = X.node.data();
  const uint32_t K = X.K, D = X.D;
  const double nL = L[0], nR = N[0] - nL;
  const double pL = L[1], pR = N[1] - pL;
  if (pL == 0 || pR == 0) return;
  const double WL = L[2], WR = N[2] - WL;
  const double lam = P_.imbalance;
  if (X.stab) {
    const double mns = static_cast<double>(P_.min_node_size);
    const double* cL = L + 3 + D;
    const double* cN = N + 3 + D;
    for (uint32_t k = 0; k < K; ++k) {
      const double cl = cL[k], cr = cN[k] - cl;
      if (cl < mns || nL - cl < mns || cr < mns || nR - cr < mns) return;
    }
    const double* ZL = cL + K;
    const double* Z2L = ZL + K;
    const double* ZN = cN + K;
    const double* Z2N = ZN + K;
    bool posL = false, posR = false;
    for (uint32_t k = 0; k < K; ++k) {
      const double sizeL = Z2L[k] - ZL[k] * ZL[k] / WL;
      if (sizeL < X.minc[k]) return;
      posL = posL || sizeL > 0;
    }
    for (uint32_t k = 0; k < K; ++k) {
      const double ZR = ZN[k] - ZL[k], Z2R = Z2N[k] - Z2L[k];
      const double sizeR = Z2R - ZR * ZR / WR;
      if (sizeR < X.minc[k]) return;
      posR = posR || sizeR > 0;
    }
    if (lam > 0 && (!posL || !posR)) return;
  } else {
    if (nL < X.kmin || nR < X.kmin) return;
  }
  const double* SL = L + 3;
  const double* SN = N + 3;
  double s1 = 0.0, s2 = 0.0;
  for (uint32_t d = 0; d < D; ++d) {
    const double sl = SL[d], sr = SN[d] - sl;
    s1 += sl * sl;
    s2 += sr * sr;
  }
  const bool prob = d_.mspec->mode == kMultiProb || d_.mspec->mode == kMultiQuant;
  double dec = s1 / (prob ? nL : WL) + s2 / (prob ? nR : WR);
  if (lam > 0) dec -= lam * (1.0 / nL + 1.0 / nR);
  consider(pos, a, b, dec, na);
}

void TreeBuilder::multi_search_var(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end) {
  MultiScratch& X = *ms_;
  const uint32_t A = X.A;
  const uint32_t m = end - begin;
  const uint32_t nc = d_.codes->n_codes[var];
  const bool col_na = has_na_[var] != 0;
  uint32_t* bin = X.bin.data();
  uint32_t* list = X.list.data();
  uint32_t* rc = X.rcode.data();
  double* na = X.na.data();
  std::fill(X.na.begin(), X.na.end(), 0.0);
  uint32_t naN = 0, u = 0;
  const double* racc = X.racc.data();
  with_column(*d_.codes, var, [&](auto col) {
    const uint32_t* rows = rows_.data() + begin;
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t c = col[rows[i]];
      rc[i] = c;
      if (col_na && c == nc) {
        ++naN;
        addv(na, racc + static_cast<size_t>(i) * A, A);
        continue;
      }
      if (bin[c] == 0) {
        bin[c] = 1;
        list[u++] = c;
      }
    }
  });
  if (u == 0 || (u == 1 && naN == 0)) {
    for (uint32_t q = 0; q < u; ++q) bin[list[q]] = 0;
    return;
  }
  // per-code totals, codes ascending, each summing its rows in local-index order
  std::sort(list, list + u);
  double* qa = X.qacc.data();
  for (uint32_t q = 0; q < u; ++q) bin[list[q]] = q + 1;
  std::fill(qa, qa + static_cast<size_t>(u) * A, 0.0);
  for (uint32_t i = 0; i < m; ++i) {
    const uint32_t c = rc[i];
    if (col_na && c == nc) continue;
    addv(qa + static_cast<size_t>(bin[c] - 1) * A, racc + static_cast<size_t>(i) * A, A);
  }
  for (uint32_t q = 0; q < u; ++q) bin[list[q]] = 0;
  // sweep (SPEC 11.3 canonical order): thresholds ascending, NA-left then NA-right at
  // each, the NA-only split last
  double* L = X.left.data();
  double* T = X.tmp.data();
  std::fill(X.left.begin(), X.left.end(), 0.0);
  for (uint32_t j = 0; j + 1 < u; ++j) {
    addv(L, qa + static_cast<size_t>(j) * A, A);
    if (naN == 0) {
      multi_eval(pos, list[j], list[j + 1], kNaDefault, L);
    } else {
      for (uint32_t c = 0; c < A; ++c) T[c] = L[c] + na[c];
      multi_eval(pos, list[j], list[j + 1], kNaLeft, T);
      multi_eval(pos, list[j], list[j + 1], kNaRight, L);
    }
  }
  if (naN > 0) {  // every non-missing row LEFT: the node minus the missing rows
    const double* N = X.node.data();
    for (uint32_t c = 0; c < A; ++c) T[c] = N[c] - na[c];
    multi_eval(pos, 0, 0, kNaOnly, T);
  }
}

void TreeBuilder::multi_search_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end) {
  // SPEC 11.4 ordered search (SPEC 23.3: categories by the omega-weighted mean of rho's
  // first component; 0 without positive weight; ties by category index).
  MultiScratch& X = *ms_;
  const uint32_t A = X.A;
  const uint32_t m = end - begin;
  uint32_t* bin = X.bin.data();
  uint32_t* list = X.list.data();
  double* qa = X.qacc.data();
  const double* racc = X.racc.data();
  uint32_t u = 0;
  with_column(*d_.codes, var, [&](auto col) {
    const uint32_t* rows = rows_.data() + begin;
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t c = col[rows[i]];
      if (bin[c] == 0) {
        bin[c] = ++u;
        list[u - 1] = c;
        std::fill(qa + static_cast<size_t>(u - 1) * A, qa + static_cast<size_t>(u) * A, 0.0);
      }
      addv(qa + static_cast<size_t>(bin[c] - 1) * A, racc + static_cast<size_t>(i) * A, A);
    }
  });
  fkey_.resize(u);
  const bool quant = d_.mspec->mode == kMultiQuant;  // SPEC 24.3: mean class index
  for (uint32_t j = 0; j < u; ++j) {
    const double* q = qa + static_cast<size_t>(j) * A;
    double s1 = q[3];
    if (quant) {
      s1 = 0.0;
      for (uint32_t k = 1; k < X.D; ++k) s1 += k * q[3 + k];
    }
    fkey_[j] = FacKey{q[1] > 0 ? s1 / q[2] : 0.0, list[j], j};
  }
  std::sort(fkey_.begin(), fkey_.end(), [](const FacKey& a, const FacKey& b) {
    return a.s < b.s || (a.s == b.s && a.c < b.c);
  });
  std::vector<uint32_t>& order = fac_order_[pos];
  order.resize(u);
  double* L = X.left.data();
  std::fill(X.left.begin(), X.left.end(), 0.0);
  for (uint32_t r = 0; r < u; ++r) {
    order[r] = fkey_[r].c;
    if (r + 1 < u) {
      addv(L, qa + static_cast<size_t>(fkey_[r].i) * A, A);
      multi_eval(pos, r + 1, 0, kFactorPrefix, L);
    }
  }
  for (uint32_t j = 0; j < u; ++j) bin[list[j]] = 0;
}

void TreeBuilder::process_multi(const StackItem& item, Tree& out) {
  const uint32_t node = item.node;
  Stream rng(item.key);
  const uint32_t m = item.end - item.begin;
  const uint32_t* rows = rows_.data() + item.begin;
  N_ = m;  // every weight is 1 (SPEC 14.3)
  if (fix_node_ != kNoValue32) {
    // the left child of fix_node_: the parent's default NA direction (SPEC 11.3)
    if (2 * N_ < fix_N_) out.nodes[fix_node_].var_flags |= kNaRightBit;
    fix_node_ = kNoValue32;
  }
  const bool rule1 = N_ <= P_.min_node_size;
  const bool rule2 = P_.max_depth > 0 && item.depth >= P_.max_depth;
  if (rule1 || rule2 || multi_relabel(rows, m)) {
    multi_leaf(node, item.begin, item.end, out);
    return;
  }

  // mtry (SPEC 4 / 15.3): partial Fisher-Yates on the identity permutation, undone.
  const uint32_t p = static_cast<uint32_t>(d_.p);
  const uint32_t mtry = node_mtry(rng);
  for (uint32_t k = 0; k < mtry; ++k) {
    const uint32_t j = k + rng.bounded(p - k);
    std::swap(perm_[k], perm_[j]);
    swaps_[k] = j;
    vars_[k] = perm_[k];
  }
  for (uint32_t k = mtry; k-- > 0;) std::swap(perm_[k], perm_[swaps_[k]]);

  best_ = -std::numeric_limits<double>::infinity();
  cands_.clear();
  for (uint32_t pos = 0; pos < mtry; ++pos) {
    const uint32_t var = vars_[pos];
    if (d_.codes->is_factor[var])
      multi_search_factor(pos, var, item.begin, item.end);
    else
      multi_search_var(pos, var, item.begin, item.end);
  }
  if (cands_.empty() || !(best_ > 0)) {
    multi_leaf(node, item.begin, item.end, out);
    return;
  }

  const uint32_t n_tied = static_cast<uint32_t>(cands_.size());
  const Candidate ch = cands_[n_tied > 1 ? rng.bounded(n_tied) : 0];
  const uint32_t var = vars_[ch.pos];
  const uint32_t nc = d_.codes->n_codes[var];
  double sv = 0.0;
  uint32_t sc = kNoValue32;
  const bool fac = ch.na >= kFactorPrefix;
  if (fac) {
    // split_factor below
  } else if (ch.na == kNaOnly) {
    sv = std::numeric_limits<double>::infinity();
    sc = nc - 1;
  } else {
    const std::vector<double>& hi = d_.codes->hi[var];
    const std::vector<double>& lo = d_.codes->lo[var];
    sv = mmidpoint(hi[ch.a], lo[ch.b]);
    sc = static_cast<uint32_t>(
        std::upper_bound(hi.begin() + ch.a, hi.begin() + ch.b, sv) - hi.begin() - 1);
    const uint32_t t = sc + 1;  // straddle rule (binned mode only; SPEC 5)
    if (t < ch.b && lo[t] <= sv) {
      const double L = mmidpoint(hi[sc], lo[t]);
      const double U = mmidpoint(hi[t], lo[t + 1]);
      if (sv - L <= U - sv) {
        sv = L;
      } else {
        sv = U;
        sc = t;
      }
    }
  }
  bool fac_na_right = false;
  uint32_t mid;
  if (fac) {
    mid = split_factor(ch, var, item.begin, item.end, out, fac_na_right, sv);
  } else {
    const bool na_left = ch.na == kNaLeft;
    mid = with_column(*d_.codes, var, [&](auto col) {
      uint32_t* rw = rows_.data();
      uint32_t* tmp = tmp_.data();
      uint32_t l = item.begin, nr = 0;
      for (uint32_t i = item.begin; i < item.end; ++i) {
        const uint32_t r = rw[i];
        const uint32_t c = col[r];
        const uint32_t go_left = (c <= sc) | (na_left & (c == nc));
        rw[l] = r;
        tmp[nr] = r;
        l += go_left;
        nr += 1 - go_left;
      }
      std::copy(tmp, tmp + nr, rw + l);
      return l;
    });
  }
  const uint32_t left = static_cast<uint32_t>(out.nodes.size());
  out.nodes.push_back(Node{0, 0, 0.0});
  out.nodes.push_back(Node{0, 0, 0.0});
  out.split_code.push_back(kNoValue32);
  out.split_code.push_back(kNoValue32);
  out.lstats.resize(lsw_ * out.nodes.size(), kNaN);
  const bool na_right = fac ? fac_na_right : (ch.na == kNaRight || ch.na == kNaOnly);
  out.nodes[node] = Node{left, var | (na_right ? kNaRightBit : 0u) | (fac ? kFactorBit : 0u), sv};
  out.split_code[node] = sc;
  if (ch.na == kNaDefault) {
    fix_node_ = node;
    fix_N_ = N_;
  }
  stack_.push_back(StackItem{left + 1, mid, item.end, item.depth + 1, right_key(item.key)});
  stack_.push_back(StackItem{left, item.begin, mid, item.depth + 1, left_key(item.key)});
}

}  // namespace frf
