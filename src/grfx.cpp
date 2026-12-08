// SPEC 23: R entry points of the instrumental forest (causal path, P.iv) and of the vector
// path (multi.cpp: multi-arm / lm forests and the multi-output regression forest).
// Training packs the forest as cpp_causal_train does (leaf_stats LW wide); prediction
// regenerates OOB membership from the seed (SPEC 14.6) and solves per row.  Each row sums
// over trees in tree order, so the output does not depend on the thread count.
// With FRF_NO_CAUSAL defined, the instrumental, multi-causal and causal survival modes
// (0, 1 and 6) are not built: both entry points stop on them.
#include "fpcontract.h"  // first: see the header
#include <cpp11.hpp>

#include <climits>
#include <cmath>
#include <cstring>
#include <limits>
#include <memory>
#include <vector>

#include "codes.h"
#include "descent.h"
#include "forest.h"
#include "grow.h"
#include "multi.h"
#include "parallel.h"

using namespace frf;

namespace {

// (Small helpers, as frf.cpp's.)
cpp11::writable::list gx_list(std::vector<SEXP> values, std::vector<const char*> names) {
  const R_xlen_t n = static_cast<R_xlen_t>(values.size());
  cpp11::writable::list out(n);
  cpp11::writable::strings nm(n);
  for (R_xlen_t i = 0; i < n; ++i) {
    out[i] = values[i];
    nm[i] = names[i];
  }
  out.names() = nm;
  return out;
}
uint64_t gx_seed(SEXP seed) {
  if (TYPEOF(seed) == STRSXP) return std::strtoull(CHAR(STRING_ELT(seed, 0)) + 2, nullptr, 16);
  return static_cast<uint64_t>(static_cast<int64_t>(REAL(seed)[0]));
}
void gx_check_interrupt(void*) { R_CheckUserInterrupt(); }
bool gx_interrupt() { return R_ToplevelExec(gx_check_interrupt, nullptr) == FALSE; }
[[noreturn]] void gx_stop_interrupted() { cpp11::stop("frf: interrupted by the user"); }
uint64_t gx_bitset_words() {
  SEXP o = Rf_GetOption1(Rf_install("frf.max.bitset.bytes"));
  if (Rf_isNull(o)) return uint64_t{1} << 29;
  if (!Rf_isNumeric(o) || Rf_xlength(o) != 1 || ISNAN(Rf_asReal(o)) || Rf_asReal(o) < 0)
    cpp11::stop("frf: getOption(\"frf.max.bitset.bytes\") must be one number >= 0");
  const double w = std::floor(Rf_asReal(o) / 4);
  return w >= static_cast<double>(INT_MAX) ? static_cast<uint64_t>(INT_MAX) : static_cast<uint64_t>(w);
}
bool gx_clusters(SEXP cl, size_t n, int spc, ClusterInfo& ci) {
  if (Rf_isNull(cl)) return false;
  if (static_cast<size_t>(Rf_xlength(cl)) != n) cpp11::stop("frf: bad clusters");
  const int* c = INTEGER(cl);
  uint32_t C = 0;
  for (size_t i = 0; i < n; ++i) {
    if (c[i] < 0) cpp11::stop("frf: bad clusters");
    C = std::max(C, static_cast<uint32_t>(c[i]) + 1);
  }
  ci.C = C;
  ci.spc = static_cast<uint32_t>(spc);
  ci.off.assign(static_cast<size_t>(C) + 1, 0);
  ci.of.resize(n);
  ci.rows.resize(n);
  for (size_t i = 0; i < n; ++i) {
    ci.of[i] = static_cast<uint32_t>(c[i]);
    ++ci.off[ci.of[i] + 1];
  }
  for (uint32_t k = 0; k < C; ++k) ci.off[k + 1] += ci.off[k];
  std::vector<uint32_t> cur(ci.off.begin(), ci.off.end() - 1);
  for (size_t i = 0; i < n; ++i) ci.rows[cur[ci.of[i]]++] = static_cast<uint32_t>(i);
  return true;
}
#ifndef FRF_NO_CAUSAL
// SPEC 14.7: grf's ObjectiveBayesDebiaser.
double gx_debias(double vb, double noise, double B) {
  const double e = vb - noise;
  const double s = std::max(vb, noise) * std::sqrt(2.0 / B);
  if (std::fabs(s) <= 1e-10) return 0.0;
  const double q = e / s;
  const double phi = std::exp(-q * q / 2) * 0.398942280401432677939946;
  const double Phi = 0.5 * std::erfc(-q / std::sqrt(2.0));
  return e + s * phi / Phi;
}
#endif
size_t gx_block(size_t n, int threads) {
  const size_t parts = static_cast<size_t>(threads) * 2;
  const size_t target = (n + parts - 1) / parts;
  size_t bs = (target + 63) / 64 * 64;
  return std::min<size_t>(std::max<size_t>(bs, 256), 65536);
}
// n x c column-major R matrix (or vector, c = 1) to row-major.
std::vector<double> gx_rows(SEXP v, size_t n, uint32_t c) {
  if (static_cast<size_t>(Rf_xlength(v)) != n * c) cpp11::stop("frf: bad matrix shape");
  const double* p = REAL(v);
  std::vector<double> out(n * c);
  for (uint32_t j = 0; j < c; ++j)
    for (size_t i = 0; i < n; ++i) out[i * c + j] = p[j * n + i];
  return out;
}
// SPEC 27: the causal survival forest (causal path, P.csurv)
constexpr int kCausalSurv = 6;
// mode 0: instrumental (causal path); kCausalSurv; else a MultiSpec mode.
uint32_t gx_width(int mode, uint32_t K, uint32_t M) {
  if (mode == kCausalSurv) return static_cast<uint32_t>(kCsLS);
  return mode == 0 ? static_cast<uint32_t>(kIvLS) : multi_leaf_width(mode, K, M);
}

}  // namespace

namespace {
// SPEC 25.4: the ll split's inputs (mode kLLSplit)
struct LLSplitArgs {
  SEXP llx;
  double lambda;
  bool weight_penalty;
  double cutoff;
  SEXP beta;
};

// SPEC 23: train an instrumental (mode 0: y, w = treatment, z = instrument, rfw), a
// multi-causal (mode 1: y n x M, w n x K, gw, stabilize) or a multi-output regression
// forest (mode 2, or 3 with the probability criterion: y n x M), a quantile forest (mode
// 4: y n x 1, gw = the sorted unique quantiles; SPEC 24.3), or with ll an ll-split forest
// (mode 5; SPEC 25.4).
cpp11::list grf_train(SEXP x, int mode, SEXP y, SEXP w, SEXP z, int K, int M, SEXP gw,
                      double rfw, int mtry, double min_node_size, int max_depth, int n_sample,
                      int num_trees, int ci_group, SEXP seed, int max_bins, int num_threads,
                      SEXP fac_k, bool honesty, double honesty_fraction, bool honesty_prune,
                      double alpha, double imbalance, bool stabilize, bool poisson_mtry,
                      SEXP sample_weights, SEXP clusters, int spc, const LLSplitArgs* ll) {
  const size_t n = static_cast<size_t>(Rf_nrows(x)), p = static_cast<size_t>(Rf_ncols(x));
  const int threads = num_threads < 1 ? 1 : num_threads;
  CodeMatrix cm;
  if (!build_codes(REAL(x), n, p, static_cast<uint32_t>(max_bins), threads, gx_interrupt, cm,
                   Rf_xlength(fac_k) ? INTEGER(fac_k) : nullptr))
    gx_stop_interrupted();
  TrainData data;
  data.codes = &cm;
  data.n = n;
  data.p = p;
  if (!Rf_isNull(sample_weights)) {
    if (static_cast<size_t>(Rf_xlength(sample_weights)) != n) cpp11::stop("frf: bad sample weights");
    data.sw = REAL(sample_weights);
  }
  ClusterInfo ci;
  if (gx_clusters(clusters, n, spc, ci)) data.clus = &ci;
  Params P;
  P.classification = false;
  P.K = 0;
  MultiSpec S;
  std::vector<double> yrow, wrow, llrow;
#ifndef FRF_NO_CAUSAL
  if (mode == 0) {
    if (static_cast<size_t>(Rf_xlength(y)) != n || static_cast<size_t>(Rf_xlength(w)) != n ||
        static_cast<size_t>(Rf_xlength(z)) != n)
      cpp11::stop("frf: bad instrumental data");
    data.yreg = REAL(y);
    data.wtr = REAL(w);
    data.zins = REAL(z);
    data.rfw = rfw;
    P.causal = true;
    P.iv = true;
  } else if (mode == kCausalSurv) {
    // SPEC 27: y = psi numerator, w = psi denominator, z = W - W.hat, gw = D
    if (static_cast<size_t>(Rf_xlength(y)) != n || static_cast<size_t>(Rf_xlength(w)) != n ||
        static_cast<size_t>(Rf_xlength(z)) != n || static_cast<size_t>(Rf_xlength(gw)) != n)
      cpp11::stop("frf: bad causal survival data");
    data.yreg = REAL(y);
    data.wtr = REAL(w);
    data.zins = REAL(z);
    data.cs_fail = REAL(gw);
    P.causal = true;
    P.csurv = true;
  } else
#endif
  {
    S.mode = mode;
    S.M = static_cast<uint32_t>(M);
    S.K = mode == kMultiCausal ? static_cast<uint32_t>(K) : 0;
    S.D = mode == kMultiCausal ? S.K * S.M : S.M;
    if (mode == kMultiQuant) {  // SPEC 24.3: gw carries the sorted unique quantiles
      S.qcut.assign(REAL(gw), REAL(gw) + Rf_xlength(gw));
      S.D = static_cast<uint32_t>(S.qcut.size()) + 1;
    }
    S.LW = multi_leaf_width(mode, S.K, S.M);
    S.stabilize = stabilize;
    yrow = gx_rows(y, n, S.M);
    S.y = yrow.data();
    if (mode == kLLSplit) {
      if (ll == nullptr || S.M != 1 || TYPEOF(ll->llx) != REALSXP ||
          static_cast<size_t>(Rf_nrows(ll->llx)) != n)
        cpp11::stop("frf: bad ll split inputs");
      S.llq = static_cast<uint32_t>(Rf_ncols(ll->llx));
      llrow = gx_rows(ll->llx, n, S.llq);
      S.llx = llrow.data();
      S.ll_lambda = ll->lambda;
      S.ll_weight_penalty = ll->weight_penalty;
      S.ll_cutoff = static_cast<uint64_t>(ll->cutoff);
      if (S.ll_cutoff > 0) {
        if (TYPEOF(ll->beta) != REALSXP || Rf_xlength(ll->beta) != static_cast<R_xlen_t>(S.llq) + 1)
          cpp11::stop("frf: bad ll split inputs");
        S.ll_beta.assign(REAL(ll->beta), REAL(ll->beta) + S.llq + 1);
      }
    }
    if (mode == kMultiCausal) {
      wrow = gx_rows(w, n, S.K);
      S.w = wrow.data();
      if (static_cast<uint32_t>(Rf_xlength(gw)) != S.D) cpp11::stop("frf: bad gradient weights");
      S.g.assign(REAL(gw), REAL(gw) + S.D);
    }
    data.mspec = &S;
    P.multi = true;
  }
  P.weighted = data.sw != nullptr;
  P.clustered = data.clus != nullptr;
  P.mtry = static_cast<uint32_t>(mtry);
  P.min_node_size = static_cast<uint64_t>(min_node_size);
  P.min_bucket = 1;
  P.max_depth = max_depth > 0 ? static_cast<uint32_t>(max_depth) : 0;
  P.replace = false;
  P.n_sample = static_cast<uint32_t>(n_sample);
  P.num_trees = static_cast<uint32_t>(num_trees);
  P.seed64 = gx_seed(seed);
  P.debug = false;
  P.oob = false;
  P.honesty = honesty;
  P.honesty_fraction = honesty_fraction;
  P.honesty_prune = honesty_prune;
  P.alpha = alpha;
  P.imbalance = imbalance;
  P.stabilize = stabilize;
  P.poisson_mtry = poisson_mtry;
  P.ci_group = static_cast<uint32_t>(ci_group);
  const uint32_t G = P.ci_group;
  std::atomic<uint64_t> bitset_words{0};
  P.bitset_words = &bitset_words;
  P.max_bitset_words = gx_bitset_words();
  const uint32_t LW = gx_width(mode, S.K, S.M);

  std::vector<Tree> trees(P.num_trees);
  std::atomic<bool> stop{false};
  const double ns = P.n_sample;
  const double work = (10.0 + 3.0 * P.mtry) * P.num_trees * ns * std::log2(ns + 1.0) *
                      (mode == 0 || mode == kCausalSurv ? 4.0 : 4.0 + S.D);
  if (parallel_items(
          P.num_trees / G, threads, stop, gx_interrupt,
          [&](int) { return std::unique_ptr<TreeBuilder>(new TreeBuilder(data, P)); },
          [&](std::unique_ptr<TreeBuilder>& b, uint64_t g) {
            for (uint32_t j = 0; j < G; ++j) {
              const uint32_t t = static_cast<uint32_t>(g) * G + j;
#ifndef FRF_NO_CAUSAL
              if (mode == 0 || mode == kCausalSurv) b->grow_causal(t, trees[t]);
              else
#endif
              b->grow_multi(t, trees[t]);
            }
          },
          work))
    gx_stop_interrupted();

  std::vector<size_t> toff(P.num_trees + 1, 0);
  for (uint32_t t = 0; t < P.num_trees; ++t) toff[t + 1] = toff[t] + trees[t].nodes.size();
  const size_t total = toff[P.num_trees];
  if (total > static_cast<size_t>(INT_MAX) / LW) cpp11::stop("frf: forest too large");
  cpp11::writable::integers offsets(static_cast<R_xlen_t>(P.num_trees) + 1);
  cpp11::writable::integers left(static_cast<R_xlen_t>(total)), var(static_cast<R_xlen_t>(total)),
      scode(static_cast<R_xlen_t>(total)), flags(static_cast<R_xlen_t>(total));
  cpp11::writable::doubles value(static_cast<R_xlen_t>(total)),
      lstats(static_cast<R_xlen_t>(LW * total));
  int* op = INTEGER(offsets);
  int* lp = INTEGER(left);
  int* vp = INTEGER(var);
  int* sp = INTEGER(scode);
  int* fp = INTEGER(flags);
  double* valp = REAL(value);
  double* lsp = REAL(lstats);
  for (uint32_t t = 0; t <= P.num_trees; ++t) op[t] = static_cast<int>(toff[t]);
  for (uint32_t t = 0; t < P.num_trees; ++t) {
    const Tree& tr = trees[t];
    const size_t o = toff[t];
    for (size_t k = 0; k < tr.nodes.size(); ++k) {
      const uint32_t vf = tr.nodes[k].var_flags;
      const bool leaf = tr.nodes[k].left == 0;
      lp[o + k] = static_cast<int>(tr.nodes[k].left);
      vp[o + k] = static_cast<int>(vf & kVarMask);
      // SPEC 13 bit 2 = empty leaf: no estimation row (m_1 NaN)
      fp[o + k] = leaf ? (std::isnan(tr.lstats[LW * k + LW - 1]) ? 4 : 0)
                       : static_cast<int>(((vf >> 30) & 1u) | (((vf >> 31) & 1u) << 1));
      valp[o + k] = tr.nodes[k].value;
      sp[o + k] = tr.split_code[k] == kNoValue32 ? NA_INTEGER : static_cast<int>(tr.split_code[k]);
      std::memcpy(lsp + LW * (o + k), tr.lstats.data() + LW * k, LW * sizeof(double));
    }
  }
  std::vector<size_t> boff(P.num_trees + 1, 0);
  for (uint32_t t = 0; t < P.num_trees; ++t) boff[t + 1] = boff[t] + trees[t].bits.size();
  if (boff[P.num_trees] > static_cast<size_t>(INT_MAX)) cpp11::stop("frf: forest too large");
  cpp11::writable::integers bits(static_cast<R_xlen_t>(boff[P.num_trees]));
  cpp11::writable::integers bit_offsets(static_cast<R_xlen_t>(P.num_trees) + 1);
  {
    int* bo = INTEGER(bit_offsets);
    int* bp = INTEGER(bits);
    for (uint32_t t = 0; t <= P.num_trees; ++t) bo[t] = static_cast<int>(boff[t]);
    for (uint32_t t = 0; t < P.num_trees; ++t)
      if (!trees[t].bits.empty())
        std::memcpy(bp + boff[t], trees[t].bits.data(), trees[t].bits.size() * sizeof(uint32_t));
  }
  cpp11::writable::list forest = gx_list(
      {offsets, left, var, value, scode, flags, bits, bit_offsets, lstats},
      {"tree_offsets", "left", "var", "value", "split_code", "flags", "bits", "bit_offsets",
       "leaf_stats"});
  return gx_list({forest}, {"forest"});
}
}  // namespace

[[cpp11::register]]
cpp11::list cpp_grf_train(SEXP x, int mode, SEXP y, SEXP w, SEXP z, int K, int M, SEXP gw,
                          double rfw, int mtry, double min_node_size, int max_depth,
                          int n_sample, int num_trees, int ci_group, SEXP seed, int max_bins,
                          int num_threads, SEXP fac_k, bool honesty, double honesty_fraction,
                          bool honesty_prune, double alpha, double imbalance, bool stabilize,
                          bool poisson_mtry, SEXP sample_weights, SEXP clusters, int spc) {
  if (mode < 0 || (mode > kMultiQuant && mode != kCausalSurv)) cpp11::stop("frf: bad mode");
#ifdef FRF_NO_CAUSAL
  if (mode == 0 || mode == kMultiCausal || mode == kCausalSurv)
    cpp11::stop("frf: this build has no causal forests (FRF_NO_CAUSAL)");
#endif
  return grf_train(x, mode, y, w, z, K, M, gw, rfw, mtry, min_node_size, max_depth, n_sample,
                   num_trees, ci_group, seed, max_bins, num_threads, fac_k, honesty,
                   honesty_fraction, honesty_prune, alpha, imbalance, stabilize, poisson_mtry,
                   sample_weights, clusters, spc, nullptr);
}

// SPEC 25.4: an ll_regression_frf forest with the ll split (y: n; llx: n x q split
// variables; beta: q + 1, or NULL when cutoff = 0).  No sample weights.
[[cpp11::register]]
cpp11::list cpp_llf_train(SEXP x, SEXP y, SEXP llx, double ll_lambda, bool ll_weight_penalty,
                          double ll_cutoff, SEXP beta, int mtry, double min_node_size,
                          int max_depth, int n_sample, int num_trees, int ci_group, SEXP seed,
                          int max_bins, int num_threads, SEXP fac_k, bool honesty,
                          double honesty_fraction, bool honesty_prune, double alpha,
                          double imbalance, bool poisson_mtry, SEXP clusters, int spc) {
  const LLSplitArgs ll{llx, ll_lambda, ll_weight_penalty, ll_cutoff, beta};
  return grf_train(x, kLLSplit, y, R_NilValue, R_NilValue, 0, 1, R_NilValue, 0.0, mtry,
                   min_node_size, max_depth, n_sample, num_trees, ci_group, seed, max_bins,
                   num_threads, fac_k, honesty, honesty_fraction, honesty_prune, alpha,
                   imbalance, false, poisson_mtry, R_NilValue, clusters, spc, &ll);
}

namespace {

// Per-row estimates from the averaged leaf statistics a (LW) and the row's leaves.
struct RowSolver {
  int mode;
  uint32_t K, M, LW, G, T;
  bool variance;
  // scratch
  std::vector<double> Mt, R, V, Vi, psi1, rho, sr2, sg2, gr;
  void init() {
    const size_t k = K;
    Mt.resize(k * k);
    R.resize(k * M);
    V.resize((k + 1) * (k + 1));
    Vi.resize((k + 1) * (k + 1));
    psi1.resize(k);
    rho.resize(k);
    sr2.resize(k);
    sg2.resize(k);
    gr.resize(k);
  }
};

}  // namespace

// SPEC 23.2 - 23.4: predictions (n x P: 1, K x M or M columns), variance (n x K, or n) and,
// for the instrumental forest with yt / zt (OOB), the debiased error.
[[cpp11::register]]
cpp11::list cpp_grf_predict(SEXP x, cpp11::list forest, int mode, int K_, int M_, int num_trees,
                            int ci_group, bool oob, SEXP seed, int n_sample, bool variance,
                            int num_threads, bool has_na, SEXP clusters, int spc, SEXP yt,
                            SEXP zt, SEXP oob_words) {
#ifdef FRF_NO_CAUSAL
  if (mode == 0 || mode == kMultiCausal || mode == kCausalSurv)
    cpp11::stop("frf: this build has no causal forests (FRF_NO_CAUSAL)");
#endif
  const size_t n = static_cast<size_t>(Rf_nrows(x));
  const double* xp = REAL(x);
  const int* offsets = INTEGER(forest["tree_offsets"]);
  const int* left = INTEGER(forest["left"]);
  const int* var = INTEGER(forest["var"]);
  const double* value = REAL(forest["value"]);
  const int* flags = INTEGER(forest["flags"]);
  const double* ls = REAL(forest["leaf_stats"]);
  const uint32_t* fbits = nullptr;
  const int* fboff = nullptr;
  {
    SEXP b = forest["bits"];
    SEXP bo = forest["bit_offsets"];
    if (Rf_xlength(b) > 0) {
      fbits = reinterpret_cast<const uint32_t*>(INTEGER(b));
      fboff = INTEGER(bo);
    }
  }
  const uint32_t T = static_cast<uint32_t>(num_trees);
  const uint32_t G = static_cast<uint32_t>(ci_group);
  if (G < 1 || T % G != 0 || (variance && G < 2)) cpp11::stop("frf: bad CI group size");
  const bool csurv = mode == kCausalSurv;  // SPEC 27.5
  const uint32_t K = mode == kMultiCausal ? static_cast<uint32_t>(K_)
                                          : (mode == 0 || csurv ? 1u : 0u);
  const uint32_t M = static_cast<uint32_t>(M_);
  const uint32_t LW = gx_width(mode, K, M);
  if (static_cast<size_t>(Rf_xlength(forest["leaf_stats"])) !=
      static_cast<size_t>(LW) * static_cast<size_t>(offsets[T]))
    cpp11::stop("frf: leaf statistics do not match the forest type");
  if (variance && ((mode >= kMultiReg && !csurv) || (mode == kMultiCausal && M != 1)))
    cpp11::stop("frf: no variance estimates for this forest");
  const uint32_t PW = mode == 0 || csurv ? 1u : mode == kMultiCausal ? K * M : M;
  const uint32_t VW = mode == 0 || csurv ? 1u : K;
  ClusterInfo ci;
  const ClusterInfo* clp = gx_clusters(clusters, n, spc, ci) ? &ci : nullptr;
  const bool derr = mode == 0 && oob && !Rf_isNull(yt);
#ifndef FRF_NO_CAUSAL
  const double* yv = derr ? REAL(yt) : nullptr;
  const double* zv = derr ? REAL(zt) : nullptr;
#endif
  const int threads = num_threads < 1 ? 1 : num_threads;
  std::atomic<bool> stop{false};
  const double kNaN = std::numeric_limits<double>::quiet_NaN();

  // OOB: each tree's sample bits, regenerated per CI group (SPEC 14.6 / 16.2).
  const size_t nw = (n + 63) / 64;
  std::vector<uint64_t> inbits(oob ? nw * T : 0, 0);
  // SPEC 19.12 / 27.5: each tree's OOB sets as cpp_oob_words (n32 words per tree, bit set =
  // out of bag), passed as oob_words (deforested / merged forests) or in place of the seed
  // (causal survival; an ordinary seed is never an integer vector)
  SEXP owv = !Rf_isNull(oob_words) ? oob_words
                                   : (TYPEOF(seed) == INTSXP ? seed : R_NilValue);
  if (oob && !Rf_isNull(owv)) {
    const size_t n32 = (n + 31) / 32;
    if (static_cast<size_t>(Rf_xlength(owv)) != n32 * T)
      cpp11::stop("frf: bad out-of-bag words");
    const uint32_t* ow = reinterpret_cast<const uint32_t*>(INTEGER(owv));
    for (size_t t = 0; t < T; ++t)
      for (size_t i = 0; i < n; ++i)
        if (!((ow[t * n32 + (i >> 5)] >> (i & 31)) & 1u))
          inbits[t * nw + (i >> 6)] |= uint64_t{1} << (i & 63);
  } else if (oob) {
    const uint64_t seed64 = gx_seed(seed);
    struct S {
      std::unique_ptr<CausalSampler> s;
      std::vector<uint32_t> rows;
    };
    if (parallel_items(
            T / G, threads, stop, gx_interrupt,
            [&](int) {
              S st;
              st.s.reset(new CausalSampler(seed64, static_cast<uint32_t>(n),
                                           static_cast<uint32_t>(n_sample), G, clp));
              st.rows.resize(n);
              return st;
            },
            [&](S& st, uint64_t g) {
              for (uint32_t j = 0; j < G; ++j) {
                const uint32_t t = static_cast<uint32_t>(g) * G + j;
                const uint32_t m = st.s->units(t, st.rows.data());
                uint64_t* wb = &inbits[static_cast<size_t>(t) * nw];
                if (clp == nullptr) {
                  for (uint32_t q = 0; q < m; ++q) wb[st.rows[q] >> 6] |= uint64_t{1} << (st.rows[q] & 63);
                } else {
                  for (uint32_t q = 0; q < m; ++q) {
                    const uint32_t c = st.rows[q];
                    for (uint32_t a = clp->off[c]; a < clp->off[c + 1]; ++a) {
                      const uint32_t r = clp->rows[a];
                      wb[r >> 6] |= uint64_t{1} << (r & 63);
                    }
                  }
                }
              }
            },
            3.0 * static_cast<double>(n) * T))
      gx_stop_interrupted();
  }

  std::vector<double> pred(n * PW, kNaN), vest(variance ? n * VW : 0, kNaN), derv(derr ? n : 0, kNaN),
      exv(derr ? n : 0, kNaN);
  size_t bs = gx_block(n, threads);
  bs = std::min<size_t>(bs, std::max<size_t>(64, (size_t{1} << 20) / std::max<uint32_t>(T, 1) / 64 * 64));
  struct Scratch {
    std::vector<uint32_t> leaf;
    std::vector<uint32_t> rows;
    std::vector<double> s;
    RowSolver rs;
  };
  const size_t avg_size = T ? static_cast<size_t>(offsets[T]) / T : 1;
  if (parallel_items(
          (n + bs - 1) / bs, threads, stop, gx_interrupt,
          [&](int) {
            Scratch sc;
            sc.leaf.resize(bs * T);
            sc.rows.resize(bs);
            sc.s.resize(LW);
            sc.rs.mode = mode;
            sc.rs.K = K;
            sc.rs.M = M;
            sc.rs.LW = LW;
            sc.rs.G = G;
            sc.rs.T = T;
            sc.rs.variance = variance;
            sc.rs.init();
            return sc;
          },
          [&](Scratch& sc, uint64_t blk) {
            const size_t r0 = blk * bs, r1 = std::min(n, r0 + bs), m = r1 - r0;
            uint32_t* lc = sc.leaf.data();
            std::fill(lc, lc + m * T, kNoValue32);
            for (uint32_t t = 0; t < T; ++t) {
              size_t mo = 0;
              if (oob) {
                const uint64_t* wb = &inbits[static_cast<size_t>(t) * nw];
                for (size_t i = r0; i < r1; ++i)
                  if (!((wb[i >> 6] >> (i & 63)) & 1u)) sc.rows[mo++] = static_cast<uint32_t>(i);
              } else {
                for (size_t i = r0; i < r1; ++i) sc.rows[mo++] = static_cast<uint32_t>(i);
              }
              const int base = offsets[t];
              SoaView tv{left + base, var + base, value + base, flags + base};
              auto row_at = [&sc](size_t q) { return static_cast<size_t>(sc.rows[q]); };
              auto emit = [&](size_t i, uint32_t k) {
                const size_t g = static_cast<size_t>(base) + k;
                // empty (NaN) and zero-weight (|m_1| <= 1e-16) leaves give none
                if (std::fabs(ls[LW * g + LW - 1]) > 1e-16) lc[(i - r0) * T + t] = static_cast<uint32_t>(g);
              };
              if (fboff != nullptr && fboff[t + 1] > fboff[t]) {
                tv.bits = fbits + fboff[t];
                descend_lockstep<2>(tv, xp, n, mo, row_at, emit);
              } else if (has_na) {
                descend_lockstep<1>(tv, xp, n, mo, row_at, emit);
              } else {
                descend_lockstep(tv, xp, n, mo, row_at, emit);
              }
            }
            double* s = sc.s.data();
#ifndef FRF_NO_CAUSAL
            RowSolver& rs = sc.rs;
#endif
            for (size_t q = 0; q < m; ++q) {
              const size_t i = r0 + q;
              const uint32_t* lq = lc + q * T;
              std::fill(s, s + LW, 0.0);
              uint32_t k = 0;
              for (uint32_t t = 0; t < T; ++t) {
                if (lq[t] == kNoValue32) continue;
                const double* l = ls + LW * static_cast<size_t>(lq[t]);
                for (uint32_t c = 0; c < LW; ++c) s[c] += l[c];
                ++k;
              }
              if (k == 0) continue;
              const double kd = k;
#ifndef FRF_NO_CAUSAL
              if (csurv) {
                // SPEC 27.5 (grf CausalSurvivalPredictionStrategy)
                const double an = s[0] / kd, ad = s[1] / kd;
                const double tau = an / ad;
                pred[i] = tau;
                if (variance) {
                  double sr2 = 0.0, sg2 = 0.0;
                  uint32_t B = 0;
                  for (uint32_t g0 = 0; g0 + G <= T; g0 += G) {
                    bool good = true;
                    for (uint32_t j = 0; j < G; ++j) good = good && lq[g0 + j] != kNoValue32;
                    if (!good) continue;
                    double gp = 0.0;
                    for (uint32_t j = 0; j < G; ++j) {
                      const double* l = ls + LW * static_cast<size_t>(lq[g0 + j]);
                      const double psi = l[0] - l[1] * tau;
                      sr2 += psi * psi;
                      gp += psi;
                    }
                    gp /= G;
                    sg2 += gp * gp;
                    ++B;
                  }
                  if (B > 0) {
                    const double vb = sg2 / B, vt = sr2 / (static_cast<double>(B) * G);
                    vest[i] = gx_debias(vb, (vt - vb) / (G - 1), B) / (ad * ad);
                  }
                }
                continue;
              }
              if (mode == 0) {
                // SPEC 23.2 (grf InstrumentalPredictionStrategy); with Z = W the causal
                // predictor's arithmetic, operation for operation.
                const double ay = s[0] / kd, aw = s[1] / kd, az = s[2] / kd, ayz = s[3] / kd,
                             awz = s[4] / kd, azz = s[5] / kd, a1 = s[6] / kd;
                const double first = causal_rmul(awz, a1) - causal_rmul(aw, az);
                double tau = kNaN;
                if (first != 0) tau = (causal_rmul(ayz, a1) - causal_rmul(ay, az)) / first;
                pred[i] = tau;
                if (variance && first != 0) {
                  const double main = (ay - aw * tau) / a1;
                  double sr2 = 0.0, sg2 = 0.0;
                  uint32_t B = 0;
                  for (uint32_t g0 = 0; g0 + G <= T; g0 += G) {
                    bool good = true;
                    for (uint32_t j = 0; j < G; ++j) good = good && lq[g0 + j] != kNoValue32;
                    if (!good) continue;
                    double rbar = 0.0;
                    for (uint32_t j = 0; j < G; ++j) {
                      const double* l = ls + LW * static_cast<size_t>(lq[g0 + j]);
                      const double psi1 = l[3] - l[4] * tau - l[2] * main;
                      const double psi2 = l[0] - l[1] * tau - l[6] * main;
                      const double r = (a1 * psi1 - az * psi2) / first;
                      sr2 += r * r;
                      rbar += r;
                    }
                    rbar /= G;
                    sg2 += rbar * rbar;
                    ++B;
                  }
                  if (B > 0) {
                    const double vb = sg2 / B, vt = sr2 / (static_cast<double>(B) * G);
                    vest[i] = gx_debias(vb, (vt - vb) / (G - 1), B);
                  }
                }
                if (derr && k > 5) {
                  // grf's compute_error on the reduced form (Z on Y)
                  const double rden = causal_rmul(azz, a1) - causal_rmul(az, az);
                  double beta = kNaN;
                  if (rden != 0) beta = (causal_rmul(ayz, a1) - causal_rmul(ay, az)) / rden;
                  const double res = yv[i] - (zv[i] - az / a1) * beta - ay / a1;
                  const double km1 = kd - 1;
                  double bias = 0.0;
                  for (uint32_t t = 0; t < T; ++t) {
                    if (lq[t] == kNoValue32) continue;
                    const double* l = ls + LW * static_cast<size_t>(lq[t]);
                    const double wl = (kd * a1 - l[6]) / km1;
                    const double yl = (kd * ay - l[0]) / km1;
                    const double zl = (kd * az - l[2]) / km1;
                    const double yzl = (kd * ayz - l[3]) / km1;
                    const double zzl = (kd * azz - l[5]) / km1;
                    const double tl = (yzl * wl - yl * zl) / (zzl * wl - zl * zl);
                    const double rl = yv[i] - (zv[i] - zl / wl) * tl - yl / wl;
                    bias += (rl - res) * (rl - res);
                  }
                  bias *= km1 / kd;
                  derv[i] = res * res - bias;
                  exv[i] = bias;  // SPEC 32.18: grf's excess.error
                }
                continue;
              }
#endif
              for (uint32_t c = 0; c < LW; ++c) s[c] /= kd;
              const double a1 = s[LW - 1];
              if (mode != kMultiCausal) {  // SPEC 23.4
                for (uint32_t a = 0; a < M; ++a) pred[i * PW + a] = s[a] / a1;
                continue;
              }
#ifndef FRF_NO_CAUSAL
              // SPEC 23.3: theta = (a_ww a_1 - a_w a_w')^-1 (a_wy a_1 - a_w a_y')
              const double* ay = s;
              const double* aw = s + M;
              const double* awy = aw + K;
              const double* aww = awy + K * M;
              for (uint32_t r = 0; r < K; ++r) {
                for (uint32_t c = 0; c < K; ++c) rs.Mt[r * K + c] = aww[r + K * c] * a1 - aw[r] * aw[c];
                for (uint32_t a = 0; a < M; ++a) rs.R[r * M + a] = awy[r + K * a] * a1 - aw[r] * ay[a];
              }
              double det;
              if (!lu_solve(K, rs.Mt.data(), rs.R.data(), M, &det)) continue;
              for (uint32_t a = 0; a < M; ++a)
                for (uint32_t r = 0; r < K; ++r) pred[i * PW + r + K * a] = rs.R[r * M + a];
              if (!variance) continue;
              // little bags with V^-1 = [[a_ww, a_w], [a_w', a_1]]^-1 (M = 1)
              const uint32_t K1 = K + 1;
              std::fill(rs.V.begin(), rs.V.end(), 0.0);
              std::fill(rs.Vi.begin(), rs.Vi.end(), 0.0);
              for (uint32_t r = 0; r < K; ++r) {
                for (uint32_t c = 0; c < K; ++c) rs.V[r * K1 + c] = aww[r + K * c];
                rs.V[r * K1 + K] = aw[r];
                rs.V[K * K1 + r] = aw[r];
              }
              rs.V[K * K1 + K] = a1;
              for (uint32_t r = 0; r < K1; ++r) rs.Vi[r * K1 + r] = 1.0;
              if (!lu_solve(K1, rs.V.data(), rs.Vi.data(), K1, &det)) continue;
              const double* th = rs.R.data();  // K x 1
              double mu = ay[0];
              for (uint32_t r = 0; r < K; ++r) mu -= th[r] * aw[r];
              mu /= a1;
              std::fill(rs.sr2.begin(), rs.sr2.end(), 0.0);
              std::fill(rs.sg2.begin(), rs.sg2.end(), 0.0);
              uint32_t B = 0;
              for (uint32_t g0 = 0; g0 + G <= T; g0 += G) {
                bool good = true;
                for (uint32_t j = 0; j < G; ++j) good = good && lq[g0 + j] != kNoValue32;
                if (!good) continue;
                std::fill(rs.gr.begin(), rs.gr.end(), 0.0);
                for (uint32_t j = 0; j < G; ++j) {
                  const double* l = ls + LW * static_cast<size_t>(lq[g0 + j]);
                  const double* ly = l;
                  const double* lw = l + M;
                  const double* lwy = lw + K;
                  const double* lww = lwy + K * M;
                  const double l1 = l[LW - 1];
                  double psi2 = ly[0] - l1 * mu;
                  for (uint32_t r = 0; r < K; ++r) {
                    double v = lwy[r] - lw[r] * mu;
                    for (uint32_t c = 0; c < K; ++c) v -= lww[r + K * c] * th[c];
                    rs.psi1[r] = v;
                    psi2 -= lw[r] * th[r];
                  }
                  for (uint32_t r = 0; r < K; ++r) {
                    double v = rs.Vi[r * K1 + K] * psi2;
                    for (uint32_t c = 0; c < K; ++c) v += rs.Vi[r * K1 + c] * rs.psi1[c];
                    rs.sr2[r] += v * v;
                    rs.gr[r] += v;
                  }
                }
                for (uint32_t r = 0; r < K; ++r) {
                  const double gb = rs.gr[r] / G;
                  rs.sg2[r] += gb * gb;
                }
                ++B;
              }
              if (B > 0)
                for (uint32_t r = 0; r < K; ++r) {
                  const double vb = rs.sg2[r] / B, vt = rs.sr2[r] / (static_cast<double>(B) * G);
                  vest[i * VW + r] = gx_debias(vb, (vt - vb) / (G - 1), B);
                }
#endif
            }
          },
          1.5 * static_cast<double>(n) * T * std::log2(static_cast<double>(avg_size) + 2.0)))
    gx_stop_interrupted();
  auto mat = [&](const std::vector<double>& v, size_t cols) {
    cpp11::writable::doubles o(static_cast<R_xlen_t>(n * cols));
    for (size_t i = 0; i < n; ++i)
      for (size_t c = 0; c < cols; ++c)
        o[static_cast<R_xlen_t>(c * n + i)] = std::isnan(v[i * cols + c]) ? NA_REAL : v[i * cols + c];
    o.attr("dim") = cpp11::writable::integers({static_cast<int>(n), static_cast<int>(cols)});
    return o;
  };
  cpp11::sexp pk = mat(pred, PW);
  cpp11::sexp vk = variance ? static_cast<SEXP>(mat(vest, VW)) : R_NilValue;
  cpp11::sexp dk = derr ? static_cast<SEXP>(mat(derv, 1)) : R_NilValue;
  cpp11::sexp ek = derr ? static_cast<SEXP>(mat(exv, 1)) : R_NilValue;
  return gx_list({pk, vk, dk, ek}, {"predictions", "variance", "debiased.error", "excess.error"});
}
