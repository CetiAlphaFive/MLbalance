// SPEC 24: quantile forests.
//   - quant_relabel: grf's QuantileRelabelingStrategy for the vector path (multi.cpp,
//     mode kMultiQuant), whose kMultiProb criterion is grf's ProbabilitySplittingRule.
//   - cpp_quantile_predict: grf's weighted quantiles from the SPEC 19.4 forest weights.
//   - cpp_quantreg_prepare: ranger's quantreg (Meinshausen) leaf and out-of-bag draws.
//   - cpp_quantile_type7: R's type-7 quantiles of each row of a node-value matrix.
#include "fpcontract.h"  // first: see the header
#include <cpp11.hpp>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <numeric>
#include <vector>

#include "leaves.h"
#include "multi.h"

namespace frf {

// SPEC 24.3: cutoff_j = y_(ceil(m q_j)) of the node's sorted outcomes, consecutive
// duplicates dropped; a row's class is the number of cutoffs strictly below its y.
double quant_relabel(const MultiSpec& S, MultiScratch& X, const uint32_t* rows, uint32_t m) {
  const uint32_t A = X.A, D = X.D;
  std::vector<double>& ys = X.qy;
  std::vector<double>& cut = X.qc;
  ys.resize(m);
  for (uint32_t i = 0; i < m; ++i) ys[i] = S.y[rows[i]];
  std::sort(ys.begin(), ys.end());
  cut.clear();
  for (double q : S.qcut) {
    const size_t idx = static_cast<size_t>(std::ceil(static_cast<double>(m) * q)) - 1;
    cut.push_back(ys[idx]);
  }
  cut.erase(std::unique(cut.begin(), cut.end()), cut.end());
  for (uint32_t i = 0; i < m; ++i) {
    double* ra = X.racc.data() + static_cast<size_t>(i) * A;
    ra[0] = 1.0;
    ra[1] = 1.0;
    ra[2] = 1.0;
    std::fill(ra + 3, ra + 3 + D, 0.0);
    const size_t k = static_cast<size_t>(
        std::lower_bound(cut.begin(), cut.end(), S.y[rows[i]]) - cut.begin());
    ra[3 + k] = 1.0;
  }
  return static_cast<double>(m);
}

}  // namespace frf

using namespace frf;

namespace {

// R glue (main thread), as in leaves.cpp.
void q_check_interrupt(void*) { R_CheckUserInterrupt(); }
bool q_interrupt_pending() { return R_ToplevelExec(q_check_interrupt, nullptr) == FALSE; }
[[noreturn]] void q_stop_intr() { cpp11::stop("frf: interrupted by the user"); }
int q_threads(int t) { return t < 1 ? 1 : t; }

uint64_t q_seed64(SEXP seed) {
  if (TYPEOF(seed) == STRSXP) return std::strtoull(CHAR(STRING_ELT(seed, 0)) + 2, nullptr, 16);
  return static_cast<uint64_t>(static_cast<int64_t>(REAL(seed)[0]));
}

SEXP q_elt(SEXP list, const char* name) {
  SEXP nm = Rf_getAttrib(list, R_NamesSymbol);
  for (R_xlen_t i = 0; i < Rf_xlength(list); ++i)
    if (std::strcmp(CHAR(STRING_ELT(nm, i)), name) == 0) return VECTOR_ELT(list, i);
  return R_NilValue;
}

ForestView q_forest_view(SEXP forest, int T) {
  ForestView F;
  F.T = static_cast<uint32_t>(T);
  SEXP off = q_elt(forest, "tree_offsets");
  if (TYPEOF(off) != INTSXP || Rf_xlength(off) < static_cast<R_xlen_t>(T) + 1)
    cpp11::stop("frf: invalid forest");
  F.offsets = INTEGER(off);
  F.left = INTEGER(q_elt(forest, "left"));
  F.var = INTEGER(q_elt(forest, "var"));
  F.value = REAL(q_elt(forest, "value"));
  SEXP fl = q_elt(forest, "flags");
  if (TYPEOF(fl) != INTSXP || Rf_xlength(fl) != static_cast<R_xlen_t>(F.offsets[T]))
    cpp11::stop("frf: invalid forest (no flags)");
  F.flags = INTEGER(fl);
  SEXP b = q_elt(forest, "bits"), bo = q_elt(forest, "bit_offsets");
  if (TYPEOF(b) == INTSXP && Rf_xlength(b) > 0 && TYPEOF(bo) == INTSXP &&
      Rf_xlength(bo) == static_cast<R_xlen_t>(T) + 1) {
    F.fbits = reinterpret_cast<const uint32_t*>(INTEGER(b));
    F.fboff = INTEGER(bo);
  }
  return F;
}

// spec = list(n, grf, replace, n_sample, honesty, honesty_fraction, G, clusters, spc)
SampleSpec q_sample_spec(SEXP spec, ClusterInfo& ci) {
  SampleSpec s;
  s.n = static_cast<uint32_t>(Rf_asInteger(q_elt(spec, "n")));
  s.grf = Rf_asLogical(q_elt(spec, "grf")) == TRUE;
  s.replace = Rf_asLogical(q_elt(spec, "replace")) == TRUE;
  s.n_sample = static_cast<uint32_t>(Rf_asInteger(q_elt(spec, "n_sample")));
  s.honesty = Rf_asLogical(q_elt(spec, "honesty")) == TRUE;
  s.honesty_fraction = Rf_asReal(q_elt(spec, "honesty_fraction"));
  s.G = static_cast<uint32_t>(std::max(1, Rf_asInteger(q_elt(spec, "G"))));
  SEXP cl = q_elt(spec, "clusters");
  if (!Rf_isNull(cl)) {
    if (TYPEOF(cl) != INTSXP || Rf_xlength(cl) != static_cast<R_xlen_t>(s.n))
      cpp11::stop("frf: bad clusters");
    const int* c = INTEGER(cl);
    uint32_t C = 0;
    for (uint32_t i = 0; i < s.n; ++i) {
      if (c[i] < 0) cpp11::stop("frf: bad clusters");
      C = std::max(C, static_cast<uint32_t>(c[i]) + 1);
    }
    ci.C = C;
    ci.spc = static_cast<uint32_t>(Rf_asInteger(q_elt(spec, "spc")));
    ci.off.assign(static_cast<size_t>(C) + 1, 0);
    ci.of.resize(s.n);
    ci.rows.resize(s.n);
    for (uint32_t i = 0; i < s.n; ++i) {
      ci.of[i] = static_cast<uint32_t>(c[i]);
      ++ci.off[ci.of[i] + 1];
    }
    for (uint32_t k = 0; k < C; ++k) ci.off[k + 1] += ci.off[k];
    std::vector<uint32_t> cur(ci.off.begin(), ci.off.end() - 1);
    for (uint32_t i = 0; i < s.n; ++i) ci.rows[cur[ci.of[i]]++] = i;
    s.cl = &ci;
  }
  return s;
}

// origin = list(seeds = list(seed, ...), tree_origin = int[T], tree_index = int[T])
std::vector<TreeOrigin> q_origins(SEXP origin, int T) {
  SEXP seeds = q_elt(origin, "seeds");
  SEXP to = q_elt(origin, "tree_origin"), ti = q_elt(origin, "tree_index");
  if (Rf_xlength(to) != T || Rf_xlength(ti) != T) cpp11::stop("frf: bad tree origins");
  std::vector<uint64_t> s(static_cast<size_t>(Rf_xlength(seeds)));
  for (size_t k = 0; k < s.size(); ++k)
    s[k] = q_seed64(VECTOR_ELT(seeds, static_cast<R_xlen_t>(k)));
  std::vector<TreeOrigin> o(static_cast<size_t>(T));
  for (int t = 0; t < T; ++t) {
    const int a = INTEGER(to)[t];
    if (a < 0 || static_cast<size_t>(a) >= s.size()) cpp11::stop("frf: bad tree origins");
    o[static_cast<size_t>(t)].seed64 = s[static_cast<size_t>(a)];
    o[static_cast<size_t>(t)].index = static_cast<uint32_t>(INTEGER(ti)[t]);
  }
  return o;
}

// R's type-7 quantile (stats::quantile.default, fuzz 0) of the sorted x[0, n), n > 0.
inline double type7(const double* x, size_t n, double p) {
  const double index = 1.0 + static_cast<double>(n - 1) * p;
  const double lo = std::floor(index), hi = std::ceil(index);
  const double qs = x[static_cast<size_t>(lo) - 1];
  const double xh = x[static_cast<size_t>(hi) - 1];
  if (index > lo && xh != qs) {
    const double h = index - lo;
    return (1 - h) * qs + h * xh;
  }
  return qs;
}

}  // namespace

// SPEC 24.4: grf's weighted quantiles (QuantilePredictionStrategy) of the nq rows of xq
// from the forest weights (SPEC 19.4; oob: xq is the training data, out-of-bag trees).
// y: the training outcomes; quantiles in any order, each computed independently.
[[cpp11::register]]
SEXP cpp_quantile_predict(SEXP xq, SEXP xtrain, SEXP y, SEXP forest, int num_trees, SEXP spec,
                          SEXP origin, bool oob, SEXP quantiles, int num_threads, bool q_na,
                          bool train_na) {
  ClusterInfo ci;
  const SampleSpec s = q_sample_spec(spec, ci);
  if (static_cast<size_t>(Rf_nrows(xtrain)) != s.n || static_cast<size_t>(Rf_xlength(y)) != s.n)
    cpp11::stop("frf: bad training data");
  const size_t nq = static_cast<size_t>(Rf_nrows(xq));
  const ForestView F = q_forest_view(forest, num_trees);
  const std::vector<TreeOrigin> orig = q_origins(origin, num_trees);
  const int threads = q_threads(num_threads);
  const double* yp = REAL(y);
  const double* qp = REAL(quantiles);
  const size_t Q = static_cast<size_t>(Rf_xlength(quantiles));
  // training rows ranked by (y, row): sorting a row's weights is then an integer sort
  std::vector<uint32_t> ord(s.n), rank(s.n);
  std::iota(ord.begin(), ord.end(), 0u);
  std::sort(ord.begin(), ord.end(), [&](uint32_t a, uint32_t b) {
    return yp[a] < yp[b] || (yp[a] == yp[b] && a < b);
  });
  for (uint32_t r = 0; r < s.n; ++r) rank[ord[r]] = r;
  LeafSamples LS;
  const int rc = build_leaf_samples(F, s, orig, REAL(xtrain), train_na, oob, threads,
                                    q_interrupt_pending, LS);
  if (rc == 1) q_stop_intr();
  if (rc == 2) cpp11::stop("frf: the forest's samples could not be regenerated");
  cpp11::sexp out(Rf_allocMatrix(REALSXP, static_cast<int>(nq), static_cast<int>(Q)));
  double* op = REAL(out);
  const double kNA = NA_REAL;
  // visit runs on workers: per-row output slots only; scratch per thread via thread_local
  // would leak across calls, so each call sorts into a local vector.
  if (forest_weights(F, LS, REAL(xq), nq, q_na, oob, threads, q_interrupt_pending,
                     [&](size_t i, const uint32_t* c, const double* a, size_t m) {
                       if (m == 0) {
                         for (size_t k = 0; k < Q; ++k) op[i + nq * k] = kNA;
                         return;
                       }
                       std::vector<std::pair<uint32_t, double>> v(m);
                       for (size_t e = 0; e < m; ++e) v[e] = {rank[c[e]], a[e]};
                       std::sort(v.begin(), v.end(),
                                 [](const std::pair<uint32_t, double>& p,
                                    const std::pair<uint32_t, double>& q) {
                                   return p.first < q.first;
                                 });
                       std::vector<double> cum(m);
                       double acc = 0.0;
                       for (size_t e = 0; e < m; ++e) {
                         acc += v[e].second;
                         cum[e] = acc;
                       }
                       const double last = yp[ord[v[m - 1].first]];
                       for (size_t k = 0; k < Q; ++k) {
                         const double q = qp[k];
                         const size_t e = static_cast<size_t>(
                             std::lower_bound(cum.begin(), cum.end(), q) - cum.begin());
                         op[i + nq * k] = e < m ? yp[ord[v[e].first]] : last;
                       }
                     }))
    q_stop_intr();
  return out;
}

// SPEC 24.1: ranger's quantreg values.  Per tree: the leaf of every training row (descent
// on xtrain), the leaves' populations (all rows, or the J2 rows with honesty), one draw per
// non-empty leaf (TAG_QREG stream) into qvalue (node order, NaN elsewhere); with want_oob,
// one draw per out-of-bag row from its leaf's population without it (TAG_QOOB), then per
// row minoob of its values (TAG_QSUB, partial Fisher-Yates).
[[cpp11::register]]
cpp11::list cpp_quantreg_prepare(SEXP xtrain, SEXP y, SEXP forest, int num_trees, SEXP spec,
                                 SEXP origin, SEXP seed, bool want_oob, int num_threads,
                                 bool train_na) {
  ClusterInfo ci;
  const SampleSpec s = q_sample_spec(spec, ci);
  const uint32_t n = s.n;
  if (static_cast<uint32_t>(Rf_nrows(xtrain)) != n || static_cast<uint32_t>(Rf_xlength(y)) != n)
    cpp11::stop("frf: bad training data");
  const ForestView F = q_forest_view(forest, num_trees);
  const std::vector<TreeOrigin> orig = q_origins(origin, num_trees);
  const uint32_t T = F.T;
  const int threads = q_threads(num_threads);
  const double* xp = REAL(xtrain);
  const double* yp = REAL(y);
  const size_t total = F.total_nodes();
  cpp11::writable::doubles qvalue(static_cast<R_xlen_t>(total));
  double* qv = REAL(qvalue);
  const double kNaN = std::numeric_limits<double>::quiet_NaN();
  std::fill(qv, qv + total, kNaN);
  // OOB draws, tree-major (n per tree); NaN = no value.  Only with want_oob.
  std::vector<double> ov(want_oob ? static_cast<size_t>(n) * T : 0);
  const bool need_regen = want_oob || s.honesty;
  struct Scratch {
    std::unique_ptr<SampleRegen> regen;
    std::vector<uint32_t> leaf, start, pos, pop;
    std::vector<uint8_t> in_pop;
  };
  std::atomic<bool> stop{false};
  const double work = leaves_work_ns(n, T, total / std::max<uint32_t>(T, 1) + 1) + 6.0 * n * T;
  if (parallel_items(
          T, threads, stop, q_interrupt_pending,
          [&](int) {
            Scratch sc;
            if (need_regen) sc.regen.reset(new SampleRegen(s));
            sc.leaf.resize(n);
            sc.pop.resize(n);
            sc.in_pop.resize(n);
            return sc;
          },
          [&](Scratch& sc, uint64_t t64) {
            const uint32_t t = static_cast<uint32_t>(t64);
            const uint32_t nn = F.n_nodes(t);
            const size_t base = F.base(t);
            uint32_t* leaf = sc.leaf.data();
            descend_tree(F, t, xp, n, n, train_na, [](size_t q) { return q; },
                         [leaf](size_t i, uint32_t k) { leaf[i] = k; });
            if (need_regen) sc.regen->draw(orig[t]);
            // the population: all rows, or the tree's estimation rows (J2) with honesty
            uint8_t* inp = sc.in_pop.data();
            if (s.honesty) {
              std::fill(sc.in_pop.begin(), sc.in_pop.end(), 0);
              for (uint32_t r : sc.regen->est()) inp[r] = 1;
            } else {
              std::fill(sc.in_pop.begin(), sc.in_pop.end(), 1);
            }
            // counting sort by leaf (rows increasing within a leaf)
            sc.start.assign(static_cast<size_t>(nn) + 1, 0);
            for (uint32_t i = 0; i < n; ++i) sc.start[leaf[i] + 1] += inp[i];
            for (uint32_t k = 0; k < nn; ++k) sc.start[k + 1] += sc.start[k];
            sc.pos.assign(sc.start.begin(), sc.start.end() - 1);
            uint32_t* pop = sc.pop.data();
            for (uint32_t i = 0; i < n; ++i)
              if (inp[i]) pop[sc.pos[leaf[i]]++] = i;
            const uint64_t tk = tree_key(orig[t].seed64, orig[t].index);
            Stream st(mix64(tk ^ TAG_QREG));
            const uint32_t* st0 = sc.start.data();
            for (uint32_t k = 0; k < nn; ++k) {
              const uint32_t c = st0[k + 1] - st0[k];
              if (F.left[base + k] != 0 || c == 0) continue;
              qv[base + k] = yp[pop[st0[k] + st.bounded(c)]];
            }
            if (!want_oob) return;
            double* o = ov.data() + static_cast<size_t>(t) * n;
            Stream so(mix64(tk ^ TAG_QOOB));
            for (uint32_t i = 0; i < n; ++i) {
              o[i] = kNaN;
              if (!sc.regen->oob(i)) continue;
              const uint32_t L = leaf[i];
              const uint32_t c0 = st0[L + 1] - st0[L];
              const uint32_t c = c0 - inp[i];  // without i itself
              if (c == 0) continue;
              uint32_t j = so.bounded(c);
              if (inp[i]) {  // skip i's own position (rows increasing in the leaf)
                const uint32_t* b = pop + st0[L];
                const uint32_t pi = static_cast<uint32_t>(std::lower_bound(b, b + c0, i) - b);
                if (j >= pi) ++j;
              }
              o[i] = yp[pop[st0[L] + j]];
            }
          },
          work))
    q_stop_intr();
  cpp11::writable::list res(3);
  res[0] = qvalue;
  if (!want_oob) {
    res[1] = R_NilValue;
    res[2] = cpp11::as_sexp(NA_INTEGER);
    res.names() = {"qvalue", "oob", "minoob"};
    return res;
  }
  // per row: its values in tree order, minoob of them (uniform ordered sample)
  std::vector<uint32_t> cnt(n, 0);
  for (uint32_t t = 0; t < T; ++t) {
    const double* o = ov.data() + static_cast<size_t>(t) * n;
    for (uint32_t i = 0; i < n; ++i) cnt[i] += !std::isnan(o[i]);
  }
  uint32_t minoob = n == 0 ? 0 : *std::min_element(cnt.begin(), cnt.end());
  cpp11::sexp om(Rf_allocMatrix(REALSXP, static_cast<int>(n), static_cast<int>(minoob)));
  double* mp = REAL(om);
  const uint64_t seed64 = q_seed64(seed);
  std::atomic<bool> stop2{false};
  const size_t bs = 256;
  if (minoob > 0 &&
      parallel_items(
          (n + bs - 1) / bs, threads, stop2, q_interrupt_pending,
          [&](int) { return std::vector<double>(T); },
          [&](std::vector<double>& v, uint64_t blk) {
            const uint32_t r0 = static_cast<uint32_t>(blk * bs);
            const uint32_t r1 = std::min<uint32_t>(n, r0 + static_cast<uint32_t>(bs));
            for (uint32_t i = r0; i < r1; ++i) {
              uint32_t m = 0;
              for (uint32_t t = 0; t < T; ++t) {
                const double x = ov[static_cast<size_t>(t) * n + i];
                if (!std::isnan(x)) v[m++] = x;
              }
              Stream st(mix64(seed64 ^ mix64(TAG_QSUB ^ (static_cast<uint64_t>(i) + 1))));
              for (uint32_t k = 0; k < minoob; ++k) {
                const uint32_t j = k + st.bounded(m - k);
                std::swap(v[k], v[j]);
                mp[i + static_cast<size_t>(n) * k] = v[k];
              }
            }
          },
          4.0 * static_cast<double>(n) * T))
    q_stop_intr();
  res[0] = qvalue;
  res[1] = om;
  res[2] = cpp11::as_sexp(static_cast<int>(minoob));
  res.names() = {"qvalue", "oob", "minoob"};
  return res;
}

// SPEC 24.2: R's type-7 quantiles (na.rm = TRUE) of each row of the n x k matrix v; a row
// without a value is NA.  Rows are independent (threaded over row blocks).
[[cpp11::register]]
SEXP cpp_quantile_type7(SEXP v, SEXP quantiles, int num_threads) {
  const size_t n = static_cast<size_t>(Rf_nrows(v)), k = static_cast<size_t>(Rf_ncols(v));
  const double* vp = REAL(v);
  const double* qp = REAL(quantiles);
  const size_t Q = static_cast<size_t>(Rf_xlength(quantiles));
  cpp11::sexp out(Rf_allocMatrix(REALSXP, static_cast<int>(n), static_cast<int>(Q)));
  double* op = REAL(out);
  std::atomic<bool> stop{false};
  const size_t bs = 256;
  if (parallel_items(
          (n + bs - 1) / bs, q_threads(num_threads), stop, q_interrupt_pending,
          [&](int) { return std::vector<double>(k); },
          [&](std::vector<double>& x, uint64_t blk) {
            const size_t r0 = blk * bs, r1 = std::min(n, r0 + bs);
            for (size_t i = r0; i < r1; ++i) {
              size_t m = 0;
              for (size_t t = 0; t < k; ++t) {
                const double a = vp[i + n * t];
                if (!std::isnan(a)) x[m++] = a;
              }
              if (m == 0) {
                for (size_t q = 0; q < Q; ++q) op[i + n * q] = NA_REAL;
                continue;
              }
              std::sort(x.begin(), x.begin() + static_cast<std::ptrdiff_t>(m));
              for (size_t q = 0; q < Q; ++q) op[i + n * q] = type7(x.data(), m, qp[q]);
            }
          },
          8.0 * static_cast<double>(n) * static_cast<double>(k)))
    q_stop_intr();
  return out;
}
