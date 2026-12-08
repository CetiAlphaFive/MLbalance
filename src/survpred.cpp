// SPEC 26: survival forests, the R glue.
//   - cpp_surv_train: ranger's survival forest (mode 0) or grf's survival_forest trees
//     (mode 1); the export, ranger's OOB CHF and C-index, importance.
//   - cpp_surv_predict: ranger's ensemble CHF (new data, or OOB from given words).
//   - cpp_surv_grf_predict: grf's Kaplan-Meier / Nelson-Aalen curves from the SPEC 19.4
//     forest weights.
//   - cpp_harrell_c: ranger's Harrell's C (twice the concordance, permissible pairs).
#include "fpcontract.h"  // first: see the header
#include <cpp11.hpp>

#include <algorithm>
#include <atomic>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <memory>
#include <numeric>
#include <vector>

#include "codes.h"
#include "descent.h"
#include "forest.h"
#include "grow.h"
#include "leaves.h"
#include "parallel.h"
#include "rng.h"
#include "surv.h"

using namespace frf;

namespace {

cpp11::writable::list sv_list(std::vector<SEXP> values, std::vector<const char*> names) {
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
uint64_t sv_seed(SEXP seed) {
  if (TYPEOF(seed) == STRSXP) return std::strtoull(CHAR(STRING_ELT(seed, 0)) + 2, nullptr, 16);
  return static_cast<uint64_t>(static_cast<int64_t>(REAL(seed)[0]));
}
void sv_check_interrupt(void*) { R_CheckUserInterrupt(); }
bool sv_interrupt() { return R_ToplevelExec(sv_check_interrupt, nullptr) == FALSE; }
[[noreturn]] void sv_stop_intr() { cpp11::stop("frf: interrupted by the user"); }
int sv_threads(int t) { return t < 1 ? 1 : t; }
uint64_t sv_bitset_words() {
  SEXP o = Rf_GetOption1(Rf_install("frf.max.bitset.bytes"));
  if (Rf_isNull(o)) return uint64_t{1} << 29;
  if (!Rf_isNumeric(o) || Rf_xlength(o) != 1 || ISNAN(Rf_asReal(o)) || Rf_asReal(o) < 0)
    cpp11::stop("frf: getOption(\"frf.max.bitset.bytes\") must be one number >= 0");
  const double w = std::floor(Rf_asReal(o) / 4);
  return w >= static_cast<double>(INT_MAX) ? static_cast<uint64_t>(INT_MAX) : static_cast<uint64_t>(w);
}
SEXP sv_elt(SEXP list, const char* name) {
  SEXP nm = Rf_getAttrib(list, R_NamesSymbol);
  if (Rf_isNull(nm)) return R_NilValue;
  for (R_xlen_t i = 0; i < Rf_xlength(list); ++i)
    if (std::strcmp(CHAR(STRING_ELT(nm, i)), name) == 0) return VECTOR_ELT(list, i);
  return R_NilValue;
}
bool sv_clusters(SEXP cl, size_t n, uint32_t spc, ClusterInfo& ci) {
  if (Rf_isNull(cl)) return false;
  if (TYPEOF(cl) != INTSXP || static_cast<size_t>(Rf_xlength(cl)) != n)
    cpp11::stop("frf: bad clusters");
  const int* c = INTEGER(cl);
  uint32_t C = 0;
  for (size_t i = 0; i < n; ++i) {
    if (c[i] < 0) cpp11::stop("frf: bad clusters");
    C = std::max(C, static_cast<uint32_t>(c[i]) + 1);
  }
  ci.C = C;
  ci.spc = spc;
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
ForestView sv_forest_view(SEXP forest, int T) {
  ForestView F;
  F.T = static_cast<uint32_t>(T);
  SEXP off = sv_elt(forest, "tree_offsets");
  if (TYPEOF(off) != INTSXP || Rf_xlength(off) < static_cast<R_xlen_t>(T) + 1)
    cpp11::stop("frf: invalid forest");
  F.offsets = INTEGER(off);
  F.left = INTEGER(sv_elt(forest, "left"));
  F.var = INTEGER(sv_elt(forest, "var"));
  F.value = REAL(sv_elt(forest, "value"));
  SEXP fl = sv_elt(forest, "flags");
  if (TYPEOF(fl) != INTSXP || Rf_xlength(fl) != static_cast<R_xlen_t>(F.offsets[T]))
    cpp11::stop("frf: invalid forest (no flags)");
  F.flags = INTEGER(fl);
  SEXP b = sv_elt(forest, "bits"), bo = sv_elt(forest, "bit_offsets");
  if (TYPEOF(b) == INTSXP && Rf_xlength(b) > 0 && TYPEOF(bo) == INTSXP &&
      Rf_xlength(bo) == static_cast<R_xlen_t>(T) + 1) {
    F.fbits = reinterpret_cast<const uint32_t*>(INTEGER(b));
    F.fboff = INTEGER(bo);
  }
  return F;
}
SampleSpec sv_sample_spec(SEXP spec, ClusterInfo& ci) {
  SampleSpec s;
  s.n = static_cast<uint32_t>(Rf_asInteger(sv_elt(spec, "n")));
  s.grf = Rf_asLogical(sv_elt(spec, "grf")) == TRUE;
  s.replace = Rf_asLogical(sv_elt(spec, "replace")) == TRUE;
  s.n_sample = static_cast<uint32_t>(Rf_asInteger(sv_elt(spec, "n_sample")));
  s.honesty = Rf_asLogical(sv_elt(spec, "honesty")) == TRUE;
  s.honesty_fraction = Rf_asReal(sv_elt(spec, "honesty_fraction"));
  s.G = static_cast<uint32_t>(std::max(1, Rf_asInteger(sv_elt(spec, "G"))));
  if (sv_clusters(sv_elt(spec, "clusters"), s.n,
                  static_cast<uint32_t>(Rf_asInteger(sv_elt(spec, "spc"))), ci))
    s.cl = &ci;
  return s;
}
std::vector<TreeOrigin> sv_origins(SEXP origin, int T) {
  SEXP seeds = sv_elt(origin, "seeds");
  SEXP to = sv_elt(origin, "tree_origin"), ti = sv_elt(origin, "tree_index");
  if (Rf_xlength(to) != T || Rf_xlength(ti) != T) cpp11::stop("frf: bad tree origins");
  std::vector<uint64_t> s(static_cast<size_t>(Rf_xlength(seeds)));
  for (size_t k = 0; k < s.size(); ++k) s[k] = sv_seed(VECTOR_ELT(seeds, static_cast<R_xlen_t>(k)));
  std::vector<TreeOrigin> o(static_cast<size_t>(T));
  for (int t = 0; t < T; ++t) {
    const int a = INTEGER(to)[t];
    if (a < 0 || static_cast<size_t>(a) >= s.size()) cpp11::stop("frf: bad tree origins");
    o[static_cast<size_t>(t)].seed64 = s[static_cast<size_t>(a)];
    o[static_cast<size_t>(t)].index = static_cast<uint32_t>(INTEGER(ti)[t]);
  }
  return o;
}

// The ranger survival forest: ForestView plus the jumps (SPEC 26.5).
struct SurvForest {
  ForestView F;
  const int* clen = nullptr;
  const int* ctime = nullptr;
  const double* chaz = nullptr;
  std::vector<size_t> nstart;  // per global node: the global index of its first jump
};
void sf_init(SurvForest& S, const int* coff) {
  const size_t total = S.F.total_nodes();
  S.nstart.resize(total);
  for (uint32_t t = 0; t < S.F.T; ++t) {
    size_t s = static_cast<size_t>(coff[t]);
    for (size_t g = S.F.base(t); g < S.F.base(t + 1); ++g) {
      S.nstart[g] = s;
      s += static_cast<size_t>(S.clen[g]);
    }
  }
}
SurvForest sv_surv_forest(SEXP forest, int T) {
  SurvForest S;
  S.F = sv_forest_view(forest, T);
  SEXP cl = sv_elt(forest, "chf_len"), ct = sv_elt(forest, "chf_time"),
       ch = sv_elt(forest, "chf_haz"), co = sv_elt(forest, "chf_offsets");
  if (TYPEOF(cl) != INTSXP || TYPEOF(ct) != INTSXP || TYPEOF(ch) != REALSXP ||
      TYPEOF(co) != INTSXP || Rf_xlength(cl) != static_cast<R_xlen_t>(S.F.total_nodes()) ||
      Rf_xlength(co) < static_cast<R_xlen_t>(T) + 1 || Rf_xlength(ct) != Rf_xlength(ch))
    cpp11::stop("frf: invalid survival forest");
  S.clen = INTEGER(cl);
  S.ctime = INTEGER(ct);
  S.chaz = REAL(ch);
  sf_init(S, INTEGER(co));
  return S;
}

// SPEC 26.6: the ensemble CHF of the nq rows of xq (column-major, ld nq), D times.
// use(t, i): tree t is used for row i (all trees, or out of bag).  all: per-tree curves,
// out is nq x D x T; else nq x D and k[i] the trees used.  Returns true when interrupted.
template <class Use>
bool surv_chf(const SurvForest& S, const double* xq, size_t nq, bool has_na, uint32_t D,
              bool all, int threads, Use&& use, double* out, int* kout) {
  const ForestView& F = S.F;
  const uint32_t T = F.T;
  if (nq == 0 || T == 0) return false;
  const size_t parts = static_cast<size_t>(std::max(threads, 1)) * 2;
  size_t bs = ((nq + parts - 1) / parts + 63) / 64 * 64;
  bs = std::min<size_t>(std::max<size_t>(bs, 64), 4096);
  bs = std::min<size_t>(bs, std::max<size_t>(64, (size_t{1} << 20) / std::max<uint32_t>(T, 1) / 64 * 64));
  struct Scratch {
    std::vector<uint32_t> leaf, rows;
    std::vector<double> acc;
  };
  std::atomic<bool> stop{false};
  const double NA = NA_REAL;
  const double work = leaves_work_ns(nq, T, F.total_nodes() / T + 1) +
                      static_cast<double>(nq) * D * (all ? T : 1);
  return parallel_items(
      (nq + bs - 1) / bs, threads, stop, sv_interrupt,
      [&](int) {
        Scratch sc;
        sc.leaf.resize(bs * T);
        sc.rows.resize(bs);
        sc.acc.resize(D);
        return sc;
      },
      [&](Scratch& sc, uint64_t blk) {
        const size_t r0 = blk * bs, r1 = std::min(nq, r0 + bs), m = r1 - r0;
        uint32_t* lc = sc.leaf.data();
        std::fill(lc, lc + m * T, kNoValue32);
        for (uint32_t t = 0; t < T; ++t) {
          size_t mo = 0;
          for (size_t i = r0; i < r1; ++i)
            if (use(t, i)) sc.rows[mo++] = static_cast<uint32_t>(i);
          auto row_at = [&sc](size_t q) { return static_cast<size_t>(sc.rows[q]); };
          auto emit = [&](size_t i, uint32_t k) { lc[(i - r0) * T + t] = k; };
          descend_tree(F, t, xq, nq, mo, has_na, row_at, emit);
        }
        double* acc = sc.acc.data();
        for (size_t q = 0; q < m; ++q) {
          const size_t i = r0 + q;
          const uint32_t* lq = lc + q * T;
          if (all) {
            for (uint32_t t = 0; t < T; ++t) {
              double* o = out + i + nq * static_cast<size_t>(D) * t;
              const uint32_t node = lq[t];
              const size_t g = F.base(t) + node;
              if (node == kNoValue32 || F.empty_leaf(g)) {
                for (uint32_t d = 0; d < D; ++d) o[nq * d] = NA;
                continue;
              }
              size_t j = S.nstart[g];
              const size_t je = j + static_cast<size_t>(S.clen[g]);
              double c = 0.0;
              for (uint32_t d = 0; d < D; ++d) {
                while (j < je && static_cast<uint32_t>(S.ctime[j]) == d) c += S.chaz[j++];
                o[nq * d] = c;
              }
            }
            continue;
          }
          std::fill(acc, acc + D, 0.0);
          int k = 0;
          for (uint32_t t = 0; t < T; ++t) {
            const uint32_t node = lq[t];
            if (node == kNoValue32) continue;
            const size_t g = F.base(t) + node;
            if (F.empty_leaf(g)) continue;
            ++k;
            const size_t j0 = S.nstart[g], j1 = j0 + static_cast<size_t>(S.clen[g]);
            for (size_t j = j0; j < j1; ++j) acc[S.ctime[j]] += S.chaz[j];
          }
          kout[i] = k;
          double run = 0.0;
          for (uint32_t d = 0; d < D; ++d) {
            run += acc[d];
            out[i + nq * d] = k > 0 ? run / static_cast<double>(k) : NA;
          }
        }
      },
      work);
}

// Harrell's C of the rows with k > 0: risk = sum over t of chf (t ascending).
void chf_cindex(const double* chf, const int* k, size_t n, uint32_t D, const double* time,
                const int* status, int64_t& c2, int64_t& P) {
  std::vector<double> tm, rk;
  std::vector<int> st;
  for (size_t i = 0; i < n; ++i) {
    if (k[i] <= 0) continue;
    double s = 0.0;
    for (uint32_t d = 0; d < D; ++d) s += chf[i + n * d];
    tm.push_back(time[i]);
    st.push_back(status[i]);
    rk.push_back(s);
  }
  CIndexScratch cs;
  harrell_c(tm.data(), st.data(), rk.data(), tm.size(), cs, c2, P);
}

// Tree t's d_tj (SPEC 26.7) into d[0..p); returns n_t (0: no permissible pair).
template <int kMode>
uint32_t surv_perm_tree(const PackedView& tv, const Tree& tr, const double* x, size_t n, size_t p,
                        const double* time, const int* status, uint64_t tk, double* d) {
  std::vector<uint32_t> O;
  std::vector<double> base;
  for (size_t wd = 0; wd < tr.oob_bits.size(); ++wd) {
    uint64_t bits = tr.oob_bits[wd];
    while (bits) {
      const uint32_t i = static_cast<uint32_t>(wd * 64 + __builtin_ctzll(bits));
      bits &= bits - 1;
      uint32_t k = 0;
      for (uint32_t left = tv.left(k); left != 0; left = tv.left(k))
        k = left + go_right<kMode>(tv, k, x[tv.var(k) * n + i]);
      const double v = tv.value(k);
      if (v != v) continue;  // empty honest leaf: no prediction
      O.push_back(i);
      base.push_back(v);
    }
  }
  const uint32_t nt = static_cast<uint32_t>(O.size());
  std::vector<double> tm(nt), rk(nt);
  std::vector<int> st(nt);
  for (uint32_t a = 0; a < nt; ++a) {
    tm[a] = time[O[a]];
    st[a] = status[O[a]];
  }
  CIndexScratch cs;
  int64_t c2 = 0, P = 0;
  harrell_c(tm.data(), st.data(), base.data(), nt, cs, c2, P);
  if (P == 0) {
    for (size_t j = 0; j < p; ++j) d[j] = std::numeric_limits<double>::quiet_NaN();
    return 0;
  }
  const double C0 = 0.5 * static_cast<double>(c2) / static_cast<double>(P);
  std::vector<uint8_t> used(p, 0);
  for (const Node& nd : tr.nodes)
    if (nd.left != 0) used[nd.var_flags & kVarMask] = 1;
  std::vector<uint32_t> pi(nt);
  for (size_t j = 0; j < p; ++j) {
    if (!used[j]) {
      d[j] = 0.0;
      continue;
    }
    std::iota(pi.begin(), pi.end(), 0u);
    Stream sm(perm_key(tk, j));
    for (uint32_t a = nt - 1; a > 0 && nt > 1; --a) {
      const uint32_t b = sm.bounded(a + 1);
      std::swap(pi[a], pi[b]);
    }
    const double* xj = x + j * n;
    for (uint32_t a = 0; a < nt; ++a) {
      const size_t i = O[a];
      const double xp = xj[O[pi[a]]];
      uint32_t k = 0;
      for (uint32_t left = tv.left(k); left != 0; left = tv.left(k)) {
        const uint32_t v = tv.var(k);
        k = left + go_right<kMode>(tv, k, v == j ? xp : x[v * n + i]);
      }
      const double nv = tv.value(k);
      rk[a] = nv != nv ? base[a] : nv;  // landed in an empty leaf: unchanged (SPEC 12 / 13)
    }
    int64_t c2p = 0, Pp = 0;
    harrell_c(tm.data(), st.data(), rk.data(), nt, cs, c2p, Pp);
    d[j] = C0 - 0.5 * static_cast<double>(c2p) / static_cast<double>(Pp);
  }
  return nt;
}

bool nodes_factor(const Tree& tr) {
  for (const Node& nd : tr.nodes)
    if (nd.left != 0 && (nd.var_flags & kFactorBit)) return true;
  return false;
}

}  // namespace

// SPEC 26: train a survival forest.  mode 0 (ranger): tix = a_i (0..D), rule kSvLogrank /
// kSvC / kSvCIgnoreTies / kSvExtra; bootstrap sampling, OOB CHF and error, importance.
// mode 1 (grf): tix = Y.relabeled (0..D), rule kSvGrf / kSvGrfFast; grf's sampler (n_sample
// units, clusters), no OOB here (survival_frf predicts through the forest weights).
[[cpp11::register]]
cpp11::list cpp_surv_train(SEXP x, SEXP tix, SEXP status, SEXP time, int D, int mode, int rule,
                           int mtry, double min_node_size, double min_bucket, int max_depth,
                           bool replace, int n_sample, int num_trees, SEXP seed,
                           bool keep_inbag, bool oob, int max_bins, int num_threads, SEXP fac_k,
                           int importance, bool honesty, double honesty_fraction,
                           bool honesty_prune, bool poisson_mtry, int num_random_splits,
                           bool write_forest, double alpha, SEXP clusters, int spc, SEXP opts) {
  const size_t n = static_cast<size_t>(Rf_nrows(x)), p = static_cast<size_t>(Rf_ncols(x));
  const int threads = sv_threads(num_threads);
  if (static_cast<size_t>(Rf_xlength(tix)) != n || static_cast<size_t>(Rf_xlength(status)) != n ||
      static_cast<size_t>(Rf_xlength(time)) != n || D < 1)
    cpp11::stop("frf: bad survival data");
  CodeMatrix cm;
  if (!build_codes(REAL(x), n, p, static_cast<uint32_t>(max_bins), threads, sv_interrupt, cm,
                   Rf_xlength(fac_k) ? INTEGER(fac_k) : nullptr))
    sv_stop_intr();
  std::vector<double> ystat(n);
  const int* stp = INTEGER(status);
  for (size_t i = 0; i < n; ++i) ystat[i] = stp[i] == 1 ? 1.0 : 0.0;
  SurvSpec S;
  S.mode = mode;
  S.rule = rule;
  S.D = static_cast<uint32_t>(D);
  S.tix = INTEGER(tix);
  S.status = stp;
  S.time = REAL(time);
  S.alpha = alpha;
  TrainData data;
  data.codes = &cm;
  data.n = n;
  data.p = p;
  data.yreg = ystat.data();  // SPEC 13's honest_estimate reads it (the J2 event fraction)
  data.sspec = &S;
  ClusterInfo ci;
  if (sv_clusters(clusters, n, static_cast<uint32_t>(spc), ci)) data.clus = &ci;
  Params P;
  P.classification = false;
  P.K = 0;
  P.surv = true;
  P.mtry = static_cast<uint32_t>(mtry);
  P.min_node_size = static_cast<uint64_t>(min_node_size);
  P.min_bucket = static_cast<uint64_t>(min_bucket);
  P.max_depth = max_depth > 0 ? static_cast<uint32_t>(max_depth) : 0;
  P.replace = replace;
  P.n_sample = static_cast<uint32_t>(n_sample);
  P.num_trees = static_cast<uint32_t>(num_trees);
  P.seed64 = sv_seed(seed);
  P.keep_inbag = keep_inbag;
  P.debug = false;
  P.oob = mode == 0 && oob;
  P.importance = mode == 0 ? importance : 0;
  P.honesty = honesty;
  P.honesty_fraction = honesty_fraction;
  P.honesty_prune = honesty_prune;
  P.poisson_mtry = poisson_mtry;
  P.extratrees = rule == kSvExtra;
  P.num_random_splits = static_cast<uint32_t>(num_random_splits);
  P.grf_sample = mode == 1;
  P.clustered = data.clus != nullptr;
  P.ci_group = 1;
  std::vector<double> case_cum;
  std::vector<uint8_t> reg_used;
  size_t corrected_p = 0;  // SPEC 29.1
  if (!Rf_isNull(opts)) {  // SPEC 22 options (as cpp_train)
    SEXP cw = sv_elt(opts, "case_weights");
    if (!Rf_isNull(cw)) {
      if (static_cast<size_t>(Rf_xlength(cw)) != n) cpp11::stop("frf: bad case weights");
      P.case_w = REAL(cw);
      case_cum.resize(n);
      double acc = 0.0;
      for (size_t i = 0; i < n; ++i) case_cum[i] = acc += P.case_w[i];
      P.case_cum = case_cum.data();
    }
    SEXP ho = sv_elt(opts, "holdout");
    P.holdout = !Rf_isNull(ho) && LOGICAL(ho)[0] == TRUE && P.case_w != nullptr;
    SEXP ib = sv_elt(opts, "inbag");
    if (!Rf_isNull(ib)) {
      if (static_cast<size_t>(Rf_xlength(ib)) != n * static_cast<size_t>(num_trees))
        cpp11::stop("frf: bad inbag");
      P.inbag = INTEGER(ib);
    }
    SEXP ss = sv_elt(opts, "ssw");
    if (!Rf_isNull(ss)) {
      if (Rf_xlength(ss) == 0 || static_cast<size_t>(Rf_xlength(ss)) % p != 0)
        cpp11::stop("frf: bad split select weights");
      P.ssw = REAL(ss);
      P.n_ssw = static_cast<uint32_t>(static_cast<size_t>(Rf_xlength(ss)) / p);
      if (P.n_ssw != 1 && P.n_ssw != static_cast<uint32_t>(num_trees))
        cpp11::stop("frf: bad split select weights");
    }
    SEXP al = sv_elt(opts, "always");
    if (!Rf_isNull(al))
      for (R_xlen_t j = 0; j < Rf_xlength(al); ++j) P.always.push_back(static_cast<uint32_t>(INTEGER(al)[j]));
    P.vsel = P.ssw != nullptr || !P.always.empty();
    SEXP cp = sv_elt(opts, "corrected");  // SPEC 29.1: x is (x, shadows); the real p
    if (!Rf_isNull(cp)) {
      corrected_p = static_cast<size_t>(INTEGER(cp)[0]);
      if (corrected_p * 2 != p || P.importance != 1) cpp11::stop("frf: bad corrected importance");
    }
    SEXP rf = sv_elt(opts, "reg_factor");
    if (!Rf_isNull(rf)) {
      if (static_cast<size_t>(Rf_xlength(rf)) != p) cpp11::stop("frf: bad regularization factor");
      P.reg_f.assign(REAL(rf), REAL(rf) + p);
      reg_used.assign(p, 0);
      P.reg_used = reg_used.data();
      SEXP rd = sv_elt(opts, "reg_depth");
      P.reg_depth = !Rf_isNull(rd) && LOGICAL(rd)[0] == TRUE;
    }
    SEXP ma = sv_elt(opts, "ms_alpha");  // SPEC 30.6 (maxstat)
    if (!Rf_isNull(ma)) {
      P.ms_alpha = REAL(ma)[0];
      P.minprop = REAL(sv_elt(opts, "minprop"))[0];
    }
  }
  std::atomic<uint64_t> bitset_words{0};
  P.bitset_words = &bitset_words;
  P.max_bitset_words = sv_bitset_words();

  std::vector<Tree> trees(P.num_trees);
  std::vector<char> special(P.num_trees, 0);
  std::atomic<bool> stop{false};
  const double ns = P.n_sample;
  const double work = (10.0 + 6.0 * P.mtry) * P.num_trees * ns * std::log2(ns + 1.0) * 8.0;
  if (parallel_items(
          P.num_trees, P.reg_used != nullptr ? 1 : threads, stop, sv_interrupt,
          [&](int) { return std::unique_ptr<TreeBuilder>(new TreeBuilder(data, P)); },
          [&](std::unique_ptr<TreeBuilder>& b, uint64_t t) {
            b->grow_surv(static_cast<uint32_t>(t), trees[t]);
            special[t] = nodes_factor(trees[t]);
          },
          work))
    sv_stop_intr();

  // SPEC 29.1: the signed impurity sum, then shadow p + j stored as j (before any descent)
  std::vector<double> corr_acc;
  if (corrected_p > 0) {
    corr_acc.assign(corrected_p, 0.0);
    for (uint32_t t = 0; t < P.num_trees; ++t) {
      Tree& tr = trees[t];
      for (size_t k = 0; k < tr.nodes.size(); ++k) {
        if (tr.nodes[k].left == 0) continue;
        const uint32_t vf = tr.nodes[k].var_flags, v = vf & kVarMask;
        const double dk = k < tr.decrease.size() ? tr.decrease[k] : 0.0;
        if (v >= corrected_p) {
          corr_acc[v - corrected_p] -= dk;
          tr.nodes[k].var_flags = (vf & ~kVarMask) | static_cast<uint32_t>(v - corrected_p);
        } else {
          corr_acc[v] += dk;
        }
      }
    }
  }

  // ---- export (always built: the OOB CHF reads it) ----
  const bool ranger = mode == 0;
  std::vector<size_t> toff(P.num_trees + 1, 0), coff(P.num_trees + 1, 0), boff(P.num_trees + 1, 0);
  for (uint32_t t = 0; t < P.num_trees; ++t) {
    toff[t + 1] = toff[t] + trees[t].nodes.size();
    coff[t + 1] = coff[t] + trees[t].chf_time.size();
    boff[t + 1] = boff[t] + trees[t].bits.size();
  }
  const size_t total = toff[P.num_trees];
  if (total > static_cast<size_t>(INT_MAX) || coff[P.num_trees] > static_cast<size_t>(INT_MAX) ||
      boff[P.num_trees] > static_cast<size_t>(INT_MAX))
    cpp11::stop("frf: forest too large");
  cpp11::writable::integers offsets(static_cast<R_xlen_t>(P.num_trees) + 1);
  cpp11::writable::integers left(static_cast<R_xlen_t>(total)), var(static_cast<R_xlen_t>(total)),
      scode(static_cast<R_xlen_t>(total)), flags(static_cast<R_xlen_t>(total));
  cpp11::writable::doubles value(static_cast<R_xlen_t>(total));
  const size_t CT = ranger ? coff[P.num_trees] : 0;
  cpp11::writable::integers clen(static_cast<R_xlen_t>(ranger ? total : 0)),
      ctime(static_cast<R_xlen_t>(CT)), coffs(static_cast<R_xlen_t>(ranger ? P.num_trees + 1 : 0));
  cpp11::writable::doubles chaz(static_cast<R_xlen_t>(CT));
  int* op = INTEGER(offsets);
  int* lp = INTEGER(left);
  int* vp = INTEGER(var);
  int* sp = INTEGER(scode);
  int* fp = INTEGER(flags);
  double* valp = REAL(value);
  int* clp = ranger ? INTEGER(clen) : nullptr;
  int* ctp = ranger ? INTEGER(ctime) : nullptr;
  double* chp = ranger ? REAL(chaz) : nullptr;
  for (uint32_t t = 0; t <= P.num_trees; ++t) {
    op[t] = static_cast<int>(toff[t]);
    if (ranger) INTEGER(coffs)[t] = static_cast<int>(coff[t]);
  }
  cpp11::writable::integers bits(static_cast<R_xlen_t>(boff[P.num_trees]));
  cpp11::writable::integers bit_offsets(static_cast<R_xlen_t>(P.num_trees) + 1);
  int* bp = INTEGER(bits);
  int* bo = INTEGER(bit_offsets);
  for (uint32_t t = 0; t <= P.num_trees; ++t) bo[t] = static_cast<int>(boff[t]);
  for (uint32_t t = 0; t < P.num_trees; ++t) {
    const Tree& tr = trees[t];
    const size_t o = toff[t];
    for (size_t k = 0; k < tr.nodes.size(); ++k) {
      const uint32_t vf = tr.nodes[k].var_flags;
      const bool lf = tr.nodes[k].left == 0;
      lp[o + k] = static_cast<int>(tr.nodes[k].left);
      vp[o + k] = static_cast<int>(vf & kVarMask);
      fp[o + k] = lf ? (std::isnan(tr.nodes[k].value) ? 4 : 0)
                     : static_cast<int>(((vf >> 30) & 1u) | (((vf >> 31) & 1u) << 1));
      valp[o + k] = tr.nodes[k].value;
      sp[o + k] = tr.split_code[k] == kNoValue32 ? NA_INTEGER : static_cast<int>(tr.split_code[k]);
      if (ranger) clp[o + k] = static_cast<int>(tr.chf_len[k]);
    }
    if (ranger)
      for (size_t j = 0; j < tr.chf_time.size(); ++j) {
        ctp[coff[t] + j] = static_cast<int>(tr.chf_time[j]);
        chp[coff[t] + j] = tr.chf_haz[j];
      }
    if (!tr.bits.empty())
      std::memcpy(bp + boff[t], tr.bits.data(), tr.bits.size() * sizeof(uint32_t));
  }
  std::vector<SEXP> fv{offsets, left, var, value, scode, flags, bits, bit_offsets};
  std::vector<const char*> fn{"tree_offsets", "left", "var", "value", "split_code", "flags",
                              "bits", "bit_offsets"};
  if (ranger) {
    fv.insert(fv.end(), {static_cast<SEXP>(clen), static_cast<SEXP>(ctime), static_cast<SEXP>(chaz),
                          static_cast<SEXP>(coffs)});
    fn.insert(fn.end(), {"chf_len", "chf_time", "chf_haz", "chf_offsets"});
  }
  cpp11::writable::list forest = sv_list(fv, fn);

  // ---- SPEC 26.6: OOB CHF and Harrell's C ----
  SEXP chf_oob = R_NilValue, k_oob = R_NilValue;
  cpp11::sexp chf_keep, k_keep;
  double c2d = NA_REAL, Pd = NA_REAL;
  if (P.oob) {
    SurvForest SF;
    SF.F = sv_forest_view(forest, static_cast<int>(P.num_trees));
    SF.clen = clp;
    SF.ctime = ctp;
    SF.chaz = chp;
    sf_init(SF, INTEGER(coffs));
    chf_keep = Rf_allocMatrix(REALSXP, static_cast<int>(n), D);
    k_keep = Rf_allocVector(INTSXP, static_cast<R_xlen_t>(n));
    std::fill(INTEGER(k_keep), INTEGER(k_keep) + n, 0);
    auto use = [&](uint32_t t, size_t i) {
      return ((trees[t].oob_bits[i >> 6] >> (i & 63)) & 1u) != 0;
    };
    if (surv_chf(SF, REAL(x), n, cm.any_na, static_cast<uint32_t>(D), false, threads, use,
                 REAL(chf_keep), INTEGER(k_keep)))
      sv_stop_intr();
    int64_t c2 = 0, Pp = 0;
    chf_cindex(REAL(chf_keep), INTEGER(k_keep), n, static_cast<uint32_t>(D), REAL(time), stp, c2,
               Pp);
    c2d = static_cast<double>(c2);
    Pd = static_cast<double>(Pp);
    chf_oob = chf_keep;
    k_oob = k_keep;
  }

  // ---- SPEC 26.7: importance ----
  SEXP imp = R_NilValue;
  cpp11::sexp imp_keep;
  if (P.importance == 1 && corrected_p > 0) {  // SPEC 29.1
    cpp11::writable::doubles vi(static_cast<R_xlen_t>(corrected_p));
    for (size_t j = 0; j < corrected_p; ++j)
      vi[static_cast<R_xlen_t>(j)] = corr_acc[j] / P.num_trees;
    imp_keep = sv_list({vi}, {"importance"});
    imp = imp_keep;
  } else if (P.importance == 1) {
    cpp11::writable::doubles vi(static_cast<R_xlen_t>(p));
    std::vector<double> acc(p, 0.0);
    for (uint32_t t = 0; t < P.num_trees; ++t) {
      const Tree& tr = trees[t];
      for (size_t k = 0; k < tr.decrease.size() && k < tr.nodes.size(); ++k)
        if (tr.nodes[k].left != 0) acc[tr.nodes[k].var_flags & kVarMask] += tr.decrease[k];
    }
    for (size_t j = 0; j < p; ++j) vi[static_cast<R_xlen_t>(j)] = acc[j] / P.num_trees;
    imp_keep = sv_list({vi}, {"importance"});
    imp = imp_keep;
  } else if (P.importance == 2) {
    const double* xp = REAL(x);
    std::vector<double> dmat(static_cast<size_t>(P.num_trees) * p, 0.0);
    std::vector<uint32_t> ntv(P.num_trees, 0);
    if (parallel_items(
            P.num_trees, threads, stop, sv_interrupt, [](int) { return 0; },
            [&](int&, uint64_t t) {
              const Tree& tr = trees[t];
              PackedView tv{tr.nodes.data()};
              tv.bits = tr.bits.data();
              const uint64_t tk = tree_key(P.seed64, t);
              double* d = &dmat[t * p];
              if (special[t])
                ntv[t] = surv_perm_tree<2>(tv, tr, xp, n, p, REAL(time), stp, tk, d);
              else if (cm.any_na)
                ntv[t] = surv_perm_tree<1>(tv, tr, xp, n, p, REAL(time), stp, tk, d);
              else
                ntv[t] = surv_perm_tree<0>(tv, tr, xp, n, p, REAL(time), stp, tk, d);
            },
            1e300))
      sv_stop_intr();
    uint32_t tp = 0;
    for (uint32_t t = 0; t < P.num_trees; ++t) tp += ntv[t] > 0;
    cpp11::writable::doubles vi(static_cast<R_xlen_t>(p)), sd(static_cast<R_xlen_t>(p));
    for (size_t j = 0; j < p; ++j) {
      double m = NA_REAL, s2 = NA_REAL;
      if (tp > 0) {
        double sum = 0.0;
        for (uint32_t t = 0; t < P.num_trees; ++t)
          if (ntv[t] > 0) sum += dmat[t * p + j];
        m = sum / tp;
      }
      if (tp > 1) {
        double ss = 0.0;
        for (uint32_t t = 0; t < P.num_trees; ++t)
          if (ntv[t] > 0) {
            const double e = dmat[t * p + j] - m;
            ss += e * e;
          }
        s2 = std::sqrt(ss / (tp - 1));
      }
      vi[static_cast<R_xlen_t>(j)] = m;
      sd[static_cast<R_xlen_t>(j)] = s2;
    }
    imp_keep = sv_list({vi, sd, cpp11::as_sexp(static_cast<int>(tp))},
                       {"importance", "sd", "n_trees"});
    imp = imp_keep;
  }

  SEXP inbag = R_NilValue;
  cpp11::sexp inbag_keep;
  if (keep_inbag) {
    cpp11::writable::integers ib(static_cast<R_xlen_t>(n * P.num_trees));
    int* ip = INTEGER(ib);
    for (uint32_t t = 0; t < P.num_trees; ++t)
      for (size_t i = 0; i < n; ++i) ip[t * n + i] = static_cast<int>(trees[t].inbag[i]);
    ib.attr("dim") = cpp11::writable::integers({static_cast<int>(n), static_cast<int>(P.num_trees)});
    inbag_keep = ib;
    inbag = inbag_keep;
  }
  return sv_list({write_forest ? static_cast<SEXP>(forest) : R_NilValue, chf_oob, k_oob,
                  cpp11::as_sexp(c2d), cpp11::as_sexp(Pd), imp, inbag},
                 {"forest", "chf", "k", "c2", "P", "importance", "inbag"});
}

// SPEC 26.6: ranger's ensemble CHF of x.  oob_words: NULL (every tree) or SPEC 19.3's
// regenerated out-of-bag words (cpp_oob_words: ceil(n / 32) int words per tree).
// predict_all: the per-tree curves (rows x D x T).
[[cpp11::register]]
cpp11::list cpp_surv_predict(SEXP x, SEXP forest, int num_trees, int D, SEXP oob_words,
                             bool predict_all, int num_threads, bool has_na) {
  const size_t nq = static_cast<size_t>(Rf_nrows(x));
  const SurvForest SF = sv_surv_forest(forest, num_trees);
  const int threads = sv_threads(num_threads);
  const bool oob = !Rf_isNull(oob_words);
  const size_t n32 = (nq + 31) / 32;
  if (oob && (TYPEOF(oob_words) != INTSXP ||
              static_cast<size_t>(Rf_xlength(oob_words)) != n32 * static_cast<size_t>(num_trees)))
    cpp11::stop("frf: bad out-of-bag words");
  const uint32_t* ow = oob ? reinterpret_cast<const uint32_t*>(INTEGER(oob_words)) : nullptr;
  auto use = [&](uint32_t t, size_t i) {
    return !oob || ((ow[t * n32 + (i >> 5)] >> (i & 31)) & 1u) != 0;
  };
  cpp11::sexp out;
  if (predict_all) {
    out = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(nq * static_cast<size_t>(D) * num_trees));
    cpp11::writable::integers dim({static_cast<int>(nq), D, num_trees});
    Rf_setAttrib(out, R_DimSymbol, dim);
  } else {
    out = Rf_allocMatrix(REALSXP, static_cast<int>(nq), D);
  }
  cpp11::writable::integers k(static_cast<R_xlen_t>(nq));
  std::fill(INTEGER(k), INTEGER(k) + nq, 0);
  if (surv_chf(SF, REAL(x), nq, has_na, static_cast<uint32_t>(D), predict_all, threads, use,
               REAL(out), INTEGER(k)))
    sv_stop_intr();
  return sv_list({out, k}, {"chf", "k"});
}

// ranger's Harrell's C: c(c2, P) (twice the concordance, permissible pairs).  risk: a
// vector, or an m x D CHF matrix whose row sums (t ascending, SPEC 26.6) are the risks.
[[cpp11::register]]
cpp11::doubles cpp_harrell_c(SEXP time, SEXP status, SEXP risk) {
  const size_t m = static_cast<size_t>(Rf_xlength(time));
  const bool mat = Rf_isMatrix(risk);
  if (static_cast<size_t>(Rf_xlength(status)) != m ||
      (mat ? static_cast<size_t>(Rf_nrows(risk)) : static_cast<size_t>(Rf_xlength(risk))) != m)
    cpp11::stop("frf: bad C-index input");
  std::vector<double> rs;
  const double* rp = REAL(risk);
  if (mat) {
    const size_t D = static_cast<size_t>(Rf_ncols(risk));
    rs.assign(m, 0.0);
    for (size_t i = 0; i < m; ++i)
      for (size_t d = 0; d < D; ++d) rs[i] += rp[i + m * d];
    rp = rs.data();
  }
  CIndexScratch cs;
  int64_t c2 = 0, P = 0;
  harrell_c(REAL(time), INTEGER(status), rp, m, cs, c2, P);
  cpp11::writable::doubles r({static_cast<double>(c2), static_cast<double>(P)});
  return r;
}

// SPEC 26.9: grf's survival curves (Kaplan-Meier: ptype 0, Nelson-Aalen: 1) on the D
// failure times, for the nq rows of xq; oob: xq's rows are the training rows (query
// predictors may differ from xtrain, SPEC 26.10).  yrel: Y.relabeled; sw: sample weights
// or NULL.
[[cpp11::register]]
SEXP cpp_surv_grf_predict(SEXP xq, SEXP xtrain, SEXP yrel, SEXP status, SEXP sw, SEXP forest,
                          int num_trees, SEXP spec, SEXP origin, bool oob, int D, int ptype,
                          int num_threads, bool q_na, bool train_na) {
  ClusterInfo ci;
  const SampleSpec s = sv_sample_spec(spec, ci);
  const size_t n = s.n;
  if (static_cast<size_t>(Rf_nrows(xtrain)) != n || static_cast<size_t>(Rf_xlength(yrel)) != n ||
      static_cast<size_t>(Rf_xlength(status)) != n ||
      (!Rf_isNull(sw) && static_cast<size_t>(Rf_xlength(sw)) != n))
    cpp11::stop("frf: bad training data");
  const size_t nq = static_cast<size_t>(Rf_nrows(xq));
  if (oob && nq != n) cpp11::stop("frf: out-of-bag prediction needs the training rows");
  const ForestView F = sv_forest_view(forest, num_trees);
  const std::vector<TreeOrigin> orig = sv_origins(origin, num_trees);
  const int threads = sv_threads(num_threads);
  LeafSamples LS;
  const int rc = build_leaf_samples(F, s, orig, REAL(xtrain), train_na, oob, threads,
                                    sv_interrupt, LS);
  if (rc == 1) sv_stop_intr();
  if (rc == 2) cpp11::stop("frf: the forest's samples could not be regenerated");
  cpp11::sexp out(Rf_allocMatrix(REALSXP, static_cast<int>(nq), D));
  double* op = REAL(out);
  const int* yr = INTEGER(yrel);
  const int* st = INTEGER(status);
  const double* wp = Rf_isNull(sw) ? nullptr : REAL(sw);
  const size_t Dz = static_cast<size_t>(D);
  auto visit = [&](size_t row, const uint32_t* cols, const double* alpha, size_t m) {
    std::vector<double> cf(Dz + 1, 0.0), cc(Dz + 1, 0.0);
    double sum = 0.0, sum_w = 0.0;
    for (size_t a = 0; a < m; ++a) {
      const uint32_t j = cols[a];
      const double sw1 = wp ? wp[j] : 1.0;
      const double fw = alpha[a] * sw1;
      const size_t t = static_cast<size_t>(yr[j]);
      if (st[j] == 1) cf[t] += fw;
      else cc[t] += fw;
      sum += fw;
      sum_w += sw1;
    }
    if (m == 0 || std::fabs(sum_w) <= 1e-16) {
      for (size_t t = 0; t < Dz; ++t) op[row + nq * t] = NA_REAL;
      return;
    }
    sum = sum - cc[0];
    if (ptype == 1) {  // Nelson-Aalen
      double na = 0.0;
      for (size_t t = 1; t <= Dz; ++t) {
        if (sum > 0) na = na - cf[t] / sum;
        op[row + nq * (t - 1)] = std::exp(na);
        sum = sum - cf[t] - cc[t];
      }
    } else {  // Kaplan-Meier
      double km = 1.0;
      size_t t = 1;
      for (; t <= Dz; ++t) {
        if (sum > 0) {
          km = km * (1 - cf[t] / sum);
          if (km <= 0) break;
        }
        op[row + nq * (t - 1)] = km;
        sum = sum - cf[t] - cc[t];
      }
      for (; t <= Dz; ++t) op[row + nq * (t - 1)] = 0.0;
    }
  };
  if (forest_weights(F, LS, REAL(xq), nq, q_na, oob, threads, sv_interrupt, visit)) sv_stop_intr();
  return out;
}
