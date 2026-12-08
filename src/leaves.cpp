// SPEC 19: leaf ids, regenerated samples, forest weights and out-of-bag aggregation
// for merged forests.  The plain C++ parts (SampleRegen, build_leaf_samples) run in
// workers; the R entries at the bottom convert inputs and outputs on the main thread.
#include "fpcontract.h"  // first: see the header
#include <cpp11.hpp>

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

#include "aggregate.h"
#include "leaves.h"
#include "llf.h"

namespace frf {

SampleRegen::SampleRegen(const SampleSpec& s) : s_(s) {
  const uint32_t n = s.n;
  const uint32_t nu = s.cl ? s.cl->C : n;
  w_.assign(n, 0);
  est_.reserve(n);
  rows_.resize(n);
  perm_.resize(std::max(n, nu));
  u_.resize(nu);
  u2_.resize(nu);
  mark_.assign(nu, 0);
  udrawn_.assign(nu, 0);
}

// SPEC 13 / 16.2 on units (sample_grf): Fisher-Yates of u_[0, k), high index down, on
// the honest stream; the first s units are J1.  J1 -> u_[0, j1_), J2 -> u2_[0, j2_), both
// increasing.
void SampleRegen::honest_units(uint64_t tk, uint32_t k) {
  uint32_t* perm = perm_.data();
  std::copy(u_.begin(), u_.begin() + k, perm);
  Stream st(honest_key(tk));
  for (uint32_t a = k; a-- > 1;) {
    const uint32_t b = st.bounded(a + 1);
    std::swap(perm[a], perm[b]);
  }
  uint32_t s = static_cast<uint32_t>(std::ceil(s_.honesty_fraction * static_cast<double>(k)));
  s = std::max<uint32_t>(1, std::min(s, k));
  for (uint32_t q = 0; q < s; ++q) mark_[perm[q]] = 1;
  uint32_t j1 = 0, j2 = 0;
  for (uint32_t q = 0; q < k; ++q) {
    const uint32_t x = u_[q];
    if (mark_[x]) {
      u_[j1++] = x;
      mark_[x] = 0;
    } else {
      u2_[j2++] = x;
    }
  }
  j1_ = j1;
  j2_ = j2;
}

void SampleRegen::draw(const TreeOrigin& o) {
  const uint32_t n = s_.n;
  const uint64_t tk = tree_key(o.seed64, o.index);
  std::fill(w_.begin(), w_.end(), 0u);
  est_.clear();
  if (!s_.grf) {
    // SPEC 3 (TreeBuilder::bootstrap): the draws on the bootstrap stream (SPEC 22.3:
    // or the manual in-bag counts, or the case-weighted draw)
    Stream s(boot_key(tk));
    if (s_.inbag != nullptr) {
      if (o.index >= s_.n_inbag) throw std::runtime_error("frf: bad tree origins");
      const int* col = s_.inbag + static_cast<size_t>(o.index) * n;
      for (uint32_t i = 0; i < n; ++i) w_[i] = static_cast<uint32_t>(col[i]);
    } else if (s_.cls != nullptr) {  // SPEC 31.1
      clsw_draw(s_.cls, n, static_cast<uint32_t>(s_.cls_ns.size()), s_.cls_ns.data(),
                s_.replace, tk, w_.data(), coff_, crows_);
    } else if (s_.case_w != nullptr) {
      casew_draw(s_.case_w, s_.case_cum.data(), n, s_.n_sample, s_.replace, s_.last_pos, tk,
                 w_.data(), keys_);
    } else if (s_.replace) {
      for (uint32_t k = 0; k < s_.n_sample; ++k) ++w_[s.bounded(n)];
    } else {
      std::iota(perm_.begin(), perm_.begin() + n, 0u);
      for (uint32_t k = 0; k < s_.n_sample; ++k) {
        const uint32_t j = k + s.bounded(n - k);
        std::swap(perm_[k], perm_[j]);
        w_[perm_[k]] = 1;
      }
    }
    uint32_t d = 0;
    for (uint32_t i = 0; i < n; ++i)
      if (w_[i] > 0) rows_[d++] = i;
    if (s_.honesty) {
      // SPEC 13 (TreeBuilder::honest_split) on the distinct in-bag rows as units
      std::copy(rows_.begin(), rows_.begin() + d, u_.begin());
      honest_units(tk, d);
      // J2 empty (s = d): the single leaf is estimated from J1 (SPEC 13)
      if (j2_ == 0)
        est_.assign(u_.begin(), u_.begin() + j1_);
      else
        est_.assign(u2_.begin(), u2_.begin() + j2_);
    } else {
      est_.assign(rows_.begin(), rows_.begin() + d);
    }
    return;
  }
  // SPEC 14.3 / 16.2 (TreeBuilder::sample_grf): units, then the honest split on units,
  // then each set expanded to rows (clusters: at most spc rows per cluster).
  if (!cs_ || cs_seed_ != o.seed64) {
    cs_.reset(new CausalSampler(o.seed64, n, s_.n_sample, s_.G, s_.cl));
    cs_seed_ = o.seed64;
  }
  for (uint32_t c : drawn_units_) udrawn_[c] = 0;
  const uint32_t k = cs_->units(o.index, u_.data());
  drawn_units_.assign(u_.begin(), u_.begin() + k);
  for (uint32_t c : drawn_units_) udrawn_[c] = 1;
  uint32_t m;
  if (s_.honesty) {
    honest_units(tk, k);
    m = cs_->expand(o.index, u_.data(), j1_, rows_.data());
    est_.resize(n);
    const uint32_t ne = cs_->expand(o.index, u2_.data(), j2_, est_.data());
    est_.resize(ne);
    for (uint32_t q = 0; q < ne; ++q) w_[est_[q]] = 1;
    if (ne == 0) est_.assign(rows_.begin(), rows_.begin() + m);
  } else {
    m = cs_->expand(o.index, u_.data(), k, rows_.data());
    est_.assign(rows_.begin(), rows_.begin() + m);
  }
  for (uint32_t q = 0; q < m; ++q) w_[rows_[q]] = 1;
}

bool regen_oob_words(const SampleSpec& s, const std::vector<TreeOrigin>& orig, int threads,
                     PollFn poll, std::vector<uint64_t>& words) {
  const size_t T = orig.size();
  const size_t nw = (static_cast<size_t>(s.n) + 63) / 64;
  words.assign(T * nw, 0);
  std::atomic<bool> stop{false};
  return parallel_items(
      T, threads, stop, poll, [&](int) { return SampleRegen(s); },
      [&](SampleRegen& r, uint64_t t) {
        r.draw(orig[t]);
        uint64_t* wb = &words[t * nw];
        for (uint32_t i = 0; i < s.n; ++i)
          if (r.oob(i)) wb[i >> 6] |= uint64_t{1} << (i & 63);
      },
      3.0 * static_cast<double>(s.n) * static_cast<double>(T));
}

int build_leaf_samples(const ForestView& F, const SampleSpec& s,
                       const std::vector<TreeOrigin>& orig, const double* xtrain,
                       bool train_na, bool want_oob, int threads, PollFn poll,
                       LeafSamples& out) {
  const uint32_t T = F.T;
  const size_t n = s.n;
  out.n_train = n;
  out.tree.assign(T, LeafSamples::PerTree());
  out.words = (n + 63) / 64;
  out.oob.assign(want_oob ? T * out.words : 0, 0);
  std::atomic<bool> bad{false};
  struct Scratch {
    SampleRegen r;
    std::vector<uint32_t> node_of;
  };
  std::atomic<bool> stop{false};
  const bool intr = parallel_items(
      T, threads, stop, poll,
      [&](int) { return Scratch{SampleRegen(s), std::vector<uint32_t>(n, 0)}; },
      [&](Scratch& sc, uint64_t t) {
        sc.r.draw(orig[t]);
        const std::vector<uint32_t>& est = sc.r.est();
        const std::vector<uint32_t>& w = sc.r.weight();
        const size_t me = est.size();
        auto row_at = [&est](size_t q) { return static_cast<size_t>(est[q]); };
        uint32_t* nodeof = sc.node_of.data();
        descend_tree(F, static_cast<uint32_t>(t), xtrain, n, me, train_na, row_at,
                     [nodeof](size_t i, uint32_t k) { nodeof[i] = k; });
        LeafSamples::PerTree& pt = out.tree[t];
        const uint32_t nn = F.n_nodes(static_cast<uint32_t>(t));
        pt.start.assign(static_cast<size_t>(nn) + 1, 0);
        pt.sum.assign(nn, 0.0);
        for (size_t q = 0; q < me; ++q) ++pt.start[nodeof[est[q]] + 1];
        for (uint32_t k = 0; k < nn; ++k) pt.start[k + 1] += pt.start[k];
        pt.row.resize(me);
        pt.cnt.resize(me);
        std::vector<uint32_t> cur(pt.start.begin(), pt.start.end() - 1);
        std::vector<uint64_t> tot(nn, 0);
        for (size_t q = 0; q < me; ++q) {  // stable: rows stay increasing within a leaf
          const uint32_t r = est[q];
          const uint32_t k = nodeof[r];
          pt.row[cur[k]] = r;
          pt.cnt[cur[k]] = w[r];
          ++cur[k];
          tot[k] += w[r];
        }
        // SPEC 19.3's check: a leaf has estimation rows iff it is not flagged empty
        const size_t b = F.base(static_cast<uint32_t>(t));
        for (uint32_t k = 0; k < nn; ++k) {
          pt.sum[k] = static_cast<double>(tot[k]);
          const bool leaf = F.left[b + k] == 0;
          const bool has = pt.start[k + 1] > pt.start[k];
          if ((leaf && has == F.empty_leaf(b + k)) || (!leaf && has)) bad.store(true);
        }
        if (want_oob) {
          uint64_t* wb = &out.oob[t * out.words];
          for (size_t i = 0; i < n; ++i)
            if (sc.r.oob(i)) wb[i >> 6] |= uint64_t{1} << (i & 63);
        }
      },
      leaves_work_ns(n, T, F.total_nodes() / std::max<uint32_t>(T, 1) + 1) + 3.0 * n * T);
  if (intr) return 1;
  return bad.load() ? 2 : 0;
}

}  // namespace frf

using namespace frf;

namespace {

void check_interrupt_fn2(void*) { R_CheckUserInterrupt(); }
bool interrupt_pending() { return R_ToplevelExec(check_interrupt_fn2, nullptr) == FALSE; }
[[noreturn]] void stop_intr() { cpp11::stop("frf: interrupted by the user"); }
int nthreads(int t) { return t < 1 ? 1 : t; }

// SPEC 14.11: a seed is a whole number (double) or "0x" + 16 hex digits
uint64_t seed64_of(SEXP seed) {
  if (TYPEOF(seed) == STRSXP) return std::strtoull(CHAR(STRING_ELT(seed, 0)) + 2, nullptr, 16);
  return static_cast<uint64_t>(static_cast<int64_t>(REAL(seed)[0]));
}

SEXP elt(SEXP list, const char* name) {
  SEXP nm = Rf_getAttrib(list, R_NamesSymbol);
  for (R_xlen_t i = 0; i < Rf_xlength(list); ++i)
    if (std::strcmp(CHAR(STRING_ELT(nm, i)), name) == 0) return VECTOR_ELT(list, i);
  return R_NilValue;
}

ForestView forest_view(SEXP forest, int T) {
  ForestView F;
  F.T = static_cast<uint32_t>(T);
  SEXP off = elt(forest, "tree_offsets");
  if (TYPEOF(off) != INTSXP || Rf_xlength(off) < static_cast<R_xlen_t>(T) + 1)
    cpp11::stop("frf: invalid forest");
  F.offsets = INTEGER(off);
  F.left = INTEGER(elt(forest, "left"));
  F.var = INTEGER(elt(forest, "var"));
  F.value = REAL(elt(forest, "value"));
  SEXP fl = elt(forest, "flags");
  if (TYPEOF(fl) != INTSXP || Rf_xlength(fl) != static_cast<R_xlen_t>(F.offsets[T]))
    cpp11::stop("frf: invalid forest (no flags)");
  F.flags = INTEGER(fl);
  SEXP b = elt(forest, "bits"), bo = elt(forest, "bit_offsets");
  if (TYPEOF(b) == INTSXP && Rf_xlength(b) > 0 && TYPEOF(bo) == INTSXP &&
      Rf_xlength(bo) == static_cast<R_xlen_t>(T) + 1) {
    F.fbits = reinterpret_cast<const uint32_t*>(INTEGER(b));
    F.fboff = INTEGER(bo);
  }
  return F;
}

// spec = list(n, grf, replace, n_sample, honesty, honesty_fraction, G, clusters, spc)
SampleSpec sample_spec(SEXP spec, ClusterInfo& ci) {
  SampleSpec s;
  s.n = static_cast<uint32_t>(Rf_asInteger(elt(spec, "n")));
  s.grf = Rf_asLogical(elt(spec, "grf")) == TRUE;
  s.replace = Rf_asLogical(elt(spec, "replace")) == TRUE;
  s.n_sample = static_cast<uint32_t>(Rf_asInteger(elt(spec, "n_sample")));
  s.honesty = Rf_asLogical(elt(spec, "honesty")) == TRUE;
  s.honesty_fraction = Rf_asReal(elt(spec, "honesty_fraction"));
  s.G = static_cast<uint32_t>(std::max(1, Rf_asInteger(elt(spec, "G"))));
  SEXP cl = elt(spec, "clusters");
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
    ci.spc = static_cast<uint32_t>(Rf_asInteger(elt(spec, "spc")));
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
  // SPEC 22.3
  SEXP cw = elt(spec, "case_weights");
  if (!Rf_isNull(cw)) {
    if (TYPEOF(cw) != REALSXP || Rf_xlength(cw) != static_cast<R_xlen_t>(s.n) || s.n == 0)
      cpp11::stop("frf: bad case weights");
    s.case_w = REAL(cw);
    s.case_cum.resize(s.n);
    double acc = 0.0;
    for (uint32_t i = 0; i < s.n; ++i) {
      s.case_cum[i] = acc += s.case_w[i];
      if (s.case_w[i] > 0) s.last_pos = i;
    }
    s.holdout = Rf_asLogical(elt(spec, "holdout")) == TRUE;
  }
  SEXP ib = elt(spec, "inbag");
  if (!Rf_isNull(ib)) {
    if (TYPEOF(ib) != INTSXP || s.n == 0 || Rf_xlength(ib) % s.n != 0)
      cpp11::stop("frf: bad inbag");
    s.inbag = INTEGER(ib);
    s.n_inbag = static_cast<uint32_t>(Rf_xlength(ib) / s.n);
  }
  SEXP sc = elt(spec, "sample_class");  // SPEC 31.1
  if (!Rf_isNull(sc)) {
    SEXP sn = elt(spec, "class_ns");
    if (TYPEOF(sc) != INTSXP || Rf_xlength(sc) != static_cast<R_xlen_t>(s.n) ||
        TYPEOF(sn) != INTSXP || Rf_xlength(sn) < 1)
      cpp11::stop("frf: bad class-wise sample");
    const R_xlen_t K = Rf_xlength(sn);
    s.cls = INTEGER(sc);
    for (uint32_t i = 0; i < s.n; ++i)
      if (s.cls[i] < 0 || s.cls[i] >= K) cpp11::stop("frf: bad class-wise sample");
    for (R_xlen_t k = 0; k < K; ++k) {
      if (INTEGER(sn)[k] < 0) cpp11::stop("frf: bad class-wise sample");
      s.cls_ns.push_back(static_cast<uint32_t>(INTEGER(sn)[k]));
    }
  }
  if (!s.grf && s.n_sample > 0 && s.n == 0) cpp11::stop("frf: bad sample spec");
  return s;
}

// origin = list(seeds = list(seed, ...), tree_origin = int[T], tree_index = int[T])
std::vector<TreeOrigin> origins(SEXP origin, int T) {
  SEXP seeds = elt(origin, "seeds");
  SEXP to = elt(origin, "tree_origin"), ti = elt(origin, "tree_index");
  if (Rf_xlength(to) != T || Rf_xlength(ti) != T) cpp11::stop("frf: bad tree origins");
  std::vector<uint64_t> s(static_cast<size_t>(Rf_xlength(seeds)));
  for (size_t k = 0; k < s.size(); ++k) s[k] = seed64_of(VECTOR_ELT(seeds, static_cast<R_xlen_t>(k)));
  std::vector<TreeOrigin> o(static_cast<size_t>(T));
  for (int t = 0; t < T; ++t) {
    const int a = INTEGER(to)[t];
    if (a < 0 || static_cast<size_t>(a) >= s.size()) cpp11::stop("frf: bad tree origins");
    o[static_cast<size_t>(t)].seed64 = s[static_cast<size_t>(a)];
    o[static_cast<size_t>(t)].index = static_cast<uint32_t>(INTEGER(ti)[t]);
  }
  return o;
}

}  // namespace

// SPEC 19.1: n x T leaf ids (0-based canonical node ids), column-major.
[[cpp11::register]]
SEXP cpp_leaves(SEXP x, SEXP forest, int num_trees, int num_threads, bool has_na) {
  const size_t n = static_cast<size_t>(Rf_nrows(x));
  const double* xp = REAL(x);
  const ForestView F = forest_view(forest, num_trees);
  const uint32_t T = F.T;
  if (static_cast<double>(n) * T > static_cast<double>(R_XLEN_T_MAX))
    cpp11::stop("frf: too many rows x trees");
  cpp11::writable::integers out(static_cast<R_xlen_t>(n * T));
  out.attr("dim") = cpp11::writable::integers({static_cast<int>(n), static_cast<int>(T)});
  int* op = INTEGER(out);
  const int threads = nthreads(num_threads);
  const size_t parts = static_cast<size_t>(threads) * 2;
  size_t bs = ((n + parts - 1) / std::max<size_t>(parts, 1) + 63) / 64 * 64;
  bs = std::min<size_t>(std::max<size_t>(bs, 256), 65536);
  std::atomic<bool> stop{false};
  if (n > 0 && T > 0 &&
      parallel_items(
          (n + bs - 1) / bs, threads, stop, interrupt_pending, [](int) { return 0; },
          [&](int&, uint64_t blk) {
            const size_t r0 = blk * bs, r1 = std::min(n, r0 + bs);
            auto row_at = [r0](size_t q) { return r0 + q; };
            for (uint32_t t = 0; t < T; ++t) {
              int* col = op + static_cast<size_t>(t) * n;
              descend_tree(F, t, xp, n, r1 - r0, has_na, row_at,
                           [col](size_t i, uint32_t k) { col[i] = static_cast<int>(k); });
            }
          },
          leaves_work_ns(n, T, F.total_nodes() / T + 1)))
    stop_intr();
  return out;
}

// SPEC 19.4: forest weights as the parts of a CSC matrix (n_q x n_train).
[[cpp11::register]]
cpp11::list cpp_forest_weights(SEXP xq, SEXP xtrain, SEXP forest, int num_trees, SEXP spec,
                               SEXP origin, bool oob, int num_threads, bool q_na,
                               bool train_na) {
  ClusterInfo ci;
  const SampleSpec s = sample_spec(spec, ci);
  if (static_cast<size_t>(Rf_nrows(xtrain)) != s.n) cpp11::stop("frf: bad training data");
  const size_t nq = static_cast<size_t>(Rf_nrows(xq));
  const ForestView F = forest_view(forest, num_trees);
  const std::vector<TreeOrigin> orig = origins(origin, num_trees);
  const int threads = nthreads(num_threads);
  LeafSamples LS;
  const int rc = build_leaf_samples(F, s, orig, REAL(xtrain), train_na, oob, threads,
                                    interrupt_pending, LS);
  if (rc == 1) stop_intr();
  if (rc == 2) cpp11::stop("frf: the forest's samples could not be regenerated");
  std::vector<std::vector<uint32_t>> cols(nq);
  std::vector<std::vector<double>> vals(nq);
  if (forest_weights(F, LS, REAL(xq), nq, q_na, oob, threads, interrupt_pending,
                     [&](size_t i, const uint32_t* c, const double* a, size_t m) {
                       cols[i].assign(c, c + m);
                       vals[i].assign(a, a + m);
                     }))
    stop_intr();
  // CSC: column j = training row j; row indices increasing within a column
  size_t nnz = 0;
  for (size_t i = 0; i < nq; ++i) nnz += cols[i].size();
  if (nnz > static_cast<size_t>(INT_MAX)) cpp11::stop("frf: too many non-zero weights");
  cpp11::writable::integers pp(static_cast<R_xlen_t>(s.n) + 1);
  cpp11::writable::integers ii(static_cast<R_xlen_t>(nnz));
  cpp11::writable::doubles xx(static_cast<R_xlen_t>(nnz));
  int* p = INTEGER(pp);
  std::fill(p, p + s.n + 1, 0);
  for (size_t i = 0; i < nq; ++i)
    for (uint32_t j : cols[i]) ++p[j + 1];
  for (uint32_t j = 0; j < s.n; ++j) p[j + 1] += p[j];
  std::vector<int> cur(p, p + s.n);
  int* ip = INTEGER(ii);
  double* xp = REAL(xx);
  for (size_t i = 0; i < nq; ++i) {
    for (size_t a = 0; a < cols[i].size(); ++a) {
      const int pos = cur[cols[i][a]]++;
      ip[pos] = static_cast<int>(i);
      xp[pos] = vals[i][a];
    }
  }
  cpp11::writable::list res({pp, ii, xx});
  res.names() = {"p", "i", "x"};
  return res;
}

// SPEC 19.3: each tree's out-of-bag bits as 32-bit words (T x ceiling(n / 32)).
[[cpp11::register]]
SEXP cpp_oob_words(SEXP spec, SEXP origin, int num_trees, int num_threads) {
  ClusterInfo ci;
  const SampleSpec s = sample_spec(spec, ci);
  const std::vector<TreeOrigin> orig = origins(origin, num_trees);
  std::vector<uint64_t> w;
  if (regen_oob_words(s, orig, nthreads(num_threads), interrupt_pending, w)) stop_intr();
  const size_t n64 = (static_cast<size_t>(s.n) + 63) / 64, n32 = (static_cast<size_t>(s.n) + 31) / 32;
  cpp11::writable::integers out(static_cast<R_xlen_t>(n32 * static_cast<size_t>(num_trees)));
  int* op = INTEGER(out);
  for (size_t t = 0; t < static_cast<size_t>(num_trees); ++t)
    for (size_t k = 0; k < n32; ++k) {
      const uint64_t word = w[t * n64 + (k >> 1)];
      const uint32_t h = static_cast<uint32_t>((k & 1) ? (word >> 32) : (word & 0xFFFFFFFFu));
      std::memcpy(op + t * n32 + k, &h, sizeof(h));
    }
  return out;
}

// SPEC 19.3 / 19.5: one tree's sample: w_i, the estimation rows (0-based) and the OOB test.
[[cpp11::register]]
cpp11::list cpp_tree_sample(SEXP spec, SEXP seed, int index) {
  ClusterInfo ci;
  const SampleSpec s = sample_spec(spec, ci);
  SampleRegen r(s);
  TreeOrigin o;
  o.seed64 = seed64_of(seed);
  o.index = static_cast<uint32_t>(index);
  r.draw(o);
  cpp11::writable::integers w(static_cast<R_xlen_t>(s.n)), est(static_cast<R_xlen_t>(r.est().size()));
  cpp11::writable::logicals oob(static_cast<R_xlen_t>(s.n));
  for (uint32_t i = 0; i < s.n; ++i) {
    w[static_cast<R_xlen_t>(i)] = static_cast<int>(r.weight()[i]);
    oob[static_cast<R_xlen_t>(i)] = r.oob(i) ? TRUE : FALSE;
  }
  for (size_t q = 0; q < r.est().size(); ++q) est[static_cast<R_xlen_t>(q)] = static_cast<int>(r.est()[q]);
  cpp11::writable::list res({w, est, oob});
  res.names() = {"weight", "est", "oob"};
  return res;
}

// SPEC 19.9: the out-of-bag votes / means of an frf forest (classification, or regression
// without SPEC 16's ratio of averages) from given OOB words, as the fit's phase 2: per row,
// trees in order, an empty leaf (NaN) gives nothing; vote ties keyed by seed.  SPEC 19.11:
// a probability forest (forest$leaf_prob) averages the leaf proportions (SPEC 20.2).
[[cpp11::register]]
cpp11::list cpp_oob_frf(SEXP x, SEXP forest, int num_trees, bool classification, int K,
                        SEXP seed, SEXP oobw, int num_threads, bool has_na) {
  const size_t n = static_cast<size_t>(Rf_nrows(x));
  const double* xp = REAL(x);
  const ForestView F = forest_view(forest, num_trees);
  const uint32_t T = F.T, KK = classification ? static_cast<uint32_t>(K) : 0;
  const size_t n32 = (n + 31) / 32;
  if (static_cast<size_t>(Rf_xlength(oobw)) != n32 * T) cpp11::stop("frf: bad OOB words");
  const uint32_t* ow = reinterpret_cast<const uint32_t*>(INTEGER(oobw));
  const uint64_t seed64 = seed64_of(seed);
  const int threads = nthreads(num_threads);
  std::vector<int> pr_cls(classification ? n : 0);
  std::vector<double> pr_reg(classification ? 0 : n), prob(classification ? n * KK : 0);
  const double* lprob = nullptr;
  if (classification) {
    SEXP nm = Rf_getAttrib(forest, R_NamesSymbol);
    for (R_xlen_t e = 0; e < Rf_xlength(forest); ++e)
      if (std::strcmp(CHAR(STRING_ELT(nm, e)), "leaf_prob") == 0) {
        SEXP lp = VECTOR_ELT(forest, e);
        if (TYPEOF(lp) != REALSXP || static_cast<size_t>(Rf_xlength(lp)) != F.total_nodes() * KK)
          cpp11::stop("frf: bad leaf_prob");
        lprob = REAL(lp);
      }
  }
  const size_t parts = static_cast<size_t>(threads) * 2;
  size_t bs = ((n + parts - 1) / std::max<size_t>(parts, 1) + 63) / 64 * 64;
  bs = std::min<size_t>(std::max<size_t>(bs, 256), 65536);
  std::atomic<bool> stop{false};
  struct Sc {
    std::vector<uint32_t> votes, rows;
    std::vector<double> sums, psum;
  };
  if (n > 0 &&
      parallel_items(
          (n + bs - 1) / bs, threads, stop, interrupt_pending,
          [&](int) {
            Sc sc;
            sc.votes.resize(bs * std::max<uint32_t>(KK, 1));
            sc.rows.resize(bs);
            sc.sums.resize(bs);
            if (lprob) sc.psum.resize(bs * KK);
            return sc;
          },
          [&](Sc& sc, uint64_t blk) {
            const size_t r0 = blk * bs, r1 = std::min(n, r0 + bs), m = r1 - r0;
            std::fill(sc.votes.begin(), sc.votes.end(), 0u);
            std::fill(sc.sums.begin(), sc.sums.end(), 0.0);
            std::fill(sc.psum.begin(), sc.psum.end(), 0.0);
            for (uint32_t t = 0; t < T; ++t) {
              const uint32_t* wt = ow + static_cast<size_t>(t) * n32;
              size_t mo = 0;
              for (size_t i = r0; i < r1; ++i)
                if ((wt[i >> 5] >> (i & 31)) & 1u) sc.rows[mo++] = static_cast<uint32_t>(i);
              const double* val = F.value + F.base(t);
              auto row_at = [&sc](size_t q) { return static_cast<size_t>(sc.rows[q]); };
              descend_tree(F, t, xp, n, mo, has_na, row_at, [&](size_t i, uint32_t k) {
                const double v = val[k];
                if (v != v) return;
                if (classification) {
                  ++sc.votes[(i - r0) * KK + static_cast<uint32_t>(v)];
                  if (lprob) {
                    const double* lp = lprob + (F.base(t) + k) * KK;
                    double* ps = sc.psum.data() + (i - r0) * KK;
                    for (uint32_t c = 0; c < KK; ++c) ps[c] += lp[c];
                  }
                } else {
                  ++sc.votes[i - r0];
                  sc.sums[i - r0] += v;
                }
              });
            }
            for (size_t q = 0; q < m; ++q) {
              const size_t i = r0 + q;
              if (lprob) {  // SPEC 20.2: one division by the tree count, argmax of the row
                const uint32_t* vq = &sc.votes[q * KK];
                uint32_t tot = 0;
                for (uint32_t k = 0; k < KK; ++k) tot += vq[k];
                double* ps = &sc.psum[q * KK];
                if (tot == 0) {
                  pr_cls[i] = NA_INTEGER;
                  for (uint32_t k = 0; k < KK; ++k) prob[i + k * n] = NA_REAL;
                } else {
                  for (uint32_t k = 0; k < KK; ++k) {
                    ps[k] /= static_cast<double>(tot);
                    prob[i + k * n] = ps[k];
                  }
                  pr_cls[i] = static_cast<int>(vote_argmax(ps, KK, seed64, i)) + 1;
                }
              } else if (classification) {
                const uint32_t* vq = &sc.votes[q * KK];
                uint32_t tot = 0;
                for (uint32_t k = 0; k < KK; ++k) tot += vq[k];
                pr_cls[i] = tot == 0 ? NA_INTEGER
                                     : static_cast<int>(vote_argmax(vq, KK, seed64, i)) + 1;
                for (uint32_t k = 0; k < KK; ++k)
                  prob[i + k * n] =
                      tot == 0 ? NA_REAL : static_cast<double>(vq[k]) / static_cast<double>(tot);
              } else {
                pr_reg[i] = sc.votes[q] == 0 ? NA_REAL : sc.sums[q] / sc.votes[q];
              }
            }
          },
          leaves_work_ns(n, T, F.total_nodes() / std::max<uint32_t>(T, 1) + 1)))
    stop_intr();
  if (classification) {
    cpp11::writable::integers pr(static_cast<R_xlen_t>(n));
    if (n) std::memcpy(INTEGER(pr), pr_cls.data(), n * sizeof(int));
    cpp11::writable::doubles pb(static_cast<R_xlen_t>(n * KK));
    if (n * KK != 0) std::memcpy(REAL(pb), prob.data(), n * KK * sizeof(double));
    pb.attr("dim") = cpp11::writable::integers({static_cast<int>(n), static_cast<int>(KK)});
    cpp11::writable::list res({pr, pb});
    res.names() = {"oob", "prob"};
    return res;
  }
  cpp11::writable::doubles pr(static_cast<R_xlen_t>(n));
  if (n) std::memcpy(REAL(pr), pr_reg.data(), n * sizeof(double));
  cpp11::writable::list res({pr, R_NilValue});
  res.names() = {"oob", "prob"};
  return res;
}

// SPEC 25.2: local linear predictions (src/llf.cpp) of the rows of xq over the forest's
// weights; ctrain / ctest the correction variables (n x q, nq x q), y the outcome.
[[cpp11::register]]
cpp11::list cpp_ll_predict(SEXP xq, SEXP xtrain, SEXP forest, int num_trees, SEXP spec,
                           SEXP origin, bool oob, int num_threads, bool q_na, bool train_na,
                           SEXP y, SEXP ctrain, SEXP ctest, SEXP lambdas, bool weight_penalty,
                           bool variance, int ci_group, SEXP w) {
#ifdef FRF_NO_CAUSAL
  if (w != R_NilValue)  // SPEC 32.3's causal design (predict.causal_frf)
    cpp11::stop("frf: this build has no causal forests (FRF_NO_CAUSAL)");
#endif
  ClusterInfo ci;
  const SampleSpec s = sample_spec(spec, ci);
  if (static_cast<size_t>(Rf_nrows(xtrain)) != s.n) cpp11::stop("frf: bad training data");
  const size_t nq = static_cast<size_t>(Rf_nrows(xq));
  const ForestView F = forest_view(forest, num_trees);
  const std::vector<TreeOrigin> orig = origins(origin, num_trees);
  const int threads = nthreads(num_threads);
  LLInput in;
  in.q = static_cast<uint32_t>(Rf_ncols(ctrain));
  if (TYPEOF(y) != REALSXP || static_cast<size_t>(Rf_xlength(y)) != s.n ||
      TYPEOF(ctrain) != REALSXP || static_cast<size_t>(Rf_nrows(ctrain)) != s.n ||
      TYPEOF(ctest) != REALSXP || static_cast<size_t>(Rf_nrows(ctest)) != nq ||
      static_cast<uint32_t>(Rf_ncols(ctest)) != in.q || TYPEOF(lambdas) != REALSXP ||
      Rf_xlength(lambdas) < 1)
    cpp11::stop("frf: bad local linear inputs");
  in.y = REAL(y);
  in.ctrain = REAL(ctrain);
  in.ctest = REAL(ctest);
  in.lambdas.assign(REAL(lambdas), REAL(lambdas) + Rf_xlength(lambdas));
  in.weight_penalty = weight_penalty;
  in.variance = variance;
  in.G = static_cast<uint32_t>(std::max(1, ci_group));
  if (w != R_NilValue) {  // SPEC 32.3: the causal design
    if (TYPEOF(w) != REALSXP || static_cast<size_t>(Rf_xlength(w)) != s.n)
      cpp11::stop("frf: bad local linear inputs");
    in.w = REAL(w);
  }
  if (variance && (in.G < 2 || F.T % in.G != 0)) cpp11::stop("frf: bad CI groups");
  LeafSamples LS;
  const int rc = build_leaf_samples(F, s, orig, REAL(xtrain), train_na, oob, threads,
                                    interrupt_pending, LS);
  if (rc == 1) stop_intr();
  if (rc == 2) cpp11::stop("frf: the forest's samples could not be regenerated");
  const size_t L = in.lambdas.size();
  cpp11::writable::doubles pr(static_cast<R_xlen_t>(nq * L));
  pr.attr("dim") = cpp11::writable::integers({static_cast<int>(nq), static_cast<int>(L)});
  cpp11::writable::doubles vr(static_cast<R_xlen_t>(variance ? nq : 0));
  if (ll_predict(F, LS, REAL(xq), nq, q_na, oob, threads, interrupt_pending, in, REAL(pr),
                 variance ? REAL(vr) : nullptr))
    stop_intr();
  cpp11::writable::list res({pr, vr});
  res.names() = {"predictions", "variance"};
  return res;
}
