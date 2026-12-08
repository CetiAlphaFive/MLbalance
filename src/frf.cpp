// R entry points.  All R API use is confined to this file and happens on the main
// thread: inputs are turned into plain buffers before training, and results are
// converted back to R objects after all trees are grown.
#include "fpcontract.h"  // first: see the header
#include <cpp11.hpp>

#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <thread>
#include <type_traits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "aggregate.h"
#include "codes.h"
#include "descent.h"
#include "forest.h"
#include "grow.h"
#include "importance.h"
#include "parallel.h"
#include "prof.h"

using namespace frf;

namespace {

cpp11::writable::list named_list(std::vector<SEXP> values, std::vector<const char*> names) {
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

cpp11::writable::list code_tables(const CodeMatrix& cm, bool want_lo) {
  cpp11::writable::list out(static_cast<R_xlen_t>(cm.p));
  for (size_t j = 0; j < cm.p; ++j) {
    if (cm.is_factor[j]) {  // SPEC 11.7: no code edges for a factor column
      out[static_cast<R_xlen_t>(j)] = R_NilValue;
      continue;
    }
    const std::vector<double>& v = want_lo ? cm.lo[j] : cm.hi[j];
    cpp11::writable::doubles d(static_cast<R_xlen_t>(v.size()));
    if (!v.empty()) std::memcpy(REAL(d), v.data(), v.size() * sizeof(double));
    out[static_cast<R_xlen_t>(j)] = d;
  }
  return out;
}

uint64_t seed_to_u64(double seed) { return static_cast<uint64_t>(static_cast<int64_t>(seed)); }
// SPEC 14.11: a seed is a whole number (double) or "0x" + 16 hex digits, used as seed64.
uint64_t seed_of(SEXP seed) {
  if (TYPEOF(seed) == STRSXP) return std::strtoull(CHAR(STRING_ELT(seed, 0)) + 2, nullptr, 16);
  return seed_to_u64(REAL(seed)[0]);
}

// Interrupt polling for the main thread while workers run (SPEC 9b): R_ToplevelExec
// keeps R's longjmp from unwinding through our C++ frames.
void check_interrupt_fn(void*) { R_CheckUserInterrupt(); }
bool r_interrupt_pending() { return R_ToplevelExec(check_interrupt_fn, nullptr) == FALSE; }
[[noreturn]] void stop_interrupted() { cpp11::stop("frf: interrupted by the user"); }

int clamp_threads(int t) { return t < 1 ? 1 : t; }

// SPEC 11.6 memory guard: getOption("frf.max.bitset.bytes") as 4-byte words, capped at the
// stored format's limit (INT_MAX words, "forest too large" below); unset = 2 GiB (2^29 words).
uint64_t max_bitset_words() {
  const uint64_t cap = static_cast<uint64_t>(INT_MAX);
  SEXP o = Rf_GetOption1(Rf_install("frf.max.bitset.bytes"));
  if (Rf_isNull(o)) return uint64_t{1} << 29;
  if (!Rf_isNumeric(o) || Rf_xlength(o) != 1 || ISNAN(Rf_asReal(o)) || Rf_asReal(o) < 0)
    cpp11::stop("frf: getOption(\"frf.max.bitset.bytes\") must be one number >= 0");
  const double w = std::floor(Rf_asReal(o) / 4);
  return w >= static_cast<double>(cap) ? cap : static_cast<uint64_t>(w);
}

// Rough work estimates (ns on one core) for plan_workers (parallel.h): small calls run
// inline instead of paying a thread create/join per round.  Order of magnitude only;
// outputs never depend on them.
// Growth: (10 + 3 mtry) ns per sampled row per tree level (log2 n_sample): per-node work
// (payload, partition, bookkeeping) does not scale with mtry.  TUNED on arm64 (X925) from
// fits with n = 300 .. 20000, p = 5 .. 100 (measured 10-12 ns at mtry 1, 14-17 at 2,
// 20-26 at 4, 26-36 at 6, 40-45 at 10, 93-107 at 33; the old 8 mtry was 0.6x-2.5x off).
// Re-check on x86.
double grow_work_ns(const Params& P, size_t n) {
  const double ns = P.n_sample;
  return (10.0 + 3.0 * P.mtry) * P.num_trees * ns * std::log2(ns + 1.0) + 1e3 * P.num_trees + n;
}
// Descending `rows` rows through `trees` trees of about `size` nodes (or rows) each.
double descent_work_ns(size_t rows, uint32_t trees, size_t size) {
  return 1.5 * static_cast<double>(rows) * trees * std::log2(static_cast<double>(size) + 2.0);
}

// Rows per block for OOB / predict: a multiple of 64 (so OOB bit words never straddle
// blocks), about kBlocksPerThread blocks per thread, between 256 and 65536 rows.  Results
// never depend on it: every row sums or votes over trees in tree order within its
// block.  TUNED on arm64 (X925): 2 blocks per thread (was 4) loads each tree into fewer
// cores' caches (predict_100k 10T -5%, reg_20k OOB 10T -1%); the 65536 cap (was 16384)
// gives 1-thread predict fewer passes over the forest (-1%).  1 block per thread was
// equal but has no slack for a busy core.  Re-check on x86.
constexpr size_t kBlocksPerThread = 2;
size_t row_block_size(size_t n, int threads) {
  const size_t parts = static_cast<size_t>(threads) * kBlocksPerThread;
  const size_t target = (n + parts - 1) / parts;
  size_t bs = (target + 63) / 64 * 64;
  return std::min<size_t>(std::max<size_t>(bs, 256), 65536);
}

// Permutation importance debug export of one tree (SPEC 12).
struct PermDebug {
  std::vector<int32_t> src;  // n_t x p, column-major, 1-based rows
  std::vector<uint32_t> oob; // O_t (0-based; SPEC 13: without the empty-prediction rows)
};

// The SPEC 9 / 11.7 per-node export of one tree (the final tree, or SPEC 13's grown tree).
struct NodeFrame {
  cpp11::sexp nodes, mtry_vars, factor_left, counts;
};

NodeFrame node_frame(const std::vector<Node>& nds, const std::vector<uint32_t>& split_code,
                     const std::vector<uint32_t>& bits, const TreeDebug& d, const Params& P,
                     const std::vector<uint32_t>& nwords, bool est, bool causal = false) {
  const R_xlen_t nn = static_cast<R_xlen_t>(nds.size());
  const uint32_t K = P.classification ? P.K : 0;
  cpp11::writable::integers node(nn), left(nn), right(nn), depth(nn), var(nn), scode(nn),
      size(nn), n_rows(nn), n_ties(nn), w_missing(nn);
  cpp11::writable::doubles svalue(nn), decrease(nn), leaf_value(nn), decrease_pen(nn);
  cpp11::writable::logicals terminal(nn), na_right(nn), factor(nn);
  cpp11::writable::list mtry_vars(nn), factor_left(nn);
  for (R_xlen_t k = 0; k < nn; ++k) {
    const Node& nd = nds[k];
    const bool term = nd.left == 0;
    node[k] = static_cast<int>(k);
    left[k] = term ? -1 : static_cast<int>(nd.left);
    right[k] = term ? -1 : static_cast<int>(nd.left + 1);
    depth[k] = static_cast<int>(d.depth[k]);
    var[k] = term ? NA_INTEGER : static_cast<int>((nd.var_flags & kVarMask) + 1);
    scode[k] = term || split_code[k] == kNoValue32 ? NA_INTEGER : static_cast<int>(split_code[k]);
    const bool fac = !term && (nd.var_flags & kFactorBit) != 0;
    svalue[k] = term || fac ? NA_REAL : nd.value;
    size[k] = static_cast<int>(d.size[k]);
    n_rows[k] = static_cast<int>(d.n_rows[k]);
    decrease[k] = term ? NA_REAL : d.decrease[k];
    decrease_pen[k] = term ? NA_REAL : d.decrease_pen[k];  // SPEC 15.2
    n_ties[k] = term ? NA_INTEGER : static_cast<int>(d.n_ties[k]);
    terminal[k] = cpp11::r_bool(term);
    na_right[k] = term ? cpp11::r_bool(NA_LOGICAL)
                       : cpp11::r_bool((nd.var_flags & kNaRightBit) != 0);
    factor[k] = cpp11::r_bool(fac);
    if (fac) {  // the 0-based levels stored LEFT
      const uint32_t* b = bits.data() + static_cast<size_t>(nd.value);
      const uint32_t nw = nwords[nd.var_flags & kVarMask];
      std::vector<int> lv;
      for (uint32_t wi = 0; wi < nw; ++wi)
        for (uint32_t c = 0; c < 32; ++c)
          if ((b[wi] >> c) & 1u) lv.push_back(static_cast<int>(wi * 32 + c));
      cpp11::writable::integers fv(static_cast<R_xlen_t>(lv.size()));
      for (size_t q = 0; q < lv.size(); ++q) fv[static_cast<R_xlen_t>(q)] = lv[q];
      factor_left[k] = fv;
    } else {
      factor_left[k] = R_NilValue;
    }
    w_missing[k] = term ? NA_INTEGER : static_cast<int>(d.w_missing[k]);  // as size
    // SPEC 13: an empty leaf (NaN) exports NaN
    leaf_value[k] = !term ? NA_REAL : (P.classification ? nd.value + 1.0 : nd.value);
    if (d.mtry_len[k] >= 0) {
      cpp11::writable::integers mv(d.mtry_len[k]);
      for (int32_t q = 0; q < d.mtry_len[k]; ++q)
        mv[static_cast<R_xlen_t>(q)] = static_cast<int>(d.mtry_flat[d.mtry_start[k] + q] + 1);
      mtry_vars[k] = mv;
    } else {
      mtry_vars[k] = R_NilValue;
    }
  }
  NodeFrame out;
  std::vector<SEXP> vals{node, left, right, depth, var, scode, svalue, size, n_rows, decrease,
                         n_ties, terminal, leaf_value, na_right, factor, w_missing,
                         decrease_pen};
  std::vector<const char*> nms{"node", "left", "right", "depth", "var", "split_code",
                               "split_value", "size", "n_rows", "decrease", "n_ties",
                               "terminal", "leaf_value", "na_right", "factor", "w_missing",
                               "decrease_pen"};
  cpp11::writable::integers es(est ? nn : 0);
  if (est) {  // SPEC 13: est_size, the J2 weight reaching each node
    for (R_xlen_t k = 0; k < nn; ++k) es[k] = static_cast<int>(d.est_size[k]);
    vals.push_back(es);
    nms.push_back("est_size");
  }
  // SPEC 14.9: zbar, tau_P (NA at a relabelling stop), den, size_z (size_node), stop
  cpp11::writable::doubles cz(causal ? nn : 0), ct(causal ? nn : 0), cd(causal ? nn : 0),
      cs(causal ? nn : 0);
  cpp11::writable::integers cst(causal ? nn : 0);
  if (causal) {
    for (R_xlen_t k = 0; k < nn; ++k) {
      cz[k] = d.c_zbar[k];
      ct[k] = std::isnan(d.c_tau[k]) ? NA_REAL : d.c_tau[k];
      cd[k] = d.c_den[k];
      cs[k] = d.c_size[k];
      cst[k] = d.c_stop[k];
    }
    for (SEXP v : {static_cast<SEXP>(cz), static_cast<SEXP>(ct), static_cast<SEXP>(cd),
                   static_cast<SEXP>(cs), static_cast<SEXP>(cst)})
      vals.push_back(v);
    for (const char* m : {"zbar", "tau_P", "den", "size_z", "stop"}) nms.push_back(m);
  }
  // SPEC 16.8: per grown node the weight sum (causal; weighted regression) and the
  // weighted sum of y (weighted regression)
  const bool wreg = P.weighted && !causal;
  cpp11::writable::doubles wsv(causal || wreg ? nn : 0), wys(wreg ? nn : 0);
  if (causal || wreg) {
    for (R_xlen_t k = 0; k < nn; ++k) wsv[k] = d.wsum[k];
    vals.push_back(wsv);
    nms.push_back("wsum");
  }
  if (wreg) {
    for (R_xlen_t k = 0; k < nn; ++k) wys[k] = d.wysum[k];
    vals.push_back(wys);
    nms.push_back("sum");
  }
  out.nodes = named_list(vals, nms);
  out.mtry_vars = mtry_vars;
  out.factor_left = factor_left;
  out.counts = R_NilValue;
  if (P.classification) {
    cpp11::writable::integers cm(nn * static_cast<R_xlen_t>(K));
    for (R_xlen_t k = 0; k < nn; ++k)
      for (uint32_t c = 0; c < K; ++c)
        cm[k + nn * static_cast<R_xlen_t>(c)] = static_cast<int>(d.counts[k * K + c]);
    cm.attr("dim") = cpp11::writable::integers({static_cast<int>(nn), static_cast<int>(K)});
    out.counts = cm;
  }
  return out;
}

cpp11::writable::integers ints0(const std::vector<uint32_t>& r) {
  cpp11::writable::integers v(static_cast<R_xlen_t>(r.size()));
  for (size_t q = 0; q < r.size(); ++q) v[static_cast<R_xlen_t>(q)] = static_cast<int>(r[q]);
  return v;
}

cpp11::writable::integers rows_1based(const std::vector<uint32_t>& r) {
  cpp11::writable::integers v(static_cast<R_xlen_t>(r.size()));
  for (size_t q = 0; q < r.size(); ++q) v[static_cast<R_xlen_t>(q)] = static_cast<int>(r[q]) + 1;
  return v;
}

// SPEC 17.3: the extratrees candidates of each grown node (NULL: never searched), as
// lists of columns (R makes the data.frames).
SEXP et_export(const TreeDebug& d, size_t nn) {
  cpp11::writable::list out(static_cast<R_xlen_t>(nn));
  for (size_t k = 0; k < nn; ++k) {
    if (k >= d.et_len.size() || d.et_len[k] < 0) {
      out[static_cast<R_xlen_t>(k)] = R_NilValue;
      continue;
    }
    const R_xlen_t len = d.et_len[k];
    const size_t s0 = d.et_start[k];
    cpp11::writable::integers var(len);
    cpp11::writable::doubles draw(len), value(len), dec(len), pen(len);
    cpp11::writable::logicals na_left(len);
    cpp11::writable::list bits(len);
    auto na_real = [](double v) { return std::isnan(v) ? NA_REAL : v; };
    for (R_xlen_t q = 0; q < len; ++q) {
      const size_t i = s0 + static_cast<size_t>(q);
      var[q] = static_cast<int>(d.et_var[i] + 1);
      draw[q] = na_real(d.et_draw[i]);
      value[q] = na_real(d.et_value[i]);
      dec[q] = na_real(d.et_dec[i]);
      pen[q] = na_real(d.et_dec_pen[i]);
      na_left[q] = d.et_na[i] < 0 ? cpp11::r_bool(NA_LOGICAL) : cpp11::r_bool(d.et_na[i] == 1);
      if (d.et_blen[i] > 0) {
        cpp11::writable::integers bv(static_cast<R_xlen_t>(d.et_blen[i]));
        for (uint32_t j = 0; j < d.et_blen[i]; ++j)
          bv[static_cast<R_xlen_t>(j)] = d.et_bits[d.et_bstart[i] + j];
        bits[q] = bv;
      } else {
        bits[q] = R_NilValue;
      }
    }
    out[static_cast<R_xlen_t>(k)] =
        named_list({var, draw, value, na_left, bits, dec, pen},
                   {"et_var", "et_draw", "et_value", "et_na_left", "et_bits", "et_decrease",
                    "et_decrease_pen"});
  }
  return out;
}

// SPEC 16.8: a tree's cluster lists (0-based, increasing) in its debug export.
void append_clusters(const Tree& tr, const Params& P, std::vector<SEXP>& vals,
                     std::vector<const char*>& nms, std::vector<cpp11::sexp>& keeps) {
  if (!P.clustered) return;
  auto add = [&](const std::vector<uint32_t>& v, const char* nm) {
    keeps.emplace_back(ints0(v));
    vals.push_back(keeps.back());
    nms.push_back(nm);
  };
  add(tr.clus, "clusters");
  if (P.ci_group > 1) add(tr.half_clus, "half_clusters");
  if (P.honesty) {
    add(tr.hon_split_clus, "honest_split_clusters");
    add(tr.hon_est_clus, "honest_est_clusters");
  }
}

SEXP debug_tree(const Tree& tr, const Params& P, size_t n, const std::vector<uint32_t>& nwords,
                const double* perm_delta, const PermDebug* pd, size_t p, uint32_t t) {
  cpp11::writable::integers inbag(static_cast<R_xlen_t>(n));
  for (size_t i = 0; i < n; ++i) inbag[static_cast<R_xlen_t>(i)] = static_cast<int>(tr.inbag[i]);
  NodeFrame fr = node_frame(tr.nodes, tr.split_code, tr.bits, tr.dbg, P, nwords, P.honesty);
  std::vector<SEXP> vals{inbag, fr.nodes, fr.mtry_vars, fr.counts, fr.factor_left};
  std::vector<const char*> nms{"inbag", "nodes", "mtry_vars", "leaf_counts", "factor_left"};
  std::vector<cpp11::sexp> keeps;
  if (P.grf_sample) {  // SPEC 16.8: the drawn rows (and the group, G > 1), as causal
    std::vector<uint32_t> srows;
    for (size_t i = 0; i < n; ++i)
      if (tr.inbag[i]) srows.push_back(static_cast<uint32_t>(i));
    keeps.emplace_back(rows_1based(srows));
    vals.push_back(keeps.back());
    nms.push_back("sample_rows");
    if (P.ci_group > 1) {
      keeps.emplace_back(cpp11::writable::integers({static_cast<int>(t / P.ci_group) + 1}));
      vals.push_back(keeps.back());
      nms.push_back("group");
      if (!P.clustered) {
        keeps.emplace_back(rows_1based(tr.half));
        vals.push_back(keeps.back());
        nms.push_back("half_rows");
      }
    }
  }
  if (P.weighted) {  // SPEC 16.8: m_1 per final node (NaN at internal nodes)
    keeps.emplace_back(cpp11::writable::doubles(tr.lweight.begin(), tr.lweight.end()));
    vals.push_back(keeps.back());
    nms.push_back("leaf_weight");
  }
  append_clusters(tr, P, vals, nms, keeps);
  cpp11::sexp delta_keep, orows_keep, psrc_keep;
  if (pd != nullptr) {
    // SPEC 12: perm_delta (NA when n_t = 0), oob_rows (1-based), perm_src (n_t x p)
    const size_t nt = pd->oob.size();
    cpp11::writable::doubles delta(static_cast<R_xlen_t>(p));
    for (size_t j = 0; j < p; ++j)
      delta[static_cast<R_xlen_t>(j)] = std::isnan(perm_delta[j]) ? NA_REAL : perm_delta[j];
    cpp11::writable::integers psrc(static_cast<R_xlen_t>(nt * p));
    if (!pd->src.empty()) std::memcpy(INTEGER(psrc), pd->src.data(), pd->src.size() * sizeof(int));
    psrc.attr("dim") = cpp11::writable::integers({static_cast<int>(nt), static_cast<int>(p)});
    delta_keep = delta;
    orows_keep = rows_1based(pd->oob);
    psrc_keep = psrc;
    for (SEXP v : {static_cast<SEXP>(delta_keep), static_cast<SEXP>(orows_keep),
                   static_cast<SEXP>(psrc_keep)})
      vals.push_back(v);
    for (const char* m : {"perm_delta", "oob_rows", "perm_src"}) nms.push_back(m);
  }
  cpp11::sexp hs, he, ftg;
  NodeFrame gr;
  if (P.honesty) {
    // SPEC 13: J1 / J2 (1-based, ascending), the grown tree, final_to_grown (0-based)
    const Tree::Honest& h = tr.hon;
    hs = rows_1based(h.split);
    he = rows_1based(h.est);
    gr = node_frame(h.nodes, h.split_code, h.bits, h.dbg, P, nwords, false);
    cpp11::writable::integers f(static_cast<R_xlen_t>(h.final_to_grown.size()));
    for (size_t q = 0; q < h.final_to_grown.size(); ++q)
      f[static_cast<R_xlen_t>(q)] = static_cast<int>(h.final_to_grown[q]);
    ftg = f;
    for (SEXP v : {static_cast<SEXP>(hs), static_cast<SEXP>(he), static_cast<SEXP>(gr.nodes),
                   static_cast<SEXP>(gr.mtry_vars), static_cast<SEXP>(gr.factor_left),
                   static_cast<SEXP>(ftg)})
      vals.push_back(v);
    for (const char* m : {"honest_split", "honest_est", "grown_nodes", "grown_mtry_vars",
                          "grown_factor_left", "final_to_grown"})
      nms.push_back(m);
  }
  cpp11::sexp et;
  if (P.extratrees) {  // SPEC 17.3: over the grown nodes
    const size_t nn = P.honesty ? tr.hon.nodes.size() : tr.nodes.size();
    et = et_export(P.honesty ? tr.hon.dbg : tr.dbg, nn);
    vals.push_back(et);
    nms.push_back(P.honesty ? "grown_et" : "et");
  }
  return named_list(vals, nms);
}

}  // namespace

namespace {

// SPEC 16.2: cluster row lists from 0-based cluster ids (an R integer vector, n long).
// Returns false when there are none (R NULL).
bool build_clusters(SEXP cl, size_t n, int spc, ClusterInfo& ci) {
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

const double* weights_of(SEXP sw, size_t n) {
  if (Rf_isNull(sw)) return nullptr;
  if (static_cast<size_t>(Rf_xlength(sw)) != n) cpp11::stop("frf: bad sample weights");
  return REAL(sw);
}

// SPEC 14.7: grf's ObjectiveBayesDebiaser.
double causal_debias(double vb, double noise, double B) {
  const double e = vb - noise;
  const double s = std::max(vb, noise) * std::sqrt(2.0 / B);
  if (std::fabs(s) <= 1e-10) return 0.0;
  const double q = e / s;
  const double phi = std::exp(-q * q / 2) * 0.398942280401432677939946;  // 1 / sqrt(2 pi)
  const double Phi = 0.5 * std::erfc(-q / std::sqrt(2.0));
  return e + s * phi / Phi;
}

// SPEC 16.3 / 16.6: grf's regression prediction over the trees that give a prediction for
// a row (a leaf whose value is NaN gives none): y-hat = sum m_y / sum m_1 (m_1 = 1 without
// weights, m_y = value * m_1), the little-bags variance over CI groups and the debiased
// error.  With oob, tree t is used for row i only when oob(t, i).  Rows are processed in
// blocks with a leaf cache (block x T node indices); every sum is in tree order, so the
// output does not depend on the thread count.  Returns true when interrupted.
struct RegView {
  const int* offsets;
  const int* left;
  const int* var;
  const double* value;
  const int* flags;
  const double* lw;        // leaf_weight (m_1), or nullptr (all 1)
  const uint32_t* fbits;   // factor bitsets, or nullptr
  const int* fboff;
};

template <class OobFn>
bool reg_grf_predict(const double* xp, size_t n, const RegView& F, uint32_t T, uint32_t G,
                     bool oob, OobFn is_oob, bool variance, const double* y, int threads,
                     bool has_na, std::vector<double>& pred, std::vector<double>& vest,
                     std::vector<double>& derr) {
  const double kNaN = std::numeric_limits<double>::quiet_NaN();
  pred.assign(n, kNaN);
  if (variance) vest.assign(n, kNaN);
  if (y != nullptr) derr.assign(n, kNaN);
  size_t bs = row_block_size(n, threads);
  bs = std::min<size_t>(bs, std::max<size_t>(64, (size_t{1} << 20) / std::max<uint32_t>(T, 1) / 64 * 64));
  struct Scratch {
    std::vector<uint32_t> leaf;
    std::vector<uint32_t> rows;
  };
  std::atomic<bool> stop{false};
  return parallel_items(
      (n + bs - 1) / bs, threads, stop, r_interrupt_pending,
      [&](int) {
        Scratch sc;
        sc.leaf.resize(bs * T);
        sc.rows.resize(bs);
        return sc;
      },
      [&](Scratch& sc, uint64_t blk) {
        const size_t r0 = blk * bs, r1 = std::min(n, r0 + bs), m = r1 - r0;
        uint32_t* lc = sc.leaf.data();
        std::fill(lc, lc + m * T, kNoValue32);
        for (uint32_t t = 0; t < T; ++t) {
          size_t mo = 0;
          for (size_t i = r0; i < r1; ++i)
            if (!oob || is_oob(t, i)) sc.rows[mo++] = static_cast<uint32_t>(i);
          const int base = F.offsets[t];
          SoaView tv{F.left + base, F.var + base, F.value + base, F.flags + base};
          auto row_at = [&sc](size_t q) { return static_cast<size_t>(sc.rows[q]); };
          auto emit = [&](size_t i, uint32_t k) {
            const size_t g = static_cast<size_t>(base) + k;
            if (!std::isnan(F.value[g])) lc[(i - r0) * T + t] = static_cast<uint32_t>(g);
          };
          if (F.fboff != nullptr && F.fboff[t + 1] > F.fboff[t]) {
            tv.bits = F.fbits + F.fboff[t];
            descend_lockstep<2>(tv, xp, n, mo, row_at, emit);
          } else if (has_na) {
            descend_lockstep<1>(tv, xp, n, mo, row_at, emit);
          } else {
            descend_lockstep(tv, xp, n, mo, row_at, emit);
          }
        }
        auto m1 = [&](uint32_t g) { return F.lw ? F.lw[g] : 1.0; };
        for (size_t q = 0; q < m; ++q) {
          const uint32_t* lq = lc + q * T;
          double sy = 0.0, s1 = 0.0;
          uint32_t k = 0;
          for (uint32_t t = 0; t < T; ++t) {
            if (lq[t] == kNoValue32) continue;
            const double w1 = m1(lq[t]);
            sy += F.value[lq[t]] * w1;
            s1 += w1;
            ++k;
          }
          if (k == 0) continue;
          const double yh = sy / s1;
          const double a1 = s1 / static_cast<double>(k);
          pred[r0 + q] = yh;
          if (variance) {
            double sr2 = 0.0, sg2 = 0.0;
            uint32_t B = 0;
            for (uint32_t g0 = 0; g0 + G <= T; g0 += G) {
              bool good = true;
              for (uint32_t j = 0; j < G; ++j) good = good && lq[g0 + j] != kNoValue32;
              if (!good) continue;
              double rbar = 0.0;
              for (uint32_t j = 0; j < G; ++j) {
                const uint32_t g = lq[g0 + j];
                const double w1 = m1(g);
                const double r = (F.value[g] * w1 - yh * w1) / a1;
                sr2 += r * r;
                rbar += r;
              }
              rbar /= G;
              sg2 += rbar * rbar;
              ++B;
            }
            if (B > 0) {
              const double vb = sg2 / B, vt = sr2 / (static_cast<double>(B) * G);
              vest[r0 + q] = causal_debias(vb, (vt - vb) / (G - 1), B);
            }
          }
          if (y != nullptr && k > 1) {
            const size_t i = r0 + q;
            double bias = 0.0;
            for (uint32_t t = 0; t < T; ++t) {
              if (lq[t] == kNoValue32) continue;
              const double w1 = m1(lq[t]);
              const double r = (F.value[lq[t]] * w1 - yh * w1) / a1;
              bias += r * r;
            }
            const double e = yh - y[i];
            derr[i] = e * e - bias / (static_cast<double>(k) * (k - 1));
          }
        }
      },
      descent_work_ns(n, T, T ? static_cast<size_t>(F.offsets[T]) / T : 1));
}

SEXP doubles_na(const std::vector<double>& v) {
  cpp11::writable::doubles o(static_cast<R_xlen_t>(v.size()));
  for (size_t i = 0; i < v.size(); ++i) o[static_cast<R_xlen_t>(i)] = std::isnan(v[i]) ? NA_REAL : v[i];
  return o;
}

// SPEC 22.5 / 22.8: grf's probability prediction (ProbabilityPredictionStrategy) over the
// trees that give a row a prediction (a leaf whose first proportion is NaN gives none):
// p-hat_k = sum p_k m_1 / sum m_1 (m_1 = leaf_weight, or 1), the class argmax (SPEC 20.2,
// vote-tie key), and per class the little-bags variance over CI groups.  Sums in tree
// order per row, so the output does not depend on the thread count.  prob and vest are
// n x K row-major.  Returns true when interrupted.
template <class OobFn>
bool prob_grf_predict(const double* xp, size_t n, const RegView& F, const double* lprob,
                      uint32_t K, uint32_t T, uint32_t G, bool oob, OobFn is_oob, bool variance,
                      uint64_t seed64, int threads, bool has_na, std::vector<double>& prob,
                      std::vector<int>& resp, std::vector<double>& vest) {
  const double kNaN = std::numeric_limits<double>::quiet_NaN();
  prob.assign(n * K, kNaN);
  resp.assign(n, NA_INTEGER);
  if (variance) vest.assign(n * K, kNaN);
  size_t bs = row_block_size(n, threads);
  bs = std::min<size_t>(bs, std::max<size_t>(64, (size_t{1} << 20) / std::max<uint32_t>(T, 1) / 64 * 64));
  struct Scratch {
    std::vector<uint32_t> leaf, rows;
    std::vector<double> sk;
  };
  std::atomic<bool> stop{false};
  return parallel_items(
      (n + bs - 1) / bs, threads, stop, r_interrupt_pending,
      [&](int) {
        Scratch sc;
        sc.leaf.resize(bs * T);
        sc.rows.resize(bs);
        sc.sk.resize(K);
        return sc;
      },
      [&](Scratch& sc, uint64_t blk) {
        const size_t r0 = blk * bs, r1 = std::min(n, r0 + bs), m = r1 - r0;
        uint32_t* lc = sc.leaf.data();
        std::fill(lc, lc + m * T, kNoValue32);
        for (uint32_t t = 0; t < T; ++t) {
          size_t mo = 0;
          for (size_t i = r0; i < r1; ++i)
            if (!oob || is_oob(t, i)) sc.rows[mo++] = static_cast<uint32_t>(i);
          const int base = F.offsets[t];
          SoaView tv{F.left + base, F.var + base, F.value + base, F.flags + base};
          auto row_at = [&sc](size_t q) { return static_cast<size_t>(sc.rows[q]); };
          auto emit = [&](size_t i, uint32_t k) {
            const size_t g = static_cast<size_t>(base) + k;
            if (!std::isnan(lprob[g * K])) lc[(i - r0) * T + t] = static_cast<uint32_t>(g);
          };
          if (F.fboff != nullptr && F.fboff[t + 1] > F.fboff[t]) {
            tv.bits = F.fbits + F.fboff[t];
            descend_lockstep<2>(tv, xp, n, mo, row_at, emit);
          } else if (has_na) {
            descend_lockstep<1>(tv, xp, n, mo, row_at, emit);
          } else {
            descend_lockstep(tv, xp, n, mo, row_at, emit);
          }
        }
        auto m1 = [&](uint32_t g) { return F.lw ? F.lw[g] : 1.0; };
        double* sk = sc.sk.data();
        for (size_t q = 0; q < m; ++q) {
          const uint32_t* lq = lc + q * T;
          std::fill(sk, sk + K, 0.0);
          double s1 = 0.0;
          uint32_t kt = 0;
          for (uint32_t t = 0; t < T; ++t) {
            if (lq[t] == kNoValue32) continue;
            const double w1 = m1(lq[t]);
            const double* lp = lprob + static_cast<size_t>(lq[t]) * K;
            for (uint32_t c = 0; c < K; ++c) sk[c] += lp[c] * w1;
            s1 += w1;
            ++kt;
          }
          if (kt == 0) continue;
          const size_t i = r0 + q;
          double* pr = &prob[i * K];
          for (uint32_t c = 0; c < K; ++c) pr[c] = sk[c] / s1;
          resp[i] = static_cast<int>(vote_argmax(pr, K, seed64, i)) + 1;
          if (!variance) continue;
          const double a1 = s1 / static_cast<double>(kt);
          for (uint32_t c = 0; c < K; ++c) {
            const double yh = pr[c];
            double sr2 = 0.0, sg2 = 0.0;
            uint32_t B = 0;
            for (uint32_t g0 = 0; g0 + G <= T; g0 += G) {
              bool good = true;
              for (uint32_t j = 0; j < G; ++j) good = good && lq[g0 + j] != kNoValue32;
              if (!good) continue;
              double rbar = 0.0;
              for (uint32_t j = 0; j < G; ++j) {
                const uint32_t g = lq[g0 + j];
                const double w1 = m1(g);
                const double r = (lprob[static_cast<size_t>(g) * K + c] * w1 - yh * w1) / a1;
                sr2 += r * r;
                rbar += r;
              }
              rbar /= G;
              sg2 += rbar * rbar;
              ++B;
            }
            if (B > 0) {
              const double vb = sg2 / B, vt = sr2 / (static_cast<double>(B) * G);
              vest[i * K + c] = causal_debias(vb, (vt - vb) / (G - 1), B);
            }
          }
        }
      },
      descent_work_ns(n, T, T ? static_cast<size_t>(F.offsets[T]) / T : 1));
}

// n x K row-major -> an n x K R matrix (NaN -> NA).
SEXP rowmajor_matrix(const std::vector<double>& v, size_t n, uint32_t K) {
  cpp11::writable::doubles o(static_cast<R_xlen_t>(n * K));
  double* op = REAL(o);
  for (size_t i = 0; i < n; ++i)
    for (uint32_t k = 0; k < K; ++k) {
      const double x = v[i * K + k];
      op[k * n + i] = std::isnan(x) ? NA_REAL : x;
    }
  o.attr("dim") = cpp11::writable::integers({static_cast<int>(n), static_cast<int>(K)});
  return o;
}

}  // namespace

[[cpp11::register]]
cpp11::list cpp_codes(SEXP x, int max_bins, int num_threads, SEXP fac_k) {
  const size_t n = static_cast<size_t>(Rf_nrows(x)), p = static_cast<size_t>(Rf_ncols(x));
  CodeMatrix cm;
  if (!build_codes(REAL(x), n, p, static_cast<uint32_t>(max_bins), clamp_threads(num_threads),
                   r_interrupt_pending, cm, Rf_xlength(fac_k) ? INTEGER(fac_k) : nullptr))
    stop_interrupted();
  cpp11::writable::integers codes(static_cast<R_xlen_t>(n * p));
  int* cp = INTEGER(codes);
  for (size_t j = 0; j < p; ++j)
    for (size_t i = 0; i < n; ++i) cp[j * n + i] = static_cast<int>(cm.code(j, i));
  codes.attr("dim") = cpp11::writable::integers({static_cast<int>(n), static_cast<int>(p)});
  cpp11::writable::integers n_codes(static_cast<R_xlen_t>(p));
  for (size_t j = 0; j < p; ++j) n_codes[static_cast<R_xlen_t>(j)] = static_cast<int>(cm.n_codes[j]);
  return named_list({codes, code_tables(cm, true), code_tables(cm, false), n_codes},
                    {"codes", "lo", "hi", "n_codes"});
}

[[cpp11::register]]
cpp11::list cpp_train(SEXP x, SEXP y, bool classification, int K, int mtry,
                      double min_node_size, double min_bucket, int max_depth, bool replace,
                      int n_sample, int num_trees, SEXP seed, bool keep_inbag, bool debug,
                      bool oob, int split_path, int max_bins, int num_threads,
                      double fail_tree, SEXP fac_k, int importance, bool honesty,
                      double honesty_fraction, bool honesty_prune,
                      double alpha, double imbalance, bool poisson_mtry,
                      SEXP sample_weights, SEXP clusters, int spc, int ci_group,
                      bool debiased_error, bool write_forest,
                      bool extratrees, int num_random_splits, bool probability,
                      SEXP min_node_class, SEXP opts) {
  const size_t n = static_cast<size_t>(Rf_nrows(x)), p = static_cast<size_t>(Rf_ncols(x));
  const int threads = clamp_threads(num_threads);
  FRF_PROF_INIT("train");

  // ---- inputs -> plain C++ (main thread) ----
  CodeMatrix cm;
  PROF_ONLY(const uint64_t prof_c0 = ::frf::prof::now_ns();)
  if (!build_codes(REAL(x), n, p, static_cast<uint32_t>(max_bins), threads, r_interrupt_pending,
                   cm, Rf_xlength(fac_k) ? INTEGER(fac_k) : nullptr))
    stop_interrupted();
  FRF_PROF_MARK("codes");
  PROF_ADD(T_CODES, ::frf::prof::now_ns() - prof_c0);
  TrainData data;
  data.codes = &cm;
  data.n = n;
  data.p = p;
  if (classification) {
    data.ycls = INTEGER(y);
  } else {
    data.yreg = REAL(y);
  }
  Params P;
  P.classification = classification;
  P.K = classification ? static_cast<uint32_t>(K) : 0;
  P.mtry = static_cast<uint32_t>(mtry);
  P.min_node_size = static_cast<uint64_t>(min_node_size);
  P.min_bucket = static_cast<uint64_t>(min_bucket);
  P.max_depth = max_depth > 0 ? static_cast<uint32_t>(max_depth) : 0;
  P.replace = replace;
  P.n_sample = static_cast<uint32_t>(n_sample);
  P.num_trees = static_cast<uint32_t>(num_trees);
  P.seed64 = seed_of(seed);
  P.keep_inbag = keep_inbag;
  P.debug = debug;
  P.oob = oob;
  P.importance = importance;
  P.honesty = honesty;
  P.honesty_fraction = honesty_fraction;
  P.honesty_prune = honesty_prune;
  P.alpha = alpha;  // SPEC 15
  P.imbalance = imbalance;
  P.poisson_mtry = poisson_mtry;
  P.extratrees = extratrees;  // SPEC 17
  P.num_random_splits = static_cast<uint32_t>(num_random_splits);
  P.split_path = static_cast<SplitPath>(split_path);
  P.probability = classification && probability;  // SPEC 20
  if (classification && !Rf_isNull(min_node_class)) {  // SPEC 20.1: class-specific rule 1
    const double* mc = REAL(min_node_class);
    for (uint32_t k = 0; k < P.K; ++k) P.min_node_class.push_back(static_cast<uint64_t>(mc[k]));
    P.min_node_size = 0;
  }
  const int64_t inject = fail_tree >= 0 ? static_cast<int64_t>(fail_tree) : -1;
  // SPEC 16: sample weights, clusters, CI groups, debiased error (SPEC 22.5: also
  // classification)
  ClusterInfo ci;
  data.sw = weights_of(sample_weights, n);
  if (build_clusters(clusters, n, spc, ci)) data.clus = &ci;
  P.weighted = data.sw != nullptr;
  // SPEC 22 options (a named list; NULL = none)
  std::vector<double> case_cum;
  std::vector<uint8_t> reg_used;
  size_t corrected_p = 0;   // SPEC 29.1
  bool local_imp = false;   // SPEC 29.2
  if (!Rf_isNull(opts)) {
    cpp11::list o(opts);
    auto get = [&](const char* nm) -> SEXP { return o.contains(nm) ? static_cast<SEXP>(o[nm]) : R_NilValue; };
    SEXP cw = get("case_weights");
    if (!Rf_isNull(cw)) {
      if (static_cast<size_t>(Rf_xlength(cw)) != n) cpp11::stop("frf: bad case weights");
      P.case_w = REAL(cw);
      case_cum.resize(n);
      double acc = 0.0;
      for (size_t i = 0; i < n; ++i) case_cum[i] = acc += P.case_w[i];
      P.case_cum = case_cum.data();
    }
    SEXP ps = get("pure_split");  // SPEC 22.8
    P.pure_split = classification && !Rf_isNull(ps) && LOGICAL(ps)[0] == TRUE;
    SEXP ho = get("holdout");
    P.holdout = !Rf_isNull(ho) && LOGICAL(ho)[0] == TRUE && P.case_w != nullptr;
    SEXP ib = get("inbag");
    if (!Rf_isNull(ib)) {
      if (static_cast<size_t>(Rf_xlength(ib)) != n * static_cast<size_t>(num_trees))
        cpp11::stop("frf: bad inbag");
      P.inbag = INTEGER(ib);
    }
    SEXP cn = get("cls_ns");  // SPEC 31.1
    if (classification && !Rf_isNull(cn)) {
      if (TYPEOF(cn) != INTSXP || Rf_xlength(cn) != K) cpp11::stop("frf: bad class-wise sample");
      P.cls_ns = reinterpret_cast<const uint32_t*>(INTEGER(cn));
    }
    SEXP mbc = get("mbc");  // SPEC 31.2
    if (classification && !Rf_isNull(mbc)) {
      if (TYPEOF(mbc) != REALSXP || Rf_xlength(mbc) != K) cpp11::stop("frf: bad min.bucket");
      for (int k = 0; k < K; ++k) P.min_bucket_class.push_back(static_cast<uint64_t>(REAL(mbc)[k]));
    }
    SEXP cl = get("class_weights");
    if (classification && !Rf_isNull(cl)) {
      if (Rf_xlength(cl) != K) cpp11::stop("frf: bad class weights");
      P.class_w.assign(REAL(cl), REAL(cl) + K);
    }
    SEXP ss = get("ssw");
    if (!Rf_isNull(ss)) {
      if (Rf_xlength(ss) == 0 || static_cast<size_t>(Rf_xlength(ss)) % p != 0)
        cpp11::stop("frf: bad split select weights");
      P.ssw = REAL(ss);
      P.n_ssw = static_cast<uint32_t>(static_cast<size_t>(Rf_xlength(ss)) / p);
      if (P.n_ssw != 1 && P.n_ssw != static_cast<uint32_t>(num_trees))
        cpp11::stop("frf: bad split select weights");
    }
    SEXP al = get("always");
    if (!Rf_isNull(al))
      for (R_xlen_t j = 0; j < Rf_xlength(al); ++j) P.always.push_back(static_cast<uint32_t>(INTEGER(al)[j]));
    P.vsel = P.ssw != nullptr || !P.always.empty();
    SEXP rf = get("reg_factor");
    if (!Rf_isNull(rf)) {
      if (static_cast<size_t>(Rf_xlength(rf)) != p) cpp11::stop("frf: bad regularization factor");
      P.reg_f.assign(REAL(rf), REAL(rf) + p);
      reg_used.assign(p, 0);
      P.reg_used = reg_used.data();
      SEXP rd = get("reg_depth");
      P.reg_depth = !Rf_isNull(rd) && LOGICAL(rd)[0] == TRUE;
    }
    SEXP ns = get("node_stats");
    P.node_stats = !Rf_isNull(ns) && LOGICAL(ns)[0] == TRUE;
    SEXP sr = get("split_rule");  // SPEC 30
    if (!Rf_isNull(sr)) {
      P.split_rule = INTEGER(sr)[0];
      P.ms_alpha = REAL(get("ms_alpha"))[0];
      P.minprop = REAL(get("minprop"))[0];
      P.poisson_tau = REAL(get("poisson_tau"))[0];
    }
    SEXP cp = get("corrected");  // SPEC 29.1: x is (x, shadows); the real p
    if (!Rf_isNull(cp)) {
      corrected_p = static_cast<size_t>(INTEGER(cp)[0]);
      if (corrected_p * 2 != p || importance != 1) cpp11::stop("frf: bad corrected importance");
    }
    SEXP lc = get("local");  // SPEC 29.2
    local_imp = !Rf_isNull(lc) && LOGICAL(lc)[0] == TRUE && importance == 2;
  }
  P.wgini = classification && (P.weighted || !P.class_w.empty() ||
                              !P.min_bucket_class.empty());  // SPEC 22.5 / 31.2
  P.clustered = data.clus != nullptr;
  P.ci_group = ci_group > 1 ? static_cast<uint32_t>(ci_group) : 1u;
  P.grf_sample = P.clustered || P.ci_group > 1;
  const uint32_t G = P.ci_group;
  if (P.num_trees % G != 0) cpp11::stop("frf: bad CI group size");
  // grf's OOB prediction (ratio of averages, variance, debiased error) replaces phase 2;
  // SPEC 22.5 / 22.8: probability forests with sample weights or CI groups likewise
  const bool grf_oob = oob && !classification && (P.weighted || G > 1 || debiased_error);
  const bool prob_oob = oob && P.probability && (P.weighted || G > 1);
  std::atomic<uint64_t> bitset_words{0};
  P.bitset_words = &bitset_words;
  P.max_bitset_words = max_bitset_words();

  // ---- phase 1: trees handed out by an atomic counter; one TreeBuilder (scratch) per
  // worker; tree t is written only into slot t.  No R API inside. ----
  std::vector<Tree> trees(P.num_trees);
  std::vector<char> special(P.num_trees, 0);  // flagged tree: generic OOB descent
  std::atomic<bool> stop{false};
  // One item per tree, or per CI group (its G trees share the half-sample, SPEC 16.6).
  // SPEC 22.6: with regularization the forest-wide used set makes growth sequential
  if (parallel_items(
          P.num_trees / G, P.reg_used != nullptr ? 1 : threads, stop, r_interrupt_pending,
          [&](int) { return std::unique_ptr<TreeBuilder>(new TreeBuilder(data, P)); },
          [&](std::unique_ptr<TreeBuilder>& b, uint64_t g) {
            for (uint32_t j = 0; j < G; ++j) {
              const uint64_t t = g * G + j;
              if (static_cast<int64_t>(t) == inject)
                throw std::runtime_error("frf: injected failure in tree " + std::to_string(t));
              b->grow(static_cast<uint32_t>(t), trees[t]);
              special[t] = nodes_have_factor(trees[t].nodes.data(), trees[t].nodes.size());
            }
          },
          G * grow_work_ns(P, n)))
    stop_interrupted();
  FRF_PROF_MARK("grow");

  // SPEC 29.1: the signed impurity sum (minus on a shadow), then shadow p + j is stored
  // as j, before any descent.  Trees in order, nodes in canonical order.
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

  // ---- phase 2: OOB, threaded over row blocks; each row in tree order.  Descends on the
  // raw training x (SPEC 2: code <= split_code iff x <= split_value for every training
  // value; a missing x follows the node's NA direction, SPEC 11.3), with the lockstep
  // kernel over each tree's OOB rows of the block. ----
  SEXP oob_pred = R_NilValue, oob_prob = R_NilValue;
  cpp11::sexp oob_keep, oob_prob_keep;
  PROF_ONLY(const uint64_t prof_o0 = ::frf::prof::now_ns();)
  if (oob && !grf_oob && !prob_oob) {
    const uint32_t KK = P.K;
    const double* xp = REAL(x);
    const bool train_na = cm.any_na;
    struct OobScratch {
      std::vector<uint32_t> votes;  // classification: m x K; else counts
      std::vector<double> sums;
      std::vector<uint32_t> rows;   // the tree's OOB rows in the block
      std::vector<double> psum;     // SPEC 20: m x K proportion sums (probability only)
    };
    const bool prob = P.probability;
    std::vector<int> pr_cls(classification ? n : 0);
    std::vector<double> pr_reg(classification ? 0 : n);
    // SPEC 18: OOB vote fractions, n x K column-major (rows disjoint across blocks)
    double* pr_prob = nullptr;
    if (classification) {
      oob_prob_keep = Rf_allocMatrix(REALSXP, static_cast<int>(n), static_cast<int>(KK));
      pr_prob = REAL(oob_prob_keep);
      oob_prob = oob_prob_keep;
    }
    const size_t bs = row_block_size(n, threads);
    if (parallel_items(
            (n + bs - 1) / bs, threads, stop, r_interrupt_pending,
            [&](int) {
              OobScratch sc;
              sc.votes.resize(bs * std::max<uint32_t>(KK, 1));
              sc.sums.resize(bs);
              sc.rows.resize(bs);
              if (prob) sc.psum.resize(bs * KK);
              return sc;
            },
            [&](OobScratch& sc, uint64_t blk) {
              const size_t r0 = blk * bs, r1 = std::min(n, r0 + bs), m = r1 - r0;
              std::vector<uint32_t>& votes = sc.votes;  // classification: m x K; else counts
              std::vector<double>& sums = sc.sums;
              std::vector<uint32_t>& rows = sc.rows;
              std::fill(votes.begin(), votes.end(), 0u);
              std::fill(sums.begin(), sums.end(), 0.0);
              std::fill(sc.psum.begin(), sc.psum.end(), 0.0);
              const size_t w0 = r0 / 64, w1 = (r1 + 63) / 64;
              for (uint32_t t = 0; t < P.num_trees; ++t) {
                const Tree& tr = trees[t];
                size_t mo = 0;
                for (size_t wd = w0; wd < w1; ++wd) {
                  uint64_t bits = tr.oob_bits[wd];
                  while (bits) {
                    rows[mo++] = static_cast<uint32_t>(wd * 64 + __builtin_ctzll(bits));
                    bits &= bits - 1;
                  }
                }
                const Node* nd = tr.nodes.data();
                auto row_at = [&rows](size_t q) { return static_cast<size_t>(rows[q]); };
                PackedView tv{nd};
                // SPEC 13: with honesty an empty leaf (NaN) gives no prediction; the tree
                // count per row is already kept (votes), so only the emit differs.
                // SPEC 20: probability adds the leaf's K proportions (tree order per row).
                auto run = [&](auto hon, auto prb) {
                  auto emit = [&](size_t i, uint32_t k) {
                    const double v = nd[k].value;
                    if constexpr (decltype(hon)::value) {
                      if (v != v) return;
                    }
                    if (classification) {
                      ++votes[(i - r0) * KK + static_cast<uint32_t>(v)];
                      if constexpr (decltype(prb)::value) {
                        const double* lp = tr.lprob.data() + static_cast<size_t>(k) * KK;
                        double* ps = sc.psum.data() + (i - r0) * KK;
                        for (uint32_t c = 0; c < KK; ++c) ps[c] += lp[c];
                      }
                    } else {
                      ++votes[i - r0];
                      sums[i - r0] += v;
                    }
                  };
                  if (special[t]) {  // factor splits: bitsets, NA-aware (SPEC 11.4)
                    tv.bits = tr.bits.data();
                    descend_lockstep<2>(tv, xp, n, mo, row_at, emit);
                  } else if (train_na)  // missing values in x: the NA-aware lanes (SPEC 11.3)
                    descend_lockstep<1>(tv, xp, n, mo, row_at, emit);
                  else
                    descend_lockstep(tv, xp, n, mo, row_at, emit);
                };
                if (prob) {
                  if (P.honesty)
                    run(std::true_type{}, std::true_type{});
                  else
                    run(std::false_type{}, std::true_type{});
                } else if (P.honesty || P.weighted) {  // SPEC 22.5: NaN leaves give no vote
                  run(std::true_type{}, std::false_type{});
                } else {
                  run(std::false_type{}, std::false_type{});
                }
              }
              for (size_t q = 0; q < m; ++q) {
                const size_t i = r0 + q;
                if (prob) {  // SPEC 20.2: one division by the tree count, argmax of the row
                  const uint32_t* vq = &votes[q * KK];
                  uint32_t tot = 0;
                  for (uint32_t k = 0; k < KK; ++k) tot += vq[k];
                  double* ps = &sc.psum[q * KK];
                  if (tot == 0) {
                    pr_cls[i] = NA_INTEGER;
                    for (uint32_t k = 0; k < KK; ++k) pr_prob[i + k * n] = NA_REAL;
                  } else {
                    for (uint32_t k = 0; k < KK; ++k) {
                      ps[k] /= static_cast<double>(tot);
                      pr_prob[i + k * n] = ps[k];
                    }
                    pr_cls[i] = static_cast<int>(vote_argmax(ps, KK, P.seed64, i)) + 1;
                  }
                } else if (classification) {
                  const uint32_t* vq = &votes[q * KK];
                  uint32_t tot = 0;
                  for (uint32_t k = 0; k < KK; ++k) tot += vq[k];
                  pr_cls[i] = tot == 0 ? NA_INTEGER
                                       : static_cast<int>(vote_argmax(vq, KK, P.seed64, i)) + 1;
                  for (uint32_t k = 0; k < KK; ++k)  // division, as predict()'s votes / den
                    pr_prob[i + k * n] =
                        tot == 0 ? NA_REAL : static_cast<double>(vq[k]) / static_cast<double>(tot);
                } else {
                  pr_reg[i] = votes[q] == 0 ? NA_REAL : sums[q] / votes[q];
                }
              }
            },
            descent_work_ns(n, P.num_trees, n)))
      stop_interrupted();
    if (classification) {
      cpp11::writable::integers pr(static_cast<R_xlen_t>(n));
      if (n) std::memcpy(INTEGER(pr), pr_cls.data(), n * sizeof(int));
      oob_keep = pr;
    } else {
      cpp11::writable::doubles pr(static_cast<R_xlen_t>(n));
      if (n) std::memcpy(REAL(pr), pr_reg.data(), n * sizeof(double));
      oob_keep = pr;
    }
    oob_pred = oob_keep;
  }
  FRF_PROF_MARK("oob");

  PROF_ADD(T_OOB, ::frf::prof::now_ns() - prof_o0);

  // ---- phase 2b: variable importance (SPEC 12).  Impurity: a flat sum on the main
  // thread, trees in order, nodes in canonical order.  Permutation: per-tree d_tj into
  // tree t's slots (threaded over trees), reduced in tree order. ----
  SEXP imp = R_NilValue;
  cpp11::sexp imp_keep;
  std::vector<double> dmat;               // T x p, permutation
  std::vector<PermDebug> pdbg;            // debug export, permutation
  if (importance == 1 && corrected_p > 0) {  // SPEC 29.1
    cpp11::writable::doubles vi(static_cast<R_xlen_t>(corrected_p));
    for (size_t j = 0; j < corrected_p; ++j)
      vi[static_cast<R_xlen_t>(j)] = corr_acc[j] / P.num_trees;
    imp_keep = named_list({vi}, {"importance"});
    imp = imp_keep;
  } else if (importance == 1) {
    cpp11::writable::doubles vi(static_cast<R_xlen_t>(p));
    std::vector<double> acc(p, 0.0);
    for (uint32_t t = 0; t < P.num_trees; ++t) {
      const Tree& tr = trees[t];
      for (size_t k = 0; k < tr.decrease.size(); ++k)
        if (tr.nodes[k].left != 0) acc[tr.nodes[k].var_flags & kVarMask] += tr.decrease[k];
    }
    for (size_t j = 0; j < p; ++j) vi[static_cast<R_xlen_t>(j)] = acc[j] / P.num_trees;
    imp_keep = named_list({vi}, {"importance"});
    imp = imp_keep;
  } else if (importance == 2) {
    const double* xp = REAL(x);
    const bool train_na = cm.any_na;
    dmat.assign(static_cast<size_t>(P.num_trees) * p, 0.0);
    std::vector<uint32_t> ntv(P.num_trees, 0);
    if (debug) pdbg.resize(P.num_trees);
    std::vector<std::vector<LocalTerm>> loc(local_imp ? P.num_trees : 0);  // SPEC 29.2
    const int* yc = data.ycls;
    const double* yr = data.yreg;
    auto perm_body = [&](PermScratch& sc, uint64_t t) {
      const Tree& tr = trees[t];
      PackedView tv{tr.nodes.data()};
      tv.bits = tr.bits.data();
      const uint64_t tk = tree_key(P.seed64, t);
      double* d = &dmat[t * p];
      std::vector<int32_t>* src = debug ? &pdbg[t].src : nullptr;
      const bool hon = P.honesty;
      const double* lpr = P.probability ? tr.lprob.data() : nullptr;  // SPEC 20.3
      std::vector<LocalTerm>* lt = local_imp ? &loc[t] : nullptr;
      if (special[t])
        ntv[t] = perm_tree<2>(tv, tr, xp, n, p, yc, yr, tk, sc, d, src, hon, lpr, P.K, lt);
      else if (train_na)
        ntv[t] = perm_tree<1>(tv, tr, xp, n, p, yc, yr, tk, sc, d, src, hon, lpr, P.K, lt);
      else
        ntv[t] = perm_tree<0>(tv, tr, xp, n, p, yc, yr, tk, sc, d, src, hon, lpr, P.K, lt);
      if (debug) pdbg[t].oob = sc.O;
    };
    cpp11::sexp lm;
    if (!local_imp) {
      if (parallel_items(
              P.num_trees, threads, stop, r_interrupt_pending, [](int) { return PermScratch(); },
              perm_body, 4.0 * descent_work_ns(n, P.num_trees, n)))
        stop_interrupted();
    } else {
      // SPEC 29.2: blocks of trees (bounded memory), each block's terms added per cell in
      // tree order, then / T
      lm = Rf_allocMatrix(REALSXP, static_cast<int>(n), static_cast<int>(p));
      double* L = REAL(lm);
      std::fill(L, L + n * p, 0.0);
      const uint32_t blk = static_cast<uint32_t>(std::max(8, 4 * threads));
      for (uint32_t t0 = 0; t0 < P.num_trees; t0 += blk) {
        const uint32_t t1 = std::min(P.num_trees, t0 + blk);
        if (parallel_items(
                t1 - t0, threads, stop, r_interrupt_pending, [](int) { return PermScratch(); },
                [&](PermScratch& sc, uint64_t u) { perm_body(sc, t0 + u); },
                4.0 * descent_work_ns(n, t1 - t0, n)))
          stop_interrupted();
        for (uint32_t t = t0; t < t1; ++t) {
          for (const LocalTerm& e : loc[t]) L[static_cast<size_t>(e.var) * n + e.row] += e.term;
          std::vector<LocalTerm>().swap(loc[t]);
        }
      }
      for (size_t c = 0; c < n * p; ++c) L[c] /= P.num_trees;
    }
    // Reduce in tree order over the T' trees with n_t > 0: mean, sample sd (two pass).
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
    if (local_imp) {
      imp_keep = named_list({vi, sd, cpp11::as_sexp(static_cast<int>(tp)), lm},
                            {"importance", "sd", "n_trees", "local"});
    } else {
      imp_keep = named_list({vi, sd, cpp11::as_sexp(static_cast<int>(tp))},
                            {"importance", "sd", "n_trees"});
    }
    imp = imp_keep;
  }
  FRF_PROF_MARK("importance");

  // ---- outputs -> R: vectors allocated on the main thread, per-tree slices filled by
  // workers through raw pointers (no R API in workers) ----
  std::vector<size_t> toff(P.num_trees + 1, 0);
  for (uint32_t t = 0; t < P.num_trees; ++t) toff[t + 1] = toff[t] + trees[t].nodes.size();
  // SPEC 18: write.forest = FALSE skips the node export unless grf's OOB path reads it
  const bool export_nodes = write_forest || grf_oob || prob_oob;
  const size_t total = export_nodes ? toff[P.num_trees] : 0;
  if (total > static_cast<size_t>(INT_MAX)) cpp11::stop("frf: forest too large");
  cpp11::writable::integers offsets(static_cast<R_xlen_t>(P.num_trees) + 1);
  cpp11::writable::integers left(static_cast<R_xlen_t>(total)), var(static_cast<R_xlen_t>(total)),
      scode(static_cast<R_xlen_t>(total)), flags(static_cast<R_xlen_t>(total));
  cpp11::writable::doubles value(static_cast<R_xlen_t>(total));
  int* op = INTEGER(offsets);
  int* lp = INTEGER(left);
  int* vp = INTEGER(var);
  int* sp = INTEGER(scode);
  int* fp = INTEGER(flags);
  double* valp = REAL(value);
  cpp11::sexp lweight, lprob;  // allocated only when exported
  if (P.weighted) lweight = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(total));
  double* lwp = P.weighted ? REAL(lweight) : nullptr;
  // SPEC 20.2: leaf proportions, node-major (total x K)
  const size_t KP = P.probability ? P.K : 0;
  if (P.probability) lprob = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(total * KP));
  double* lpp = KP ? REAL(lprob) : nullptr;
  // SPEC 22.7: node statistics
  const size_t NS = P.node_stats ? total : 0;
  cpp11::sexp nsize, nstat, npred, nprob;  // allocated only with node.stats
  if (P.node_stats) {
    nsize = Rf_allocVector(INTSXP, static_cast<R_xlen_t>(NS));
    nstat = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(NS));
    npred = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(NS));
    nprob = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(NS * KP));
  }
  int* nszp = NS ? INTEGER(nsize) : nullptr;
  double* nstp = NS ? REAL(nstat) : nullptr;
  double* nprp = NS ? REAL(npred) : nullptr;
  double* npbp = NS && KP ? REAL(nprob) : nullptr;
  for (uint32_t t = 0; t <= P.num_trees; ++t) op[t] = static_cast<int>(toff[t]);
  int* ip = nullptr;
  cpp11::sexp inbag_keep;
  if (keep_inbag) {
    cpp11::writable::integers ib(static_cast<R_xlen_t>(n * P.num_trees));
    ip = INTEGER(ib);
    ib.attr("dim") = cpp11::writable::integers({static_cast<int>(n), static_cast<int>(P.num_trees)});
    inbag_keep = ib;
  }
  const bool plain_out = lwp == nullptr && lpp == nullptr && nszp == nullptr;
  if (parallel_items(
          P.num_trees, threads, stop, r_interrupt_pending, [](int) { return 0; },
          [&](int&, uint64_t t) {
            const Tree& tr = trees[t];
            const size_t o = toff[t];
            const size_t nk = export_nodes ? tr.nodes.size() : 0;
            if (plain_out) {  // the default columns only (the original loop)
              const Node* nd = tr.nodes.data();
              const uint32_t* scd = tr.split_code.data();
              int* lq = lp + o;
              int* vq = vp + o;
              int* fq = fp + o;
              int* sq = sp + o;
              double* valq = valp + o;
              for (size_t k = 0; k < nk; ++k) {
                const uint32_t vf = nd[k].var_flags;
                lq[k] = static_cast<int>(nd[k].left);
                vq[k] = static_cast<int>(vf & kVarMask);
                fq[k] = nd[k].left == 0
                            ? (std::isnan(nd[k].value) ? 4 : 0)
                            : static_cast<int>(((vf >> 30) & 1u) | (((vf >> 31) & 1u) << 1));
                valq[k] = nd[k].value;
                sq[k] = scd[k] == kNoValue32 ? NA_INTEGER : static_cast<int>(scd[k]);
              }
            }
            for (size_t k = plain_out ? nk : 0; k < nk; ++k) {
              const uint32_t vf = tr.nodes[k].var_flags;
              lp[o + k] = static_cast<int>(tr.nodes[k].left);
              vp[o + k] = static_cast<int>(vf & kVarMask);
              // SPEC 11.6: bit 0 = NA goes right, bit 1 = factor split; at leaves 0, or
              // SPEC 13's bit 2 = empty leaf (value NaN)
              // (weighted: empty = no estimation row, m_1 NaN; a zero-weight leaf has a NaN
              // value but is not empty, SPEC 16.3)
              const double ev = lwp != nullptr ? tr.lweight[k] : tr.nodes[k].value;
              fp[o + k] = tr.nodes[k].left == 0
                              ? (std::isnan(ev) ? 4 : 0)
                              : static_cast<int>(((vf >> 30) & 1u) | (((vf >> 31) & 1u) << 1));
              valp[o + k] = tr.nodes[k].value;
              if (lwp != nullptr) lwp[o + k] = tr.lweight[k];
              if (lpp != nullptr)
                for (size_t c = 0; c < KP; ++c) lpp[(o + k) * KP + c] = tr.lprob[k * KP + c];
              if (nszp != nullptr) {  // SPEC 22.7
                nszp[o + k] = static_cast<int>(tr.nsize[k]);
                nstp[o + k] = std::isnan(tr.nstat[k]) ? NA_REAL : tr.nstat[k];
                nprp[o + k] = tr.npred[k];
                if (npbp != nullptr)
                  for (size_t c = 0; c < KP; ++c) npbp[(o + k) * KP + c] = tr.nprob[k * KP + c];
              }
              sp[o + k] =
                  tr.split_code[k] == kNoValue32 ? NA_INTEGER : static_cast<int>(tr.split_code[k]);
            }
            if (ip != nullptr)
              for (size_t i = 0; i < n; ++i) ip[t * n + i] = static_cast<int>(tr.inbag[i]);
          },
          3.0 * static_cast<double>(total) + (keep_inbag ? 1.0 * n * P.num_trees : 0.0)))
    stop_interrupted();
  // Factor bitsets (SPEC 11.6): every tree's words concatenated (as int32 bit patterns;
  // 0x80000000 is NA_integer_), tree offsets like tree_offsets.
  std::vector<size_t> boff(P.num_trees + 1, 0);
  for (uint32_t t = 0; t < P.num_trees; ++t)
    boff[t + 1] = boff[t] + (export_nodes ? trees[t].bits.size() : 0);
  if (boff[P.num_trees] > static_cast<size_t>(INT_MAX)) cpp11::stop("frf: forest too large");
  cpp11::writable::integers bits(static_cast<R_xlen_t>(boff[P.num_trees]));
  cpp11::writable::integers bit_offsets(static_cast<R_xlen_t>(P.num_trees) + 1);
  {
    int* bo = INTEGER(bit_offsets);
    int* bp = INTEGER(bits);
    for (uint32_t t = 0; t <= P.num_trees; ++t) bo[t] = static_cast<int>(boff[t]);
    for (uint32_t t = 0; t < P.num_trees; ++t)
      if (boff[t + 1] > boff[t])
        std::memcpy(bp + boff[t], trees[t].bits.data(), trees[t].bits.size() * sizeof(uint32_t));
  }
  std::vector<SEXP> fvals{offsets, left, var, value, scode, flags, bits, bit_offsets};
  std::vector<const char*> fnames{"tree_offsets", "left", "var", "value", "split_code", "flags",
                                  "bits", "bit_offsets"};
  if (P.weighted) {  // SPEC 16.3
    fvals.push_back(lweight);
    fnames.push_back("leaf_weight");
  }
  if (P.probability) {  // SPEC 20.2
    fvals.push_back(lprob);
    fnames.push_back("leaf_prob");
  }
  if (P.node_stats) {  // SPEC 22.7
    fvals.push_back(nsize);
    fnames.push_back("node_size");
    fvals.push_back(nstat);
    fnames.push_back("node_stat");
    fvals.push_back(npred);
    fnames.push_back("node_pred");
    if (KP) {
      fvals.push_back(nprob);
      fnames.push_back("node_prob");
    }
  }
  cpp11::writable::list forest = named_list(fvals, fnames);

  SEXP inbag = keep_inbag ? static_cast<SEXP>(inbag_keep) : R_NilValue;

  // SPEC 16.3 / 16.6: grf's OOB prediction, variance (G > 1) and debiased error.
  SEXP var_oob = R_NilValue, derr_oob = R_NilValue;
  cpp11::sexp var_keep, derr_keep;
  if (grf_oob) {
    RegView F{op, lp, vp, valp, fp, lwp, nullptr, nullptr};
    if (boff[P.num_trees] > 0) {
      F.fbits = reinterpret_cast<const uint32_t*>(INTEGER(bits));
      F.fboff = INTEGER(bit_offsets);
    }
    std::vector<double> pr, ve, de;
    auto is_oob = [&](uint32_t t, size_t i) {
      return ((trees[t].oob_bits[i >> 6] >> (i & 63)) & 1u) != 0;
    };
    if (reg_grf_predict(REAL(x), n, F, P.num_trees, G, true, is_oob, G > 1,
                         debiased_error ? data.yreg : nullptr, threads, cm.any_na, pr, ve, de))
      stop_interrupted();
    oob_keep = doubles_na(pr);
    oob_pred = oob_keep;
    if (G > 1) {
      var_keep = doubles_na(ve);
      var_oob = var_keep;
    }
    if (debiased_error) {
      derr_keep = doubles_na(de);
      derr_oob = derr_keep;
    }
  }

  if (prob_oob) {  // SPEC 22.5 / 22.8
    RegView F{op, lp, vp, valp, fp, lwp, nullptr, nullptr};
    if (boff[P.num_trees] > 0) {
      F.fbits = reinterpret_cast<const uint32_t*>(INTEGER(bits));
      F.fboff = INTEGER(bit_offsets);
    }
    std::vector<double> pr, ve;
    std::vector<int> rr;
    auto is_oob = [&](uint32_t t, size_t i) {
      return ((trees[t].oob_bits[i >> 6] >> (i & 63)) & 1u) != 0;
    };
    if (prob_grf_predict(REAL(x), n, F, lpp, P.K, P.num_trees, G, true, is_oob, G > 1, P.seed64,
                         threads, cm.any_na, pr, rr, ve))
      stop_interrupted();
    cpp11::writable::integers ri(static_cast<R_xlen_t>(n));
    if (n) std::memcpy(INTEGER(ri), rr.data(), n * sizeof(int));
    oob_keep = ri;
    oob_pred = oob_keep;
    oob_prob_keep = rowmajor_matrix(pr, n, P.K);
    oob_prob = oob_prob_keep;
    if (G > 1) {
      var_keep = rowmajor_matrix(ve, n, P.K);
      var_oob = var_keep;
    }
  }

  SEXP dbg = R_NilValue;
  cpp11::sexp dbg_keep;
  if (debug) {
    cpp11::writable::list dl(static_cast<R_xlen_t>(P.num_trees));
    std::vector<uint32_t> nwords(p);
    for (size_t j = 0; j < p; ++j) nwords[j] = (cm.n_codes[j] + 31) / 32;
    for (uint32_t t = 0; t < P.num_trees; ++t)
      dl[static_cast<R_xlen_t>(t)] =
          importance == 2 ? debug_tree(trees[t], P, n, nwords, &dmat[t * p], &pdbg[t], p, t)
                          : debug_tree(trees[t], P, n, nwords, nullptr, nullptr, p, t);
    dbg_keep = dl;
    dbg = dbg_keep;
  }

  cpp11::writable::list res =
      named_list({write_forest ? static_cast<SEXP>(forest) : R_NilValue, oob_pred, inbag, dbg,
                  imp, var_oob, derr_oob, oob_prob},
                 {"forest", "oob", "inbag", "debug", "importance", "variance", "debiased.error",
                  "oob.prob"});
  FRF_PROF_MARK("output");
  FRF_PROF_DONE();
  return res;
}

namespace {
// SPEC 20.2: newdata predictions of a probability forest.  Threaded over row blocks; within
// a block trees outer and rows inner, so each row sums its K proportions in tree order;
// then one division by the number of trees that predicted the row (T without honesty).
cpp11::list prob_predict(const double* xp, size_t n, const int* offsets, const int* left,
                         const int* var, const double* value, const int* flags,
                         const uint32_t* fbits, const int* fboff, const double* lprob,
                         uint32_t KK, uint32_t T, uint64_t seed64, int threads, bool has_na,
                         bool honest) {
  std::vector<double> psum(n * KK, 0.0);
  std::vector<uint32_t> cnt(n, 0);
  std::vector<int> resp(n);
  const size_t total_nodes = static_cast<size_t>(offsets[T]);
  const size_t bs = row_block_size(n, threads);
  std::atomic<bool> stop{false};
  if (parallel_items(
          (n + bs - 1) / bs, threads, stop, r_interrupt_pending, [](int) { return 0; },
          [&](int&, uint64_t blk) {
            const size_t r0 = blk * bs, r1 = std::min(n, r0 + bs);
            auto row_at = [r0](size_t q) { return r0 + q; };
            for (uint32_t t = 0; t < T; ++t) {
              const int base = offsets[t];
              SoaView tv{left + base, var + base, value + base, flags + base};
              const double* valt = value + base;
              const double* lpt = lprob + static_cast<size_t>(base) * KK;
              auto emit = [&](size_t i, uint32_t k) {
                if (honest && valt[k] != valt[k]) return;  // SPEC 13: empty leaf
                ++cnt[i];
                const double* lp = lpt + static_cast<size_t>(k) * KK;
                double* ps = &psum[i * KK];
                for (uint32_t c = 0; c < KK; ++c) ps[c] += lp[c];
              };
              if (fboff != nullptr && fboff[t + 1] > fboff[t]) {  // factor splits
                tv.bits = fbits + fboff[t];
                descend_lockstep<2>(tv, xp, n, r1 - r0, row_at, emit);
              } else if (has_na) {
                descend_lockstep<1>(tv, xp, n, r1 - r0, row_at, emit);
              } else {
                descend_lockstep(tv, xp, n, r1 - r0, row_at, emit);
              }
            }
            for (size_t i = r0; i < r1; ++i) {
              double* ps = &psum[i * KK];
              if (cnt[i] == 0) {
                resp[i] = NA_INTEGER;
                for (uint32_t k = 0; k < KK; ++k) ps[k] = NA_REAL;
                continue;
              }
              for (uint32_t k = 0; k < KK; ++k) ps[k] /= static_cast<double>(cnt[i]);
              resp[i] = static_cast<int>(vote_argmax(ps, KK, seed64, i)) + 1;
            }
          },
          descent_work_ns(n, T, T ? total_nodes / T : 1)))
    stop_interrupted();
  cpp11::writable::doubles pm(static_cast<R_xlen_t>(n * KK));
  cpp11::writable::integers rr(static_cast<R_xlen_t>(n));
  double* pmp = REAL(pm);
  for (size_t i = 0; i < n; ++i)
    for (uint32_t k = 0; k < KK; ++k) pmp[k * n + i] = psum[i * KK + k];
  if (n) std::memcpy(INTEGER(rr), resp.data(), n * sizeof(int));
  pm.attr("dim") = cpp11::writable::integers({static_cast<int>(n), static_cast<int>(KK)});
  return named_list({pm, rr}, {"prob", "response"});
}
}  // namespace

[[cpp11::register]]
cpp11::list cpp_predict(SEXP x, cpp11::list forest, bool classification, int K, int num_trees,
                        SEXP seed, int num_threads, bool has_na, bool honest) {
  const size_t n = static_cast<size_t>(Rf_nrows(x));
  const double* xp = REAL(x);
  const int* offsets = INTEGER(forest["tree_offsets"]);
  const int* left = INTEGER(forest["left"]);
  const int* var = INTEGER(forest["var"]);
  const double* value = REAL(forest["value"]);
  // flags (SPEC 11.6; bit 0 = NA goes right).  A forest without it (saved before v0.3)
  // has no NA directions: treat every node as NA-left.
  const size_t total_nodes = static_cast<size_t>(offsets[num_trees]);
  std::vector<int> no_flags;
  const int* flags = nullptr;
  {
    SEXP fl = forest.contains("flags") ? static_cast<SEXP>(forest["flags"]) : R_NilValue;
    if (TYPEOF(fl) == INTSXP && static_cast<size_t>(Rf_xlength(fl)) == total_nodes) {
      flags = INTEGER(fl);
    } else {
      no_flags.assign(total_nodes, 0);
      flags = no_flags.data();
    }
  }
  // Factor bitsets (SPEC 11.6): a tree has a factor split iff it has bitset words.
  const uint32_t* fbits = nullptr;
  const int* fboff = nullptr;
  {
    SEXP b = forest.contains("bits") ? static_cast<SEXP>(forest["bits"]) : R_NilValue;
    SEXP bo = forest.contains("bit_offsets") ? static_cast<SEXP>(forest["bit_offsets"]) : R_NilValue;
    if (TYPEOF(b) == INTSXP && Rf_xlength(b) > 0 && TYPEOF(bo) == INTSXP &&
        Rf_xlength(bo) == static_cast<R_xlen_t>(num_trees) + 1) {
      fbits = reinterpret_cast<const uint32_t*>(INTEGER(b));
      fboff = INTEGER(bo);
    }
  }
  const uint64_t seed64 = seed_of(seed);
  const uint32_t T = static_cast<uint32_t>(num_trees);
  const uint32_t KK = classification ? static_cast<uint32_t>(K) : 0;
  const int threads = clamp_threads(num_threads);
  // SPEC 20.2: a probability forest's leaf proportions (node-major, total x K)
  const double* lprob = nullptr;
  if (classification && forest.contains("leaf_prob")) {
    SEXP lp = forest["leaf_prob"];
    if (TYPEOF(lp) == REALSXP && static_cast<size_t>(Rf_xlength(lp)) == total_nodes * KK)
      lprob = REAL(lp);
  }
  if (lprob != nullptr) return prob_predict(xp, n, offsets, left, var, value, flags, fbits, fboff,
                                            lprob, KK, T, seed64, threads, has_na, honest);
  FRF_PROF_INIT("predict");

  // Raw doubles, go left iff x <= split_value.  Threaded over row blocks; within a
  // block, trees outer and rows inner, so every row accumulates in tree order.
  // Missing values in x (has_na, from R's anyNA) select the NA-aware lockstep descent;
  // complete x keeps the v0.2 path whatever the NA-direction flags (SPEC 11.6).
  std::vector<uint32_t> votes(classification ? n * KK : 0, 0);
  std::vector<int> resp(classification ? n : 0);
  std::vector<double> sums(classification ? 0 : n, 0.0);
  // SPEC 13: honest regression counts the trees that gave each row a prediction
  std::vector<uint32_t> cnt(honest && !classification ? n : 0, 0);
  const size_t bs = row_block_size(n, threads);
  std::atomic<bool> stop{false};
  if (parallel_items(
          (n + bs - 1) / bs, threads, stop, r_interrupt_pending, [](int) { return 0; },
          [&](int&, uint64_t blk) {
            const size_t r0 = blk * bs, r1 = std::min(n, r0 + bs);
            auto row_at = [r0](size_t q) { return r0 + q; };
            for (uint32_t t = 0; t < T; ++t) {
              const int base = offsets[t];
              SoaView tv{left + base, var + base, value + base, flags + base};
              const double* valt = value + base;
              // SPEC 13: with honesty an empty leaf (NaN) gives no prediction
              auto run = [&](auto hon) {
                auto emit = [&](size_t i, uint32_t k) {
                  const double v = valt[k];
                  if constexpr (decltype(hon)::value) {
                    if (v != v) return;
                    if (!classification) ++cnt[i];
                  }
                  if (classification) {
                    ++votes[i * KK + static_cast<uint32_t>(v)];
                  } else {
                    sums[i] += v;
                  }
                };
                if (fboff != nullptr && fboff[t + 1] > fboff[t]) {  // factor splits
                  tv.bits = fbits + fboff[t];
                  descend_lockstep<2>(tv, xp, n, r1 - r0, row_at, emit);
                } else if (has_na)
                  descend_lockstep<1>(tv, xp, n, r1 - r0, row_at, emit);
                else
                  descend_lockstep(tv, xp, n, r1 - r0, row_at, emit);
              };
              if (honest)
                run(std::true_type{});
              else
                run(std::false_type{});
            }
            if (classification)
              for (size_t i = r0; i < r1; ++i) {
                if (honest) {  // SPEC 13: a row no tree predicts is NA
                  uint32_t tot = 0;
                  for (uint32_t k = 0; k < KK; ++k) tot += votes[i * KK + k];
                  if (tot == 0) {
                    resp[i] = NA_INTEGER;
                    continue;
                  }
                }
                resp[i] = static_cast<int>(vote_argmax(&votes[i * KK], KK, seed64, i)) + 1;
              }
          },
          descent_work_ns(n, T, T ? total_nodes / T : 1)))
    stop_interrupted();
  FRF_PROF_MARK("descent");

  if (classification) {
    cpp11::writable::integers vm(static_cast<R_xlen_t>(n * KK));
    cpp11::writable::integers rr(static_cast<R_xlen_t>(n));
    int* vmp = INTEGER(vm);
    for (size_t i = 0; i < n; ++i)
      for (uint32_t k = 0; k < KK; ++k) vmp[k * n + i] = static_cast<int>(votes[i * KK + k]);
    if (n) std::memcpy(INTEGER(rr), resp.data(), n * sizeof(int));
    vm.attr("dim") = cpp11::writable::integers({static_cast<int>(n), static_cast<int>(KK)});
    cpp11::writable::list res = named_list({vm, rr}, {"votes", "response"});
    FRF_PROF_MARK("output");
    FRF_PROF_DONE();
    return res;
  }
  cpp11::writable::doubles pr(static_cast<R_xlen_t>(n));
  if (honest) {
    for (size_t i = 0; i < n; ++i)
      pr[static_cast<R_xlen_t>(i)] = cnt[i] == 0 ? NA_REAL : sums[i] / cnt[i];
  } else {
    for (size_t i = 0; i < n; ++i) pr[static_cast<R_xlen_t>(i)] = sums[i] / T;
  }
  cpp11::writable::list res = named_list({pr}, {"response"});
  FRF_PROF_MARK("output");
  FRF_PROF_DONE();
  return res;
}

// SPEC 16.3 / 16.6: newdata predictions of a weighted regression forest (sum m_y /
// sum m_1), optionally with the little-bags variance (G >= 2).
[[cpp11::register]]
cpp11::list cpp_reg_predict(SEXP x, cpp11::list forest, int num_trees, int ci_group,
                            bool variance, int num_threads, bool has_na) {
  const size_t n = static_cast<size_t>(Rf_nrows(x));
  const uint32_t T = static_cast<uint32_t>(num_trees);
  const uint32_t G = static_cast<uint32_t>(std::max(ci_group, 1));
  if (T % G != 0 || (variance && G < 2)) cpp11::stop("frf: bad CI group size");
  SEXP lw = forest["leaf_weight"];
  RegView F{INTEGER(forest["tree_offsets"]), INTEGER(forest["left"]), INTEGER(forest["var"]),
            REAL(forest["value"]), INTEGER(forest["flags"]),
            Rf_isNull(lw) ? nullptr : REAL(lw), nullptr, nullptr};
  SEXP b = forest["bits"];
  if (Rf_xlength(b) > 0) {
    F.fbits = reinterpret_cast<const uint32_t*>(INTEGER(b));
    F.fboff = INTEGER(forest["bit_offsets"]);
  }
  std::vector<double> pr, ve, de;
  auto none = [](uint32_t, size_t) { return true; };
  if (reg_grf_predict(REAL(x), n, F, T, G, false, none, variance, nullptr,
                      clamp_threads(num_threads), has_na, pr, ve, de))
    stop_interrupted();
  cpp11::sexp p = doubles_na(pr);
  cpp11::sexp v = variance ? doubles_na(ve) : R_NilValue;
  return named_list({p, v}, {"predictions", "variance"});
}

// SPEC 19.9: the out-of-bag values of SPEC 16's regression forests (ratio of averages,
// variance, debiased error) from given OOB words (T x ceiling(n / 32), bit set = OOB),
// for merged forests.  y: the response for the debiased error, or NULL.
[[cpp11::register]]
cpp11::list cpp_reg_predict_oob(SEXP x, cpp11::list forest, int num_trees, int ci_group,
                                bool variance, int num_threads, bool has_na, SEXP oobw, SEXP y) {
  const size_t n = static_cast<size_t>(Rf_nrows(x));
  const uint32_t T = static_cast<uint32_t>(num_trees);
  const uint32_t G = static_cast<uint32_t>(std::max(ci_group, 1));
  if (T % G != 0 || (variance && G < 2)) cpp11::stop("frf: bad CI group size");
  const size_t n32 = (n + 31) / 32;
  if (static_cast<size_t>(Rf_xlength(oobw)) != n32 * T) cpp11::stop("frf: bad OOB words");
  const uint32_t* ow = reinterpret_cast<const uint32_t*>(INTEGER(oobw));
  SEXP lw = forest["leaf_weight"];
  RegView F{INTEGER(forest["tree_offsets"]), INTEGER(forest["left"]), INTEGER(forest["var"]),
            REAL(forest["value"]), INTEGER(forest["flags"]),
            Rf_isNull(lw) ? nullptr : REAL(lw), nullptr, nullptr};
  SEXP b = forest["bits"];
  if (Rf_xlength(b) > 0) {
    F.fbits = reinterpret_cast<const uint32_t*>(INTEGER(b));
    F.fboff = INTEGER(forest["bit_offsets"]);
  }
  auto is_oob = [ow, n32](uint32_t t, size_t i) {
    return ((ow[t * n32 + (i >> 5)] >> (i & 31)) & 1u) != 0;
  };
  std::vector<double> pr, ve, de;
  if (reg_grf_predict(REAL(x), n, F, T, G, true, is_oob, variance,
                      Rf_isNull(y) ? nullptr : REAL(y), clamp_threads(num_threads), has_na, pr,
                      ve, de))
    stop_interrupted();
  cpp11::sexp p = doubles_na(pr);
  cpp11::sexp v = variance ? doubles_na(ve) : R_NilValue;
  cpp11::sexp d = Rf_isNull(y) ? R_NilValue : doubles_na(de);
  return named_list({p, v, d}, {"predictions", "variance", "debiased.error"});
}

// SPEC 22.5 / 22.8: newdata predictions of a probability forest with sample weights or
// CI groups (grf's ratio of averages), optionally with the per-class variance.
[[cpp11::register]]
cpp11::list cpp_prob_predict(SEXP x, cpp11::list forest, int K, int num_trees, int ci_group,
                             bool variance, SEXP seed, int num_threads, bool has_na) {
  const size_t n = static_cast<size_t>(Rf_nrows(x));
  const uint32_t T = static_cast<uint32_t>(num_trees);
  const uint32_t G = static_cast<uint32_t>(std::max(ci_group, 1));
  const uint32_t KK = static_cast<uint32_t>(K);
  if (T % G != 0 || (variance && G < 2)) cpp11::stop("frf: bad CI group size");
  SEXP lw = forest.contains("leaf_weight") ? static_cast<SEXP>(forest["leaf_weight"]) : R_NilValue;
  RegView F{INTEGER(forest["tree_offsets"]), INTEGER(forest["left"]), INTEGER(forest["var"]),
            REAL(forest["value"]), INTEGER(forest["flags"]),
            Rf_isNull(lw) ? nullptr : REAL(lw), nullptr, nullptr};
  SEXP b = forest["bits"];
  if (Rf_xlength(b) > 0) {
    F.fbits = reinterpret_cast<const uint32_t*>(INTEGER(b));
    F.fboff = INTEGER(forest["bit_offsets"]);
  }
  std::vector<double> pr, ve;
  std::vector<int> rr;
  auto none = [](uint32_t, size_t) { return true; };
  if (prob_grf_predict(REAL(x), n, F, REAL(forest["leaf_prob"]), KK, T, G, false, none, variance,
                       seed_of(seed), clamp_threads(num_threads), has_na, pr, rr, ve))
    stop_interrupted();
  cpp11::sexp pm = rowmajor_matrix(pr, n, KK);
  cpp11::writable::integers ri(static_cast<R_xlen_t>(n));
  if (n) std::memcpy(INTEGER(ri), rr.data(), n * sizeof(int));
  cpp11::sexp v = variance ? rowmajor_matrix(ve, n, KK) : R_NilValue;
  return named_list({pm, ri, v}, {"prob", "response", "variance"});
}

[[cpp11::register]]
int cpp_hardware_threads() {
  const unsigned h = std::thread::hardware_concurrency();
  return h == 0 ? 1 : static_cast<int>(h);
}

// Development profiling dump (see src/prof.h); empty unless built with -DFRF_PROF.
[[cpp11::register]]
cpp11::list cpp_prof_dump(bool reset) {
#ifdef FRF_PROF
  namespace pf = ::frf::prof;
  static const char* names[] = {"T_CODES", "T_BOOT", "T_PAYLOAD", "T_MTRY", "T_GATHER",
      "T_COUNTING", "T_SORT_INS", "T_SORT_STD", "T_SORT_RADIX", "T_SCAN_SORTED", "T_SPLITVAL",
      "T_PARTITION", "T_LEAF", "T_OOB", "T_GROW_TOTAL", "N_NODES", "N_LEAVES", "N_SEARCH",
      "N_CONST", "N_COUNTING", "N_INS", "N_STD", "N_RADIX", "RV_ALL", "RV_COUNTING",
      "RV_SORTED", "SV_GAP_LOG2", "SV_ADJ", "T_FAC_GATHER", "T_FAC_PREP", "T_FAC_EXH",
      "T_FAC_PCA", "T_FAC_ORD", "T_FAC_SPLIT", "N_FAC_SEARCH", "N_FAC_Q1", "N_FAC_Q2",
      "N_FAC_EXH", "N_FAC_MASKS", "N_FAC_PCA", "N_FAC_ORD", "RV_FAC", "N_PCA_IT", "N_PCA_P2", "N_MASK_KPRES", "T_FAC_SORT"};
  cpp11::writable::doubles s(pf::N_SLOTS);
  cpp11::writable::strings nm(pf::N_SLOTS);
  const double tpn = pf::ticks_per_ns();
  for (int i = 0; i < pf::N_SLOTS; ++i) {
    s[i] = static_cast<double>(pf::slot[i].load()) / (names[i][0] == 'T' ? tpn : 1.0);
    nm[i] = names[i];
    if (reset) pf::slot[i].store(0);
  }
  s.names() = nm;
  cpp11::writable::doubles hn(pf::kBuckets), hs(pf::kBuckets), hr(pf::kBuckets),
      hpn(pf::kBuckets), hpr(pf::kBuckets), hfs(pf::kBuckets), hfn(pf::kBuckets),
      heqs(pf::kBuckets), heqn(pf::kBuckets), hpqs(pf::kBuckets), hpqn(pf::kBuckets);
  for (int b = 0; b < pf::kBuckets; ++b) {
    hn[b] = static_cast<double>(pf::hist_nodes[b].load());
    hs[b] = static_cast<double>(pf::hist_search_ns[b].load()) / tpn;
    hr[b] = static_cast<double>(pf::hist_rowvar[b].load());
    hpn[b] = static_cast<double>(pf::hist_payload_ns[b].load()) / tpn;
    hpr[b] = static_cast<double>(pf::hist_payload_rows[b].load());
    hfs[b] = static_cast<double>(pf::hist_fac_ns[b].load()) / tpn;
    hfn[b] = static_cast<double>(pf::hist_fac_n[b].load());
    heqs[b] = static_cast<double>(pf::hist_exhq_ns[b].load()) / tpn;
    heqn[b] = static_cast<double>(pf::hist_exhq_n[b].load());
    hpqs[b] = static_cast<double>(pf::hist_pcaq_ns[b].load()) / tpn;
    hpqn[b] = static_cast<double>(pf::hist_pcaq_n[b].load());
    if (reset) {
      pf::hist_exhq_ns[b].store(0);
      pf::hist_exhq_n[b].store(0);
      pf::hist_pcaq_ns[b].store(0);
      pf::hist_pcaq_n[b].store(0);
      pf::hist_fac_ns[b].store(0);
      pf::hist_fac_n[b].store(0);
      pf::hist_nodes[b].store(0);
      pf::hist_search_ns[b].store(0);
      pf::hist_rowvar[b].store(0);
      pf::hist_payload_ns[b].store(0);
      pf::hist_payload_rows[b].store(0);
    }
  }
  // Cost of one timer read (ns), to judge the profiler's own share of small phases.
  const auto c0 = std::chrono::steady_clock::now();
  uint64_t acc = 0;
  for (int i = 0; i < 1000000; ++i) acc += pf::now_ns();
  const double read_ns =
      std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - c0).count() /
      1e6;
  cpp11::writable::doubles cal({read_ns, static_cast<double>(acc & 1)});
  return named_list({s, hn, hs, hr, hpn, hpr, hfs, hfn, heqs, heqn, hpqs, hpqn, cal},
                    {"slots", "hist_nodes", "hist_search_ns", "hist_rowvar", "hist_payload_ns",
                     "hist_payload_rows", "hist_fac_ns", "hist_fac_n", "hist_exhq_ns", "hist_exhq_n", "hist_pcaq_ns",
                     "hist_pcaq_n", "timer_read_ns"});
#else
  (void)reset;
  return cpp11::writable::list();
#endif
}

// ---------------------------------------------------------------------------------------
// SPEC 14: causal forests (frf_causal.h; left out when FRF_NO_CAUSAL is defined).
#ifndef FRF_NO_CAUSAL
#include "frf_causal.h"
#endif

// SPEC 16.7: count uniforms in [0, 1) (53 bits each) from the stream mix64(seed64 ^ TAG_TUNE)
// (the tuning designs, filled column-major in R).
[[cpp11::register]]
cpp11::doubles cpp_tune_uniforms(SEXP seed, int count) {
  Stream s(mix64(seed_of(seed) ^ TAG_TUNE));
  cpp11::writable::doubles u(static_cast<R_xlen_t>(count));
  for (R_xlen_t i = 0; i < count; ++i) u[i] = uniform01(s);
  return u;
}
