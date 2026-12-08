#include "fpcontract.h"  // first: see the header
#include "grow.h"
#include "prof.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <cstring>
#include <numeric>
#include <stdexcept>
#include <type_traits>
#if defined(FRF_XORACLE) || defined(FRF_XOVER)
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#endif

namespace frf {

namespace {
// mid(p, q) = p + (q - p) / 2, with the rounding guard of SPEC section 5.
inline double midpoint(double p, double q) {
  const double m = p + (q - p) / 2;
  return m >= q ? p : m;
}
}  // namespace

// Cheap rejection of candidates that cannot reach the tied set (SPEC 5: a candidate is
// kept iff its decrease >= best - tol).  Cross-multiplied forms with a 1e-12 relative
// margin, far above the few-ulp rounding of either side, and only when thr > 0: a
// candidate is skipped only if its exactly computed decrease would be < thr, so the
// output is unchanged; the divisions are saved for the rest.
inline bool reg_cannot_win(double SL, double SR, uint64_t NL, uint64_t NR, double thr) {
  if (!(thr > 0)) return false;
  const double nl = static_cast<double>(NL), nr = static_cast<double>(NR);
  return SL * SL * nr + SR * SR * nl < thr * (nl * nr) * (1.0 - 1e-12);
}
inline bool cls_cannot_win(uint64_t L2, uint64_t R2, uint64_t NL, uint64_t NR, double parent,
                           double thr) {
  if (!(thr > 0)) return false;
  const double nl = static_cast<double>(NL), nr = static_cast<double>(NR);
  return static_cast<double>(L2) * nr + static_cast<double>(R2) * nl <
         (thr + parent) * (nl * nr) * (1.0 - 1e-12);
}

// The linear sweep checks every bin of the range: it pays when the range is small AND
// the bins are dense.  A sparse small range (a small node in a column of a few hundred
// codes) takes the bitmap, whose cost is m + range / 64.
inline bool linear_sweep(uint32_t range, uint32_t m) {
  return range <= kLinearSweepMaxRange &&
         static_cast<uint64_t>(range) <= uint64_t{kLinearSweepRangePerRow} * m;
}

// The crossover rule per task (see grow.h).  TUNED on arm64 (X925) with
// tools/dev/xoracle.R; re-check on x86.  Measured costs per row at the largest nodes
// (cycles): counting 3.3-3.8 (regression, n = 20k), 3.5-4.5 (K = 2), 5-6 (K = 3),
// 9.5 (K = 6), 12-13 (K = 10); sorting + scan 3.5-5 whatever K.
//  - Regression and K = 2: unchanged (narrow iff nc <= 2 m, or nc <= 4096 and nc <= 512 m;
//    the keys path counts iff r <= 2 m, or r <= 4096 and r <= 128 m).  Timing showed at
//    most 1-2% of search time in moving them (nc <= 8 m, no "r <= 2 m"), and a timed
//    sweep found nothing (cls2_100k, reg_20k, reg_mixed 0.997-1.000).
//  - K = 3..5: counting with nc ~ m costs K class updates per row, so narrow iff
//    nc * K <= 4 m, or (dense small columns) nc <= 4096, nc <= 512 m and m < 64; from 64
//    rows the radix sort and the scan win.  The keys path counts iff r * K <= 4 m.
//  - K > 5: narrow iff nc * K <= 8 m; the keys path counts iff r * K <= 4 m.
CrossoverRule CrossoverRule::make(bool classification, uint32_t K) {
  constexpr uint32_t kAny = std::numeric_limits<uint32_t>::max();
  CrossoverRule r;
  if (!classification || K <= 2)
    r = CrossoverRule{1, 512, kAny, 2, 128, 2};
  else if (K <= 5)
    r = CrossoverRule{K, 512, 64, 4, 0, 4};
  else
    r = CrossoverRule{K, 0, 0, 8, 0, 4};
#ifdef FRF_XOVER
  // DEV ONLY (compiled out by default): FRF_XOVER="ns,nm,nw,cs,cw" overrides the rule.
  if (const char* e = std::getenv("FRF_XOVER")) {
    unsigned long long a[5];
    if (std::sscanf(e, "%llu,%llu,%llu,%llu,%llu", &a[0], &a[1], &a[2], &a[3], &a[4]) == 5)
      r = CrossoverRule{r.w, a[0], static_cast<uint32_t>(std::min<unsigned long long>(a[1], kAny)),
                        a[2], a[3], a[4]};
  }
#endif
  return r;
}

TreeBuilder::TreeBuilder(const TrainData& data, const Params& params)
    : d_(data), P_(params), K_(params.classification ? params.K : 0) {
  const size_t n = d_.n;
  const uint32_t mc = d_.codes->max_codes;
  w_.resize(n);
  rows_.resize(n);
  tmp_.resize(n);
  pw_.resize(n);
  keys_.resize(n);
  keys2_.resize(n);
  ncodes_.resize(n);
  radix_cnt_.resize(3 * (2048 + 1));
  bucket_cnt_.resize(2 * n + 2);
  // Bins and bitmap cover codes 0..max_codes: the NA code (narrow paths, SPEC 11.2).
  bin_w_.assign(static_cast<size_t>(mc) + 1, 0);
  occ_.assign((static_cast<size_t>(mc) + 1 + 63) / 64, 0);
  if (d_.codes->any_na) na_idx_.resize(n);
  if (P_.classification) {
    pcls_.resize(n);
    ppk_.resize(n);
    Nk_.assign(K_, 0);
    Lk_.assign(K_, 0);
    naA_.assign(K_, 0);
    bin_cnt_.assign((static_cast<size_t>(mc) + 1) * K_, 0);
  } else {
    pwy_.resize(n);
    bin_s_.assign(static_cast<size_t>(mc) + 1, 0.0);
  }
  xo_ = CrossoverRule::make(P_.classification, K_);
  has_na_ = d_.codes->has_na.data();
  colkind_.resize(d_.p);
  for (size_t j = 0; j < d_.p; ++j)
    colkind_[j] = static_cast<uint8_t>((has_na_[j] ? 1u : 0u) | (d_.codes->is_factor[j] ? 2u : 0u));
  if (d_.codes->any_factor) {
    fcat_.resize(n + 1);
    fac_order_.resize(P_.mtry);
    side_.assign(static_cast<size_t>(mc) + 1, 0);
  }
  if (P_.honesty) {
    est_.resize(n);
    hmark_.assign(n, 0);
  }
  if (P_.causal || P_.grf_sample || P_.multi) {  // SPEC 14.3 / 16.2 / 23
    csamp_.reset(new CausalSampler(P_.seed64, static_cast<uint32_t>(n), P_.n_sample, P_.ci_group,
                                   d_.clus));
    ubuf_.resize(n);
    umark_.assign(n, 0);
  }
  if (P_.causal || P_.weighted) {  // SPEC 14 / 16.3: the generic searches' scratch
    for (auto* v : {&cz_, &crho_, &cz2_, &cw_}) v->resize(n);
    csm_.resize(n);
    cpos_.resize(n);
    const size_t nb = static_cast<size_t>(mc) + 1;
    for (auto* v : {&cbn_, &cbc_, &cbp_}) v->assign(nb, 0);
    for (auto* v : {&cbS_, &cbZ_, &cbZ2_, &cbW_}) v->assign(nb, 0.0);
    for (auto* v : {&qcode_, &qn_, &qc_, &qp_}) v->resize(n + 1);
    for (auto* v : {&qS_, &qZ_, &qZ2_, &qW_}) v->resize(n + 1);
    if (P_.csurv) {  // SPEC 27
      cfail_.resize(n);
      cbf_.assign(nb, 0);
      qf_.resize(n + 1);
    }
  }
  perm_.resize(d_.p);
  std::iota(perm_.begin(), perm_.end(), 0u);
  {
    // SPEC 15.3 / 22.4: up to p per node
    const size_t mm = (P_.poisson_mtry || P_.vsel) ? d_.p : P_.mtry;
    swaps_.resize(mm);
    vars_.resize(mm);
    if (d_.codes->any_factor) fac_order_.resize(mm);
  }
  pen_ = P_.imbalance > 0 && !P_.causal && !P_.multi;
  lsw_ = P_.csurv ? kCsLS : P_.iv ? kIvLS : kCausalLS;  // SPEC 23.2 (multi_init sets the vector path's)
  if (P_.multi) multi_init();
  mb_ = P_.min_bucket;
  // SPEC 22
  vsel_ = P_.vsel && !P_.causal;
  reg_ = !P_.reg_f.empty() && P_.reg_used != nullptr && !P_.causal;
  adj_ = pen_ || reg_;
  keep_dec_ = P_.importance == 1 || P_.node_stats;
  if (vsel_ || reg_ || P_.case_w || P_.wgini) ropts_init();
  cands_.reserve(64);
  stack_.reserve(64);
}

void TreeBuilder::bootstrap(uint64_t tk, Tree& out) {
  PROF_SCOPE(T_BOOT);
  const uint32_t n = static_cast<uint32_t>(d_.n);
  std::fill(w_.begin(), w_.end(), 0u);
  Stream s(boot_key(tk));
  if (P_.inbag != nullptr || P_.case_w != nullptr || P_.cls_ns != nullptr) {  // SPEC 22.3 / 31.1
    draw_special(tk);
  } else if (P_.replace) {
    for (uint32_t k = 0; k < P_.n_sample; ++k) ++w_[s.bounded(n)];
  } else {
    // Partial Fisher-Yates: the first n_sample entries are a uniform sample
    // without replacement.
    std::iota(tmp_.begin(), tmp_.end(), 0u);
    for (uint32_t k = 0; k < P_.n_sample; ++k) {
      const uint32_t j = k + s.bounded(n - k);
      std::swap(tmp_[k], tmp_[j]);
      w_[tmp_[k]] = 1;
    }
  }
  // In-bag rows in ascending order, and the OOB bit words, without a data-dependent
  // branch (about a third of the rows are OOB, in no pattern).  rows_[m] is written for
  // every row and kept only for in-bag ones (m <= i, so it stays in bounds).
  const uint32_t* w = w_.data();
  uint32_t* rows = rows_.data();
  uint32_t m = 0;
  if (P_.oob || P_.importance == 2) {  // permutation importance needs O_t (SPEC 12)
    out.oob_bits.assign((d_.n + 63) / 64, 0);
    uint64_t* ob = out.oob_bits.data();
    for (uint32_t i0 = 0; i0 < n; i0 += 64) {
      const uint32_t e = std::min(n, i0 + 64);
      uint64_t word = 0;
      for (uint32_t i = i0; i < e; ++i) {
        const uint32_t in = w[i] > 0;
        rows[m] = i;
        m += in;
        word |= static_cast<uint64_t>(1 - in) << (i - i0);
      }
      ob[i0 >> 6] = word;
    }
    if (P_.holdout) holdout_bits(out);  // SPEC 22.3
  } else {
    for (uint32_t i = 0; i < n; ++i) {
      rows[m] = i;
      m += w[i] > 0;
    }
  }
  if (P_.keep_inbag || P_.debug) out.inbag.assign(w_.begin(), w_.end());
  if (P_.honesty) m = honest_split(tk, m, out);
  stack_.clear();
  stack_.push_back(StackItem{0, 0, m, 0, root_key(tk)});
}

uint32_t TreeBuilder::honest_split(uint64_t tk, uint32_t d, Tree& out) {
  // SPEC 13: Fisher-Yates permutation of D_t (ascending rows), high index down, on the
  // honest stream; its first s = ceil(fraction * d) rows are J1, the rest J2.  Both sets
  // are kept in ascending row order (a stable split of rows_ by a J1 mark).
  uint32_t* perm = tmp_.data();
  std::copy(rows_.begin(), rows_.begin() + d, perm);
  Stream st(honest_key(tk));
  for (uint32_t a = d; a-- > 1;) {
    const uint32_t b = st.bounded(a + 1);
    std::swap(perm[a], perm[b]);
  }
  uint32_t s = static_cast<uint32_t>(std::ceil(P_.honesty_fraction * static_cast<double>(d)));
  s = std::max<uint32_t>(1, std::min(s, d));
  for (uint32_t q = 0; q < s; ++q) hmark_[perm[q]] = 1;
  uint32_t j1 = 0, j2 = 0;
  for (uint32_t q = 0; q < d; ++q) {
    const uint32_t r = rows_[q];
    if (hmark_[r]) {
      rows_[j1++] = r;
      hmark_[r] = 0;
    } else {
      est_[j2++] = r;
    }
  }
  n_est_ = j2;
  if (P_.debug) {
    out.hon.split.assign(rows_.begin(), rows_.begin() + s);
    out.hon.est.assign(est_.begin(), est_.begin() + j2);
  }
  return s;
}

// SPEC 22.6: nodes in breadth-first order, left to right (ranger's).  stack_ is used as a
// FIFO; the default NA direction of a split (settled from its left child's size, SPEC
// 11.3) is carried to that child, which is no longer the next node processed.
template <class Fn>
void TreeBuilder::grow_bfs(Tree& out, Fn&& process_fn) {
  std::vector<std::pair<uint32_t, uint64_t>> pend;  // per node: (parent, its size) to settle
  size_t head = 0;
  while (head < stack_.size()) {
    const StackItem item = stack_[head++];
    fix_node_ = kNoValue32;
    if (item.node < pend.size() && pend[item.node].first != kNoValue32) {
      fix_node_ = pend[item.node].first;
      fix_N_ = pend[item.node].second;
    }
    const size_t before = stack_.size();
    process_fn(item);
    if (stack_.size() == before + 2) {  // split: left child before right
      std::swap(stack_[before], stack_[before + 1]);
      if (fix_node_ != kNoValue32) {
        const uint32_t l = out.nodes[fix_node_].left;
        if (pend.size() <= l) pend.resize(static_cast<size_t>(l) + 1, {kNoValue32, 0});
        pend[l] = {fix_node_, fix_N_};
      }
    }
    fix_node_ = kNoValue32;
  }
  stack_.clear();
}

void TreeBuilder::grow(uint32_t t, Tree& out) {
  PROF_SCOPE(T_GROW_TOTAL);
  cur_t_ = t;
  out.nodes.clear();
  out.split_code.clear();
  out.bits.clear();
  out.decrease.clear();
  out.lprob.clear();  // SPEC 20
  // out.dbg and out.hon are written only with debug / honesty: reset them only then (a
  // Tree is grown once, into a default-constructed one)
  if (P_.debug) out.dbg = TreeDebug();
  out.nodes.push_back(Node{0, 0, 0.0});
  out.split_code.push_back(kNoValue32);
  if (P_.debug) out.dbg.resize(1, K_);
  if (P_.weighted) {  // SPEC 16.3 / 22.5
    out.lweight.assign(1, std::numeric_limits<double>::quiet_NaN());
    if (P_.debug) out.dbg.resize_weighted(1);
  }
  if (P_.wgini && P_.probability) out.lprob.assign(K_, 0.0);  // SPEC 22.5
  if (P_.honesty || P_.debug) out.hon = Tree::Honest();
  fix_node_ = kNoValue32;
  if (P_.grf_sample) {  // SPEC 16.2 / 16.6: clusters or CI groups
    const uint64_t tk = tree_key(P_.seed64, t);
    const uint32_t m = sample_grf(t, tk, out);
    stack_.clear();
    stack_.push_back(StackItem{0, 0, m, 0, root_key(tk)});
  } else {
    bootstrap(tree_key(P_.seed64, t), out);
  }
  if (P_.honesty && n_est_ == 0) {
    // SPEC 13, s = d (J2 empty): no growth; one leaf estimated from J1, as an adaptive
    // leaf (est_size = J1's weight, leaf_counts = J1's counts).
    const StackItem root = stack_.back();
    stack_.clear();
    gather_payload(root.begin, root.end);
    if (P_.debug) {
      out.dbg.size[0] = static_cast<uint32_t>(N_);
      out.dbg.n_rows[0] = root.end - root.begin;
      for (uint32_t k = 0; k < K_; ++k) out.dbg.counts[k] = static_cast<uint32_t>(Nk_[k]);
      out.dbg.est_size.assign(1, static_cast<uint32_t>(N_));
      out.hon.split_code = out.split_code;
      out.hon.dbg = out.dbg;
      out.hon.final_to_grown.assign(1, 0);
    }
    Stream rng(root.key);
    if (P_.wgini) {  // SPEC 22.5
      wcls_payload(root.begin, root.end);
      wcls_leaf(0, rng, out);
      if (P_.debug) out.hon.dbg = out.dbg;
    } else if (P_.weighted) {  // SPEC 16.3
      wreg_leaf(0, root.begin, root.end, out);
      if (P_.debug) out.hon.dbg = out.dbg;
    } else {
      make_leaf(0, rng, out);
    }
    if (P_.debug) out.hon.nodes = out.nodes;
    if (P_.node_stats) node_stats_pass(out);  // SPEC 22.7
    return;
  }
  // Depth-first, left subtree first: children are allocated as a pair when their
  // parent splits; the right child is pushed first so the left one is processed next.
  if (reg_) {  // SPEC 22.6: breadth first, then the canonical numbering
    if (P_.wgini)
      grow_bfs(out, [&](const StackItem& it) { process_wcls(it, out); });
    else if (P_.weighted)
      grow_bfs(out, [&](const StackItem& it) { process_wreg(it, out); });
    else if (P_.split_rule != 0)  // SPEC 30
      grow_bfs(out, [&](const StackItem& it) { process_rule(it, out); });
    else
      grow_bfs(out, [&](const StackItem& it) { process(it, out); });
    renumber_canonical(out);
  } else if (P_.wgini) {  // SPEC 22.5
    while (!stack_.empty()) {
      const StackItem item = stack_.back();
      stack_.pop_back();
      process_wcls(item, out);
    }
  } else if (P_.weighted) {  // SPEC 16.3
    while (!stack_.empty()) {
      const StackItem item = stack_.back();
      stack_.pop_back();
      process_wreg(item, out);
    }
  } else if (P_.split_rule != 0) {  // SPEC 30 (rules.cpp)
    while (!stack_.empty()) {
      const StackItem item = stack_.back();
      stack_.pop_back();
      process_rule(item, out);
    }
  } else {
    while (!stack_.empty()) {
      const StackItem item = stack_.back();
      stack_.pop_back();
      process(item, out);
    }
  }
  relayout_bits(out);
  if (P_.honesty) honest_estimate(out);
  if (P_.probability) out.lprob.resize(out.nodes.size() * K_, 0.0);  // SPEC 20.2
  if (P_.node_stats) node_stats_pass(out);  // SPEC 22.7
}

void TreeBuilder::honest_estimate(Tree& out) {
  // SPEC 13.  J2 rows descend the grown tree by code; per grown node its J2 weight (and
  // class counts / weighted y sum).  Only the leaves are needed outside the debug export.
  const size_t G = out.nodes.size();
  const CodeMatrix& cm = *d_.codes;
  const bool all = P_.debug;  // accumulate at every node on the path (est_size, counts)
  std::vector<uint32_t> ew(G, 0);
  std::vector<uint32_t> ec(P_.classification ? G * K_ : 0, 0);
  std::vector<double> es(P_.classification ? 0 : G, 0.0);
  // SPEC 16.3: sum w omega (weighted regression)
  std::vector<double> eo(P_.weighted && !P_.causal && !P_.multi && !P_.wgini ? G : 0, 0.0);
  // SPEC 22.5: weighted class sums per leaf (weighted Gini)
  std::vector<double> eW(P_.wgini ? G * K_ : 0, 0.0);
  // SPEC 14.5 / 16.4 / 23: omega-weighted leaf sums (y, z, yz, zz and omega for causal)
  const bool lstat = P_.causal || P_.multi;
  std::vector<double> cs(lstat ? lsw_ * G : 0, 0.0);
  const Node* nodes = out.nodes.data();
  for (uint32_t q = 0; q < n_est_; ++q) {
    const uint32_t r = est_[q];
    const uint32_t wr = w_[r];
    uint32_t k = 0;
    for (;;) {
      if (all || nodes[k].left == 0) {
        ew[k] += wr;
        if (P_.classification) ec[static_cast<size_t>(k) * K_ + static_cast<uint32_t>(d_.ycls[r])] += wr;
      }
      if (nodes[k].left == 0) break;
      const uint32_t v = nodes[k].var_flags & kVarMask;
      const uint32_t c = cm.code(v, r);
      bool left;
      if (c == cm.n_codes[v]) {
        left = (nodes[k].var_flags & kNaRightBit) == 0;
      } else if (nodes[k].var_flags & kFactorBit) {
        const uint32_t* b = out.bits.data() + static_cast<size_t>(nodes[k].value);
        left = ((b[c >> 5] >> (c & 31)) & 1u) != 0;
      } else {
        left = c <= out.split_code[k];
      }
      k = left ? nodes[k].left : nodes[k].left + 1;
    }
    if (!eW.empty()) {  // SPEC 22.5
      eW[static_cast<size_t>(k) * K_ + static_cast<uint32_t>(d_.ycls[r])] +=
          d_.sw ? static_cast<double>(wr) * d_.sw[r] : static_cast<double>(wr);
    }
    if (!eo.empty()) {  // SPEC 16.3
      const double wo = static_cast<double>(wr) * d_.sw[r];
      es[k] += wo * d_.yreg[r];
      eo[k] += wo;
    } else if (!P_.classification && !P_.multi) {
      es[k] += static_cast<double>(wr) * d_.yreg[r];
    }
    if (lstat) stat_accum(r, &cs[lsw_ * static_cast<size_t>(k)]);
  }
  if (P_.debug) {  // the tree as grown (J1 leaf values), before estimation and pruning
    out.hon.nodes = out.nodes;
    out.hon.split_code = out.split_code;
    out.hon.bits = out.bits;
    out.hon.dbg = out.dbg;
  }
  // Leaf values from J2; an empty leaf stores NaN (SPEC 13 Storage).
  const double kNaN = std::numeric_limits<double>::quiet_NaN();
  if (P_.probability) out.lprob.resize(G * K_, 0.0);  // SPEC 20.2
  bool any_empty = false;
  for (size_t g = 0; g < G; ++g) {
    if (out.nodes[g].left != 0) continue;
    if (!eW.empty()) {  // SPEC 22.5: the J2 weighted class sums; ties on the leaf stream
      wcls_set_leaf(static_cast<uint32_t>(g), static_cast<double>(ew[g]), &eW[g * K_],
                    &leaf_rng_[g], out);
      any_empty = any_empty || ew[g] == 0;
    } else if (!eo.empty()) {  // SPEC 16.3: weighted leaf (NaN value when empty or zero weight)
      wreg_set_leaf(static_cast<uint32_t>(g), static_cast<double>(ew[g]), eo[g], es[g], out);
      any_empty = any_empty || ew[g] == 0;
    } else if (lstat) {  // SPEC 14.5 / 23: the means over J2 (NaN when empty)
      stat_set_leaf(static_cast<uint32_t>(g), static_cast<double>(ew[g]), &cs[lsw_ * g], out);
      any_empty = any_empty || ew[g] == 0;
    } else if (ew[g] == 0) {
      out.nodes[g].value = kNaN;
      if (P_.probability)  // SPEC 20.2: an empty leaf's proportions are NaN
        for (uint32_t k = 0; k < K_; ++k) out.lprob[g * K_ + k] = kNaN;
      any_empty = true;
    } else if (P_.classification) {
      const uint32_t* cnt = &ec[g * K_];
      if (P_.probability)  // SPEC 20.2: the J2 proportions
        for (uint32_t k = 0; k < K_; ++k)
          out.lprob[g * K_ + k] = static_cast<double>(cnt[k]) / static_cast<double>(ew[g]);
      uint32_t best = 0, n_best = 0;
      for (uint32_t k = 0; k < K_; ++k) {
        if (cnt[k] > best) {
          best = cnt[k];
          n_best = 1;
        } else if (cnt[k] == best) {
          ++n_best;
        }
      }
      // ties: the leaf node's stream, continued from where the grown leaf drew (SPEC 6)
      uint32_t pick = n_best > 1 ? leaf_rng_[g].bounded(n_best) : 0;
      uint32_t cls = 0;
      for (uint32_t k = 0; k < K_; ++k)
        if (cnt[k] == best) {
          if (pick == 0) {
            cls = k;
            break;
          }
          --pick;
        }
      out.nodes[g].value = static_cast<double>(cls);
    } else {
      out.nodes[g].value = es[g] / static_cast<double>(ew[g]);
    }
  }

  // Pruning (grf's prune_empty_leaves): internal nodes in decreasing index; occ[i] is
  // the grown node now standing at i's place.
  std::vector<uint32_t> occ(G);
  std::iota(occ.begin(), occ.end(), 0u);
  std::vector<uint8_t> leaf(G), emp(G);
  for (size_t g = 0; g < G; ++g) {
    leaf[g] = out.nodes[g].left == 0;
    emp[g] = leaf[g] && ew[g] == 0;
  }
  bool changed = false;
  if (P_.honesty_prune && any_empty) {
    for (size_t i = G; i-- > 0;) {
      if (out.nodes[i].left == 0) continue;
      const uint32_t a = occ[out.nodes[i].left], b = occ[out.nodes[i].left + 1];
      const bool ea = leaf[a] && emp[a], eb = leaf[b] && emp[b];
      if (ea && eb) {
        leaf[i] = 1;
        emp[i] = 1;
      } else if (ea) {
        occ[i] = b;
      } else if (eb) {
        occ[i] = a;
      } else {
        continue;
      }
      changed = true;
    }
  }

  if (!changed) {  // final tree = grown tree
    if (P_.debug) {
      out.dbg.est_size = ew;
      for (size_t i = 0; i < G * K_; ++i) out.dbg.counts[i] = ec[i];
      out.hon.final_to_grown.resize(G);
      std::iota(out.hon.final_to_grown.begin(), out.hon.final_to_grown.end(), 0u);
    }
    return;
  }

  // Canonical renumbering (SPEC 8): depth first, left subtree first, from occ[0].
  std::vector<uint32_t> f2g;
  std::vector<uint32_t> fdepth;
  f2g.reserve(G);
  f2g.push_back(occ[0]);
  fdepth.push_back(0);
  std::vector<Node> nn;
  std::vector<uint32_t> nsc;
  nn.reserve(G);
  nsc.reserve(G);
  nn.push_back(Node{0, 0, 0.0});
  nsc.push_back(kNoValue32);
  std::vector<uint32_t> st;
  st.push_back(0);
  while (!st.empty()) {
    const uint32_t f = st.back();
    st.pop_back();
    const uint32_t g = f2g[f];
    if (leaf[g]) {
      nn[f] = Node{0, 0, out.nodes[g].left == 0 ? out.nodes[g].value : kNaN};
      continue;
    }
    const uint32_t nf = static_cast<uint32_t>(nn.size());
    nn[f] = Node{nf, out.nodes[g].var_flags, out.nodes[g].value};
    nsc[f] = out.split_code[g];
    for (uint32_t c = 0; c < 2; ++c) {
      f2g.push_back(occ[out.nodes[g].left + c]);
      fdepth.push_back(fdepth[f] + 1);
      nn.push_back(Node{0, 0, 0.0});
      nsc.push_back(kNoValue32);
    }
    st.push_back(nf + 1);
    st.push_back(nf);
  }
  const size_t F = nn.size();
  if (lstat) {  // SPEC 14.5 / 23: leaf statistics follow their leaves (NaN when collapsed)
    std::vector<double> ls(lsw_ * F, kNaN);
    for (size_t f = 0; f < F; ++f) {
      const uint32_t g = f2g[f];
      if (nn[f].left == 0 && out.nodes[g].left == 0)
        for (size_t c = 0; c < lsw_; ++c)
          ls[lsw_ * f + c] = out.lstats[lsw_ * static_cast<size_t>(g) + c];
    }
    out.lstats.swap(ls);
  }
  if (P_.probability) {  // SPEC 20.2: proportions follow their leaves (0 at internal)
    std::vector<double> lp(F * K_, 0.0);
    for (size_t f = 0; f < F; ++f) {
      const uint32_t g = f2g[f];
      if (nn[f].left != 0) continue;
      for (uint32_t k = 0; k < K_; ++k)
        lp[f * K_ + k] = out.nodes[g].left == 0 ? out.lprob[static_cast<size_t>(g) * K_ + k] : kNaN;
    }
    out.lprob.swap(lp);
  }
  if (P_.weighted && !P_.causal && !P_.multi) {  // SPEC 16.3 / 22.5: leaf weights follow their leaves
    std::vector<double> lw(F, kNaN);
    for (size_t f = 0; f < F; ++f) {
      const uint32_t g = f2g[f];
      if (nn[f].left == 0 && out.nodes[g].left == 0) lw[f] = out.lweight[g];
    }
    out.lweight.swap(lw);
  }
  if (keep_dec_) {
    std::vector<double> dec(F, 0.0);
    for (size_t f = 0; f < F; ++f)
      if (nn[f].left != 0) dec[f] = out.decrease[f2g[f]];
    out.decrease.swap(dec);
  }
  if (P_.debug) {
    const TreeDebug& gd = out.hon.dbg;
    TreeDebug fd;
    fd.resize(F, K_);
    fd.mtry_flat = gd.mtry_flat;
    fd.est_size.resize(F);
    for (size_t f = 0; f < F; ++f) {
      const uint32_t g = f2g[f];
      const bool term = nn[f].left == 0;
      fd.depth[f] = fdepth[f];
      fd.size[f] = gd.size[g];
      fd.n_rows[f] = gd.n_rows[g];
      fd.n_ties[f] = term ? 0 : gd.n_ties[g];
      fd.decrease[f] = term ? 0.0 : gd.decrease[g];
      fd.decrease_pen[f] = term ? 0.0 : gd.decrease_pen[g];
      fd.w_missing[f] = term ? 0 : gd.w_missing[g];
      fd.mtry_len[f] = gd.mtry_len[g];
      fd.mtry_start[f] = gd.mtry_start[g];
      for (uint32_t k = 0; k < K_; ++k) fd.counts[f * K_ + k] = ec[static_cast<size_t>(g) * K_ + k];
      fd.est_size[f] = ew[g];
    }
    if (P_.weighted && !P_.causal && !P_.multi) {  // SPEC 16.8: copied from the grown node
      fd.resize_weighted(F);
      for (size_t f = 0; f < F; ++f) {
        fd.wsum[f] = gd.wsum[f2g[f]];
        fd.wysum[f] = gd.wysum[f2g[f]];
      }
    }
    if (P_.causal) {  // SPEC 14.9: copied from the grown node, like size and decrease
      fd.resize_causal(F);
      for (size_t f = 0; f < F; ++f) {
        const uint32_t g = f2g[f];
        fd.c_zbar[f] = gd.c_zbar[g];
        fd.c_tau[f] = gd.c_tau[g];
        fd.c_den[f] = gd.c_den[g];
        fd.c_size[f] = gd.c_size[g];
        fd.c_stop[f] = gd.c_stop[g];
        fd.wsum[f] = gd.wsum[g];
      }
    }
    out.dbg = std::move(fd);
    out.hon.final_to_grown = f2g;
  }
  out.nodes.swap(nn);
  out.split_code.swap(nsc);
  relayout_bits(out);
}

void TreeBuilder::gather_payload(uint32_t begin, uint32_t end) {
  PROF_SCOPE(T_PAYLOAD);
  const uint32_t m = end - begin;
  const uint32_t* rows = rows_.data() + begin;
  uint64_t N = 0;
  if (P_.classification) {
    std::fill(Nk_.begin(), Nk_.end(), 0);
    const int* y = d_.ycls;
    uint32_t maxw = 0;
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t r = rows[i];
      const uint32_t wi = w_[r];
      const uint32_t k = static_cast<uint32_t>(y[r]);
      pw_[i] = wi;
      pcls_[i] = k;
      ppk_[i] = (wi << 8) | k;
      maxw = std::max(maxw, wi);
      Nk_[k] += wi;
      N += wi;
    }
    packed_ = K_ <= 256 && maxw < (uint32_t{1} << 24);
    uint64_t s2 = 0;
    for (uint32_t k = 0; k < K_; ++k) s2 += Nk_[k] * Nk_[k];
    sumN2_ = s2;
    if (d_.codes->any_factor) {
      if (K_ <= 2) {
        fK_ = K_;
      } else {
        kp_.resize(K_);
        Nkp_.resize(K_);
        uint32_t kp = 0;
        for (uint32_t k = 0; k < K_; ++k)
          if (Nk_[k] > 0) {
            kp_[kp] = k;
            Nkp_[kp++] = Nk_[k];
          }
        fK_ = kp;
      }
    }
  } else {
    const double* y = d_.yreg;
    double sy = 0.0;
    double lo = std::numeric_limits<double>::infinity(), hi = -lo;
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t r = rows[i];
      const uint32_t wi = w_[r];
      const double yr = y[r];
      pw_[i] = wi;
      pwy_[i] = yr;
      N += wi;
      sy += static_cast<double>(wi) * yr;
      lo = std::min(lo, yr);
      hi = std::max(hi, yr);
    }
    const double mu = sy / static_cast<double>(N);
    double st = 0.0, ss = 0.0;
    for (uint32_t i = 0; i < m; ++i) {
      const double dl = pwy_[i] - mu;
      const double v = static_cast<double>(pw_[i]) * dl;
      pwy_[i] = v;
      st += v;
      ss += v * dl;
    }
    mu_ = mu;
    Stot_ = st;
    SS_ = ss;
    ymin_ = lo;
    ymax_ = hi;
  }
  N_ = N;
}

void TreeBuilder::make_leaf(uint32_t node, Stream& rng, Tree& out) {
  PROF_SCOPE(T_LEAF);
  PROF_ADD(N_LEAVES, 1);
  double value;
  if (P_.classification) {
    if (P_.honesty) {  // SPEC 13: the J2 class tie-break continues this stream
      if (leaf_rng_.size() < out.nodes.size()) leaf_rng_.resize(out.nodes.size());
      leaf_rng_[node] = rng;
    }
    uint64_t best = 0;
    uint32_t n_best = 0;
    for (uint32_t k = 0; k < K_; ++k) {
      if (Nk_[k] > best) {
        best = Nk_[k];
        n_best = 1;
      } else if (Nk_[k] == best) {
        ++n_best;
      }
    }
    uint32_t pick = n_best > 1 ? rng.bounded(n_best) : 0;
    uint32_t cls = 0;
    for (uint32_t k = 0; k < K_; ++k) {
      if (Nk_[k] == best) {
        if (pick == 0) {
          cls = k;
          break;
        }
        --pick;
      }
    }
    value = static_cast<double>(cls);
    if (P_.probability) {  // SPEC 20.2: p_k = N_k / N
      if (out.lprob.size() < out.nodes.size() * K_) out.lprob.resize(out.nodes.size() * K_, 0.0);
      double* pk = &out.lprob[static_cast<size_t>(node) * K_];
      for (uint32_t k = 0; k < K_; ++k)
        pk[k] = static_cast<double>(Nk_[k]) / static_cast<double>(N_);
    }
  } else {
    value = mu_;
  }
  out.nodes[node] = Node{0, 0, value};
  out.split_code[node] = kNoValue32;
}

void TreeBuilder::consider(uint32_t pos, uint32_t a, uint32_t b, double dec, uint32_t na) {
  const double raw = dec;
  if (adj_) dec = adjust(pos, a, na, dec);  // SPEC 15.2 penalty, SPEC 22.6 regularization
  // Keep exactly the candidates within tol of the running maximum.  Every member of
  // the final tied set {dec >= D* - tol} is within tol of the running maximum when
  // it is seen, so the list ends as the tied set, in canonical order.
  if (dec > best_) {
    best_ = dec;
    const double thr = best_ - tol_;
    size_t k = 0;
    for (size_t i = 0; i < cands_.size(); ++i)
      if (cands_[i].decrease >= thr) cands_[k++] = cands_[i];
    cands_.resize(k);
  }
  if (dec >= best_ - tol_) cands_.push_back(Candidate{pos, a, b, na, dec, raw});
}

// SPEC 15.2 tables: for a numeric variable the present non-missing codes with their
// cumulative weight and the missing weight; for a factor the weight per code.
void TreeBuilder::pen_table(uint32_t var, uint32_t begin, uint32_t end) {
  const uint32_t m = end - begin;
  const uint32_t* rows = rows_.data() + begin;
  const uint32_t* pw = pw_.data();
  if (d_.codes->is_factor[var]) {
    if (pfw_.empty()) pfw_.assign(static_cast<size_t>(d_.codes->max_codes) + 1, 0);
    with_column(*d_.codes, var, [&](auto col) {
      for (uint32_t i = 0; i < m; ++i) pfw_[col[rows[i]]] += pw[i];
    });
    return;
  }
  const uint32_t nc = d_.codes->n_codes[var];
  pkey_.clear();
  pnaW_ = 0;
  with_column(*d_.codes, var, [&](auto col) {
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t c = col[rows[i]];
      if (c == nc) pnaW_ += pw[i];
      else pkey_.emplace_back(c, pw[i]);
    }
  });
  std::sort(pkey_.begin(), pkey_.end());
  pcode_.clear();
  pcum_.clear();
  uint64_t cum = 0;
  for (const auto& kv : pkey_) {
    cum += kv.second;
    if (pcode_.empty() || pcode_.back() != kv.first) {
      pcode_.push_back(kv.first);
      pcum_.push_back(cum);
    } else {
      pcum_.back() = cum;
    }
  }
}

void TreeBuilder::pen_clear(uint32_t var) {
  if (!d_.codes->is_factor[var]) return;
  const uint32_t k = d_.codes->n_codes[var];
  std::fill(pfw_.begin(), pfw_.begin() + k + 1, 0);
}

double TreeBuilder::pen_penalty(uint32_t pos, uint32_t a, uint32_t na) const {
  uint64_t NL = 0;
  if (na == kFactorPrefix || na == kFactorMask) {
    const std::vector<uint32_t>& order = fac_order_[pos];
    for (uint32_t i = 0; i < order.size(); ++i)
      if (na == kFactorPrefix ? i < a : ((a >> i) & 1u) != 0) NL += pfw_[order[i]];
  } else if (na == kNaOnly) {
    NL = N_ - pnaW_;
  } else {
    const size_t idx = static_cast<size_t>(
        std::lower_bound(pcode_.begin(), pcode_.end(), static_cast<uint64_t>(a)) - pcode_.begin());
    NL = pcum_[idx] + (na == kNaLeft ? pnaW_ : 0);
  }
  const uint64_t NR = N_ - NL;
  return P_.imbalance * (1.0 / static_cast<double>(NL) + 1.0 / static_cast<double>(NR));
}

uint32_t TreeBuilder::node_mtry(Stream& rng) const {
  if (!P_.poisson_mtry) return P_.mtry;
  const uint64_t k = poisson_draw(rng, static_cast<double>(P_.mtry));
  const uint64_t p = d_.p;
  return static_cast<uint32_t>(std::max<uint64_t>(1, std::min(k, p)));
}

// Gathers the node's codes for one variable into ncodes_ (columns with few codes, which
// always take the counting path), with min and max.
template <class C>
void TreeBuilder::gather_codes32(const C* col, uint32_t begin, uint32_t m, uint32_t& mn,
                                 uint32_t& mx) {
  const uint32_t* rows = rows_.data() + begin;
  uint32_t* out = ncodes_.data();
  uint32_t lo = std::numeric_limits<uint32_t>::max(), hi = 0;
  for (uint32_t i = 0; i < m; ++i) {
    const uint32_t c = col[rows[i]];
    out[i] = c;
    lo = c < lo ? c : lo;
    hi = c > hi ? c : hi;
  }
  mn = lo;
  mx = hi;
}

// Gathers the node's codes for one variable straight into the sort keys:
// key = code << 32 | low, low = the local row index, or for classification (when it
// fits) the packed payload w << 8 | class (class sums do not depend on the order within
// a code, and the scan then reads nothing but the keys).  Also returns min and max.
// With hdb > 0 it also builds both radix histograms on the absolute code digits
// (code & (2^hdb - 1) and code >> hdb) for radix_sort_fused, sparing the sort a read.
template <class C, bool kPacked>
void TreeBuilder::gather_codes(const C* col, uint32_t begin, uint32_t m, uint32_t& mn,
                               uint32_t& mx, uint32_t hdb) {
  const uint32_t* rows = rows_.data() + begin;
  const uint32_t* pk = ppk_.data();
  uint64_t* out = keys_.data();
  uint32_t lo = std::numeric_limits<uint32_t>::max(), hi = 0;
  if (hdb) {
    uint32_t* h0 = radix_cnt_.data();
    uint32_t* h1 = h0 + (uint32_t{1} << hdb);
    const uint32_t mask = (uint32_t{1} << hdb) - 1;
    std::fill(h0, h1 + (uint32_t{1} << hdb), 0u);
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t c = col[rows[i]];
      out[i] = (static_cast<uint64_t>(c) << 32) | (kPacked ? pk[i] : i);
      ++h0[c & mask];
      ++h1[c >> hdb];
      lo = c < lo ? c : lo;
      hi = c > hi ? c : hi;
    }
  } else {
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t c = col[rows[i]];
      out[i] = (static_cast<uint64_t>(c) << 32) | (kPacked ? pk[i] : i);
      lo = c < lo ? c : lo;
      hi = c > hi ? c : hi;
    }
  }
  mn = lo;
  mx = hi;
}

// Two rows with different codes: the single candidate (mn | mx), evaluated with the same
// operations, in the same order, as the counting and sorting scans.
void TreeBuilder::search_pair(uint32_t pos, bool narrow, uint32_t mn, uint32_t mx) {
  const uint32_t c0 = narrow ? ncodes_[0] : static_cast<uint32_t>(keys_[0] >> 32);
  const uint32_t iL = c0 == mn ? 0 : 1;  // the row going left
  const uint64_t NL = pw_[iL], NR = N_ - NL;
  if (NL < mb_ || NR < mb_) return;
  if (P_.classification) {
    const uint64_t wk = NL;
    const uint64_t R = Nk_[pcls_[iL]];
    const uint64_t sumL2 = wk * (0 + wk);
    const uint64_t sumR2 = sumN2_ - wk * (2 * R - wk);
    const double parent = static_cast<double>(sumN2_) / static_cast<double>(N_);
    const double dec = static_cast<double>(sumL2) / static_cast<double>(NL) +
                       static_cast<double>(sumR2) / static_cast<double>(NR) - parent;
    consider(pos, mn, mx, dec);
  } else {
    const double SL = 0.0 + pwy_[iL];
    const double SR = Stot_ - SL;
    const double dec = SL * SL / static_cast<double>(NL) + SR * SR / static_cast<double>(NR);
    consider(pos, mn, mx, dec);
  }
}

void TreeBuilder::search_var(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end) {
  const uint32_t m = end - begin;
  // Narrow columns (few codes for the node's size; the code count bounds the node's
  // range) are counted straight from the column, m > 2.  Otherwise gather 8-byte sort
  // keys (the counting path can read those too).
  // (Not under the forced-sorting test hook, which must sort every column.)
  const uint64_t nc = d_.codes->n_codes[var];
  const bool narrow = P_.split_path != SplitPath::Sorting && xo_.narrow(nc, m);
  if (colkind_[var]) {
    // A factor column (SPEC 11.4), or a numeric column with missing values.
    if (colkind_[var] & 2u) return search_factor(pos, var, begin, m);
    // A column with missing values: the narrow paths with an NA bin (bin nc; the bitmap
    // summary only while nc < 64 words' worth of codes), else the NA-aware keys path.
    // None of the paths further below ever sees an NA code.
    if (narrow && m > 2) {
      PROF_SCOPE(T_COUNTING);
      cur_na_ = static_cast<uint32_t>(nc);
      with_column(*d_.codes, var, [&](auto col) {
        using C = std::remove_const_t<std::remove_pointer_t<decltype(col)>>;
        if (linear_sweep(static_cast<uint32_t>(std::min<uint64_t>(nc, ~0u)), m))
          search_narrow<C, 0, true>(col, pos, begin, m);
        else if (nc < kCountingSmallRange)
          search_narrow<C, 2, true>(col, pos, begin, m);
        else
          search_narrow<C, 1, true>(col, pos, begin, m);
      });
      return;
    }
    return search_var_na(pos, var, begin, m);
  }
#ifdef FRF_XORACLE
  if (m > 2 && P_.split_path == SplitPath::Auto) return xoracle(pos, var, begin, end);
#endif
  if (narrow && m > 2) {
    PROF_SCOPE(T_COUNTING);
    PROF_ADD(N_SEARCH, 1);
    PROF_ADD(RV_ALL, m);
    PROF_ADD(N_COUNTING, 1);
    PROF_ADD(RV_COUNTING, m);
    // Absolute codes: with nc <= kCountingSmallRange (64 words) the bitmap's words fit
    // the one-word summary.
    with_column(*d_.codes, var, [&](auto col) {
      using C = std::remove_const_t<std::remove_pointer_t<decltype(col)>>;
      if (linear_sweep(static_cast<uint32_t>(std::min<uint64_t>(nc, ~0u)), m))
        search_narrow<C, 0>(col, pos, begin, m);
      else if (nc <= kCountingSmallRange)
        search_narrow<C, 2>(col, pos, begin, m);
      else
        search_narrow<C, 1>(col, pos, begin, m);
    });
    return;
  }
  // Columns too wide to count at this node size, in nodes that would take the radix
  // sort: the gather also builds the radix histograms (two digits of hdb bits covering
  // codes 0..nc; nc > 4096 so always two passes).
  // TUNED on arm64 (X925): the gate (kRadixSortMin rows, more than kCountingSmallRange
  // codes) assumes such nodes nearly always sort; crossover timing put the histograms
  // wasted on nodes that then count at 0.05-0.2% of search time.  Re-check on x86.
  uint32_t hdb = 0;
  if (!narrow && m >= kRadixSortMin && nc > kCountingSmallRange && nc < (uint64_t{1} << 22) &&
      P_.split_path != SplitPath::Counting) {
    uint32_t bits = 0;
    while ((nc >> bits) != 0) ++bits;
    hdb = std::max<uint32_t>(8, (bits + 1) / 2);
  }
  uint32_t mn = 0, mx = 0;
  {
    PROF_SCOPE(T_GATHER);
    if (narrow) {
      with_column(*d_.codes, var, [&](auto col) { gather_codes32(col, begin, m, mn, mx); });
    } else if (P_.classification && packed_) {
      with_column(*d_.codes, var, [&](auto col) {
        gather_codes<std::remove_const_t<std::remove_pointer_t<decltype(col)>>, true>(
            col, begin, m, mn, mx, hdb);
      });
    } else {
      with_column(*d_.codes, var, [&](auto col) {
        gather_codes<std::remove_const_t<std::remove_pointer_t<decltype(col)>>, false>(
            col, begin, m, mn, mx, hdb);
      });
    }
  }
  PROF_ADD(N_SEARCH, 1);
  PROF_ADD(RV_ALL, m);
  if (mn == mx) {  // constant in the node: no candidate
    PROF_ADD(N_CONST, 1);
    return;
  }
  if (m == 2) {  // exactly one candidate: no sort, no bins
    search_pair(pos, narrow, mn, mx);
    return;
  }
  const uint32_t range = mx - mn + 1;
  bool counting;
  switch (P_.split_path) {
    case SplitPath::Counting: counting = true; break;
    case SplitPath::Sorting: counting = false; break;
    default: counting = xo_.counting(range, m);
  }
  if (counting) {
    PROF_SCOPE(T_COUNTING);
    PROF_ADD(N_COUNTING, 1);
    PROF_ADD(RV_COUNTING, m);
    if (linear_sweep(range, m)) {
      count_keys<0>(pos, m, mn, range);
    } else if (range <= kCountingSmallRange) {
      count_keys<2>(pos, m, mn, range);
    } else {
      count_keys<1>(pos, m, mn, range);
    }
  } else {
    PROF_ADD(RV_SORTED, m);
    scan_sorted(pos, m, mn, range, hdb);
  }
}

// Gathers the node's keys for one variable with missing values (code == na): the
// non-missing rows' keys (as gather_codes) compacted to keys_[0, m1), the missing rows'
// local indices to na_idx_[0, n_na).  mn / mx over the non-missing codes (mn = na,
// mx = 0 if there are none).  Returns m1.  Branch-free: both destinations are written and
// one cursor advances (the key cursor never passes the read position).
template <class C, bool kPacked>
uint32_t TreeBuilder::gather_codes_na(const C* col, uint32_t begin, uint32_t m, uint32_t na,
                                      uint32_t& mn, uint32_t& mx, uint32_t& n_na) {
  const uint32_t* rows = rows_.data() + begin;
  const uint32_t* pk = ppk_.data();
  uint64_t* out = keys_.data();
  uint32_t* nai = na_idx_.data();
  uint32_t l = 0, t = 0;
  uint32_t lo = std::numeric_limits<uint32_t>::max(), hi = 0;
  for (uint32_t i = 0; i < m; ++i) {
    const uint32_t c = col[rows[i]];
    const uint32_t miss = c == na;
    out[l] = (static_cast<uint64_t>(c) << 32) | (kPacked ? pk[i] : i);
    nai[t] = i;
    l += 1 - miss;
    t += miss;
    lo = c < lo ? c : lo;  // the NA code is above every other code
    const uint32_t cv = miss ? 0 : c;
    hi = cv > hi ? cv : hi;
  }
  mn = lo;
  mx = hi;
  n_na = t;
  return l;
}

// The missing rows' totals (na_idx_[0, n_na)), in row order.
void TreeBuilder::na_stats(uint32_t n_na) {
  const uint32_t* nai = na_idx_.data();
  uint64_t W = 0;
  if (P_.classification) {
    std::fill(naA_.begin(), naA_.end(), 0);
    for (uint32_t q = 0; q < n_na; ++q) {
      const uint32_t i = nai[q];
      naA_[pcls_[i]] += pw_[i];
      W += pw_[i];
    }
    uint64_t a2 = 0, dot = 0;
    for (uint32_t k = 0; k < K_; ++k) {
      a2 += naA_[k] * naA_[k];
      dot += Nk_[k] * naA_[k];
    }
    naA2_ = a2;
    naDot_ = dot;
  } else {
    double S = 0.0;
    for (uint32_t q = 0; q < n_na; ++q) {
      const uint32_t i = nai[q];
      W += pw_[i];
      S += pwy_[i];
    }
    naS_ = S;
  }
  naW_ = W;
}

// The NA-only candidate (SPEC 11.3): every non-missing row LEFT, every missing row RIGHT.
// Last in the variable's canonical order.  Stored as (nc - 1, nc).
void TreeBuilder::consider_na_only(uint32_t pos, uint32_t nc) {
  const uint64_t NR = naW_, NL = N_ - naW_;
  if (NL < mb_ || NR < mb_) return;
  double dec;
  if (P_.classification) {
    uint64_t l2 = 0;
    for (uint32_t k = 0; k < K_; ++k) {
      const uint64_t L = Nk_[k] - naA_[k];
      l2 += L * L;
    }
    const double parent = static_cast<double>(sumN2_) / static_cast<double>(N_);
    dec = static_cast<double>(l2) / static_cast<double>(NL) +
          static_cast<double>(naA2_) / static_cast<double>(NR) - parent;
  } else {
    const double SR = naS_;
    const double SL = Stot_ - SR;
    dec = SL * SL / static_cast<double>(NL) + SR * SR / static_cast<double>(NR);
  }
  consider(pos, nc - 1, nc, dec, kNaOnly);
}

// The NA bin of a narrow classification scatter (cc = its K class counts): the missing
// rows' totals, as na_stats; the bin is cleared.
void TreeBuilder::na_bin_cls(uint32_t* cc) {
  uint64_t W = 0, a2 = 0, dot = 0;
  for (uint32_t k = 0; k < K_; ++k) {
    const uint64_t a = cc[k];
    naA_[k] = a;
    W += a;
    a2 += a * a;
    dot += Nk_[k] * a;
    cc[k] = 0;
  }
  naW_ = W;
  naA2_ = a2;
  naDot_ = dot;
}

// The NA-left candidate at threshold (a, b) of a counting sweep (same arithmetic as the
// sorted scan's): left = the non-missing left rows (L, NL) plus the missing rows.
inline void TreeBuilder::consider_na_left_cls(uint32_t pos, uint32_t a, uint32_t b,
                                              const uint64_t* L, uint32_t K, uint64_t NL,
                                              uint64_t sumL2, uint64_t sumR2, double parent) {
  const uint64_t NLa = NL + naW_, NRa = N_ - NLa;
  if (NLa < mb_ || NRa < mb_) return;
  uint64_t D = 0;
  for (uint32_t k = 0; k < K; ++k) D += L[k] * naA_[k];
  const uint64_t L2a = sumL2 + 2 * D + naA2_, R2a = sumR2 - 2 * (naDot_ - D) + naA2_;
  if (cls_cannot_win(L2a, R2a, NLa, NRa, parent, best_ - tol_)) return;
  const double dec = static_cast<double>(L2a) / static_cast<double>(NLa) +
                     static_cast<double>(R2a) / static_cast<double>(NRa) - parent;
  consider(pos, a, b, dec, kNaLeft);
}
inline void TreeBuilder::consider_na_left_reg(uint32_t pos, uint32_t a, uint32_t b, uint64_t NL,
                                              double SL) {
  const uint64_t NLa = NL + naW_, NRa = N_ - NLa;
  if (NLa < mb_ || NRa < mb_) return;
  const double SLa = SL + naS_;
  const double SRa = Stot_ - SLa;
  if (reg_cannot_win(SLa, SRa, NLa, NRa, best_ - tol_)) return;
  consider(pos, a, b, SLa * SLa / static_cast<double>(NLa) + SRa * SRa / static_cast<double>(NRa),
           kNaLeft);
}

// Variable with missing values in the training set (SPEC 11.3).  W_NA = 0 in the node:
// exactly the section-5 candidates, by the keys path (counting or sorting).  W_NA > 0:
// the non-missing rows sorted, each threshold scanned with the missing rows LEFT then
// RIGHT, then the NA-only candidate.  The scans use the node totals (N_, Nk_, Stot_), so
// the side opposite the non-missing left rows already holds the missing rows: that is the
// NA-right candidate.
void TreeBuilder::search_var_na(uint32_t pos, uint32_t var, uint32_t begin, uint32_t m) {
  const uint32_t nc = d_.codes->n_codes[var];
  uint32_t mn = 0, mx = 0, n_na = 0, m1 = 0;
  {
    PROF_SCOPE(T_GATHER);
    if (P_.classification && packed_) {
      with_column(*d_.codes, var, [&](auto col) {
        m1 = gather_codes_na<std::remove_const_t<std::remove_pointer_t<decltype(col)>>, true>(
            col, begin, m, nc, mn, mx, n_na);
      });
    } else {
      with_column(*d_.codes, var, [&](auto col) {
        m1 = gather_codes_na<std::remove_const_t<std::remove_pointer_t<decltype(col)>>, false>(
            col, begin, m, nc, mn, mx, n_na);
      });
    }
  }
  PROF_ADD(N_SEARCH, 1);
  PROF_ADD(RV_ALL, m);
  if (n_na == 0) {  // no missing row here: keys_ is exactly gather_codes' (section 5)
    if (mn == mx) {
      PROF_ADD(N_CONST, 1);
      return;
    }
    if (m == 2) {
      search_pair(pos, false, mn, mx);
      return;
    }
    const uint32_t range = mx - mn + 1;
    bool counting;
    switch (P_.split_path) {
      case SplitPath::Counting: counting = true; break;
      case SplitPath::Sorting: counting = false; break;
      default: counting = xo_.counting(range, m);
    }
    if (counting) {
      PROF_SCOPE(T_COUNTING);
      if (linear_sweep(range, m))
        count_keys<0>(pos, m, mn, range);
      else if (range <= kCountingSmallRange)
        count_keys<2>(pos, m, mn, range);
      else
        count_keys<1>(pos, m, mn, range);
    } else {
      scan_sorted<false>(pos, m, mn, range, 0);
    }
    return;
  }
  if (m1 == 0) return;  // q = 0: every row missing, no candidate
  na_stats(n_na);
  if (mn != mx) scan_sorted<true>(pos, m1, mn, mx - mn + 1, 0);
  consider_na_only(pos, nc);
}

#ifdef FRF_XORACLE
// DEV ONLY (never built by default): times every path of one variable search from the
// same state and tabulates the costs by (task, half-octave of m, of n_codes, of range).
namespace xo {
inline uint64_t now() {
#if defined(__aarch64__)
  uint64_t v;
  __asm__ volatile("isb; mrs %0, cntvct_el0" : "=r"(v));
  return v;
#else
  return static_cast<uint64_t>(std::chrono::duration_cast<std::chrono::nanoseconds>(
      std::chrono::steady_clock::now().time_since_epoch()).count());
#endif
}
constexpr int B = 48;
constexpr int NP = 5;  // narrow, keys+count, keys(hdb)+sort, keys+sort(no hdb), keys(hdb)+count
struct Cell { double t[NP]; double chosen; uint64_t n, nhdb; };
inline Cell tab[3][36][B][B];
inline uint64_t mismatches = 0, calls = 0;
inline int hb(uint64_t x) { return std::min(B - 1, static_cast<int>(std::floor(2.0 * std::log2(static_cast<double>(x))))); }
struct Dumper {
  ~Dumper() {
    const char* f = std::getenv("FRF_XORACLE_OUT");
    if (!f || calls == 0) return;
    FILE* o = std::fopen(f, "w");
    if (!o) return;
    std::fprintf(o, "task\tlm\tlnc\tlr\tn\tnhdb\tt_narrow\tt_kcount\tt_ksort\tt_ksort_nohdb\tt_kcount_hdb\tt_chosen\n");
    for (int a = 0; a < 3; ++a) for (int b = 0; b < 36; ++b) for (int c = 0; c < B; ++c)
      for (int d = 0; d < B; ++d) {
        const Cell& z = tab[a][b][c][d];
        if (!z.n) continue;
        std::fprintf(o, "%d\t%d\t%d\t%d\t%llu\t%llu\t%.0f\t%.0f\t%.0f\t%.0f\t%.0f\t%.0f\n", a, b, c, d,
                     (unsigned long long)z.n, (unsigned long long)z.nhdb, z.t[0], z.t[1], z.t[2], z.t[3], z.t[4], z.chosen);
      }
    std::fprintf(o, "# calls %llu mismatches %llu\n", (unsigned long long)calls, (unsigned long long)mismatches);
    std::fclose(o);
  }
};
inline Dumper dumper;
}  // namespace xo

void TreeBuilder::xoracle(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end) {
  const uint32_t m = end - begin;
  const uint64_t nc = d_.codes->n_codes[var];
  const bool narrow = xo_.narrow(nc, m);
  uint32_t hdb = 0;
  if (m >= kRadixSortMin && nc > kCountingSmallRange && nc < (uint64_t{1} << 22)) {
    uint32_t bits = 0;
    while ((nc >> bits) != 0) ++bits;
    hdb = std::max<uint32_t>(8, (bits + 1) / 2);
  }
  const double best0 = best_;
  xo_c0_ = cands_;
  double t[xo::NP] = {0, 0, 0, 0, 0};
  uint32_t mn = 0, mx = 0;
  bool first = true;
  const auto gather = [&](uint32_t h) {
    if (P_.classification && packed_) {
      with_column(*d_.codes, var, [&](auto col) {
        gather_codes<std::remove_const_t<std::remove_pointer_t<decltype(col)>>, true>(col, begin, m, mn, mx, h);
      });
    } else {
      with_column(*d_.codes, var, [&](auto col) {
        gather_codes<std::remove_const_t<std::remove_pointer_t<decltype(col)>>, false>(col, begin, m, mn, mx, h);
      });
    }
  };
  const auto count = [&]() {
    const uint32_t range = mx - mn + 1;
    if (linear_sweep(range, m)) count_keys<0>(pos, m, mn, range);
    else if (range <= kCountingSmallRange) count_keys<2>(pos, m, mn, range);
    else count_keys<1>(pos, m, mn, range);
  };
  const auto run = [&](int path) {
    best_ = best0;
    cands_ = xo_c0_;
    const uint64_t t0 = xo::now();
    switch (path) {
      case 0:
        with_column(*d_.codes, var, [&](auto col) {
          using C = std::remove_const_t<std::remove_pointer_t<decltype(col)>>;
          if (linear_sweep(static_cast<uint32_t>(std::min<uint64_t>(nc, ~0u)), m)) search_narrow<C, 0>(col, pos, begin, m);
          else if (nc <= kCountingSmallRange) search_narrow<C, 2>(col, pos, begin, m);
          else search_narrow<C, 1>(col, pos, begin, m);
        });
        break;
      case 1: gather(0); if (mn != mx) count(); break;
      case 2: gather(hdb); if (mn != mx) scan_sorted(pos, m, mn, mx - mn + 1, hdb); break;
      case 3: gather(0); if (mn != mx) scan_sorted(pos, m, mn, mx - mn + 1, 0); break;
      case 4: gather(hdb); if (mn != mx) count(); break;
    }
    t[path] = static_cast<double>(xo::now() - t0);
    if (first) {
      xo_c1_ = cands_;
      first = false;
    } else {
      bool same = xo_c1_.size() == cands_.size();
      for (size_t i = 0; same && i < cands_.size(); ++i)
        same = cands_[i].pos == xo_c1_[i].pos && cands_[i].a == xo_c1_[i].a &&
               cands_[i].b == xo_c1_[i].b && cands_[i].decrease == xo_c1_[i].decrease;
      if (!same) ++xo::mismatches;
    }
  };
  static uint64_t rs = 0x9E3779B97F4A7C15ull;
  const int np = hdb ? 5 : 3;
  int ord[5] = {0, 1, 2, 3, 4};
  for (int k = np - 1; k > 0; --k) {  // random order: no path always follows the same one
    rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17;
    std::swap(ord[k], ord[rs % static_cast<uint64_t>(k + 1)]);
  }
  for (int k = 0; k < np; ++k) run(ord[k]);
  ++xo::calls;
  if (!hdb) { t[3] = t[2]; t[4] = t[1]; }
  const uint32_t range = mn == mx ? 1 : mx - mn + 1;
  const bool counting = xo_.counting(range, m);
  const double chosen = narrow ? t[0] : (mn == mx ? t[2] : counting ? t[4] : t[2]);
  const int task = !P_.classification ? 0 : K_ <= 5 ? 1 : 2;
  xo::Cell& z = xo::tab[task][std::min(35, xo::hb(m))][xo::hb(nc)][xo::hb(range)];
  for (int k = 0; k < xo::NP; ++k) z.t[k] += t[k];
  z.chosen += chosen;
  ++z.n;
  z.nhdb += hdb != 0;
}
#endif

// Iterates the occupied bins of [lo, hi] in ascending order.  kMode 0: a linear check
// of the bin weights (small dense ranges); 1: the occupancy bitmap, word by word; 2: the
// bitmap through a one-word summary of its non-empty words (word indices < 64), so empty
// words cost nothing.  Bitmap words are cleared as they are read; only bins in [lo, hi]
// can have bits set.
template <int kMode>
struct OccupiedCodes {
  const uint64_t* bw;
  uint64_t* occ;
  uint32_t pos;       // linear: next bin; bitmap: next word / summary: current word
  uint32_t end;       // linear: hi + 1; bitmap: last word + 1
  uint64_t summ;      // summary: non-empty words not yet read
  uint64_t bits = 0;  // bitmap: remaining bits of the current word

  OccupiedCodes(const uint64_t* bw_, uint64_t* occ_, uint32_t lo, uint32_t hi, uint64_t summ_)
      : bw(bw_), occ(occ_), pos(kMode ? lo >> 6 : lo), end(kMode ? (hi >> 6) + 1 : hi + 1),
        summ(summ_) {}

  inline bool next(uint32_t& c) {
    if (kMode == 2) {
      while (bits == 0) {
        if (summ == 0) return false;
        pos = static_cast<uint32_t>(__builtin_ctzll(summ));
        summ &= summ - 1;
        bits = occ[pos];
        occ[pos] = 0;
      }
      c = (pos << 6) + static_cast<uint32_t>(__builtin_ctzll(bits));
      bits &= bits - 1;
      return true;
    }
    if (kMode == 1) {
      while (bits == 0) {
        if (pos >= end) return false;
        bits = occ[pos];
        occ[pos] = 0;
        ++pos;
      }
      c = ((pos - 1) << 6) + static_cast<uint32_t>(__builtin_ctzll(bits));
      bits &= bits - 1;
      return true;
    }
    while (pos < end) {
      if (bw[pos] != 0) {
        c = pos++;
        return true;
      }
      ++pos;
    }
    return false;
  }
};

// Classification sweep over the occupied bins lo..hi (code = bin + base), templated on
// the number of classes (KT = 0: runtime K).  With a fixed K the bin stride is constant
// and the per-bin class loop is unrolled and branch-free (an empty class adds zero).
// Leaves the bins and the bitmap zeroed.
template <int kMode, uint32_t KT, bool kNA>
void TreeBuilder::sweep_cls(uint32_t pos, uint32_t base, uint32_t lo, uint32_t hi,
                            uint64_t summ) {
  const uint64_t mb = mb_;
  uint64_t* bw = bin_w_.data();
  uint32_t* cnt = bin_cnt_.data();
  const uint32_t K = KT ? KT : K_;
  uint64_t NL = 0;
  uint32_t prev = 0;
  bool have = false;
  uint64_t Lfix[KT ? KT : 1] = {};
  uint64_t Nfix[KT ? KT : 1] = {};
  if (KT)
    for (uint32_t k = 0; k < K; ++k) Nfix[k] = Nk_[k];
  else
    std::fill(Lk_.begin(), Lk_.end(), 0);
  uint64_t* Lk = KT ? Lfix : Lk_.data();
  const uint64_t* Nk = KT ? Nfix : Nk_.data();
  uint64_t sumL2 = 0, sumR2 = sumN2_;
  const double parent = static_cast<double>(sumN2_) / static_cast<double>(N_);
  OccupiedCodes<kMode> it(bw, occ_.data(), lo, hi, summ);
  uint32_t c;
  while (it.next(c)) {
    const uint64_t wc = bw[c];
    if (have) {
      if constexpr (kNA) consider_na_left_cls(pos, prev + base, c + base, Lk, K, NL, sumL2,
                                               sumR2, parent);
      const uint64_t NR = N_ - NL;
      if (NL >= mb && NR >= mb &&
          !cls_cannot_win(sumL2, sumR2, NL, NR, parent, best_ - tol_)) {
        const double dec = static_cast<double>(sumL2) / static_cast<double>(NL) +
                           static_cast<double>(sumR2) / static_cast<double>(NR) - parent;
        consider(pos, prev + base, c + base, dec, kNA ? kNaRight : kNaDefault);
      }
    }
    uint32_t* cc = cnt + static_cast<size_t>(c) * K;
    for (uint32_t k = 0; k < K; ++k) {
      const uint64_t wk = cc[k];
      if (!KT && wk == 0) continue;
      const uint64_t L = Lk[k], R = Nk[k] - L;
      sumL2 += wk * (2 * L + wk);
      sumR2 -= wk * (2 * R - wk);
      Lk[k] = L + wk;
      cc[k] = 0;
    }
    NL += wc;
    bw[c] = 0;
    prev = c;
    have = true;
  }
}

// Regression sweep over the occupied bins lo..hi (code = bin + base).  Leaves the bins
// and the bitmap zeroed.
template <int kMode, bool kNA>
void TreeBuilder::sweep_reg(uint32_t pos, uint32_t base, uint32_t lo, uint32_t hi,
                            uint64_t summ) {
  const uint64_t mb = mb_;
  uint64_t* bw = bin_w_.data();
  double* bs = bin_s_.data();
  uint64_t NL = 0;
  uint32_t prev = 0;
  bool have = false;
  double SL = 0.0;
  OccupiedCodes<kMode> it(bw, occ_.data(), lo, hi, summ);
  uint32_t c;
  while (it.next(c)) {
    if (have) {
      if constexpr (kNA) consider_na_left_reg(pos, prev + base, c + base, NL, SL);
      const uint64_t NR = N_ - NL;
      const double SR = Stot_ - SL;
      if (NL >= mb && NR >= mb && !reg_cannot_win(SL, SR, NL, NR, best_ - tol_)) {
        const double dec =
            SL * SL / static_cast<double>(NL) + SR * SR / static_cast<double>(NR);
        consider(pos, prev + base, c + base, dec, kNA ? kNaRight : kNaDefault);
      }
    }
    NL += bw[c];
    SL += bs[c];
    bw[c] = 0;
    bs[c] = 0.0;
    prev = c;
    have = true;
  }
}

// Counting from the sort keys (columns with too many codes to be sure to count): scatter
// the rows into bins by code - mn (row order within a bin), then sweep.
template <int kMode, uint32_t KT>
void TreeBuilder::count_keys_cls(uint32_t pos, uint32_t m, uint32_t mn, uint32_t range) {
  const uint64_t* keys = keys_.data();
  const uint32_t* pw = pw_.data();
  const uint32_t* pc = pcls_.data();
  uint64_t* bw = bin_w_.data();
  uint32_t* cnt = bin_cnt_.data();
  uint64_t* occ = occ_.data();
  const uint32_t K = KT ? KT : K_;
  uint64_t summ = 0;  // kMode 2: non-empty bitmap words
  for (uint32_t i = 0; i < m; ++i) {
    const size_t c = static_cast<uint32_t>(keys[i] >> 32) - mn;
    bw[c] += pw[i];
    cnt[c * K + pc[i]] += pw[i];
    if (kMode) occ[c >> 6] |= uint64_t{1} << (c & 63);
    if (kMode == 2) summ |= uint64_t{1} << (c >> 6);
  }
  sweep_cls<kMode, KT>(pos, mn, 0, range - 1, summ);
}

template <int kMode>
void TreeBuilder::count_keys(uint32_t pos, uint32_t m, uint32_t mn, uint32_t range) {
  if (P_.classification) {
    switch (K_) {
      case 2: count_keys_cls<kMode, 2>(pos, m, mn, range); return;
      case 3: count_keys_cls<kMode, 3>(pos, m, mn, range); return;
      case 4: count_keys_cls<kMode, 4>(pos, m, mn, range); return;
      case 5: count_keys_cls<kMode, 5>(pos, m, mn, range); return;
      default: count_keys_cls<kMode, 0>(pos, m, mn, range); return;
    }
  }
  const uint64_t* keys = keys_.data();
  const uint32_t* pw = pw_.data();
  const double* py = pwy_.data();
  uint64_t* bw = bin_w_.data();
  double* bs = bin_s_.data();
  uint64_t* occ = occ_.data();
  uint64_t summ = 0;  // kMode 2: non-empty bitmap words
  for (uint32_t i = 0; i < m; ++i) {
    const uint32_t c = static_cast<uint32_t>(keys[i] >> 32) - mn;
    bw[c] += pw[i];
    bs[c] += py[i];
    if (kMode) occ[c >> 6] |= uint64_t{1} << (c & 63);
    if (kMode == 2) summ |= uint64_t{1} << (c >> 6);
  }
  sweep_reg<kMode>(pos, mn, 0, range - 1, summ);
}

// Narrow columns (certain to count), m > 2: one pass reads each row's code straight from
// the column and scatters it into bins indexed by the code itself, tracking min and max
// (no code buffer).  The bitmap is kept unless the column's code count already makes the
// range dense enough for the linear sweep.  Same row order, so the same sums as the
// gather-then-count path.
template <class C, int kMode, uint32_t KT, bool kNA>
void TreeBuilder::narrow_cls(const C* col, uint32_t pos, uint32_t begin, uint32_t m) {
  const uint32_t* rows = rows_.data() + begin;
  const uint32_t* pw = pw_.data();
  const uint32_t* pc = pcls_.data();
  uint64_t* bw = bin_w_.data();
  uint32_t* cnt = bin_cnt_.data();
  uint64_t* occ = occ_.data();
  const uint32_t K = KT ? KT : K_;
  uint32_t lo = std::numeric_limits<uint32_t>::max(), hi = 0;
  uint64_t summ = 0;  // kMode 2: non-empty bitmap words
  for (uint32_t i = 0; i < m; ++i) {
    const uint32_t c = col[rows[i]];
    lo = c < lo ? c : lo;
    hi = c > hi ? c : hi;
    bw[c] += pw[i];
    cnt[static_cast<size_t>(c) * K + pc[i]] += pw[i];
    if (kMode) occ[c >> 6] |= uint64_t{1} << (c & 63);
    if (kMode == 2) summ |= uint64_t{1} << (c >> 6);
  }
  if (lo == hi) {  // constant in the node: no candidate
    PROF_ADD(N_CONST, 1);
    bw[lo] = 0;
    std::fill(cnt + static_cast<size_t>(lo) * K, cnt + static_cast<size_t>(lo + 1) * K, 0u);
    if (kMode) occ[lo >> 6] = 0;
    return;
  }
  if constexpr (kNA) {
    if (hi == cur_na_) {  // missing rows in the node (and lo < hi: q >= 1)
      na_bin_cls(cnt + static_cast<size_t>(hi) * K);
      bw[hi] = 0;
      if (kMode) occ[hi >> 6] &= ~(uint64_t{1} << (hi & 63));
      sweep_cls<kMode, KT, true>(pos, 0, lo, hi - 1, summ);
      consider_na_only(pos, cur_na_);
      return;
    }
  }
  sweep_cls<kMode, KT>(pos, 0, lo, hi, summ);
}

// Dense narrow column (linear sweep), fixed K: the bin weight is the sum of its class
// counts, so the scatter keeps no separate weight bin (with few codes, that bin's
// read-modify-writes chain through memory).  Otherwise as narrow_cls + sweep_cls.
template <class C, uint32_t KT, bool kNA>
void TreeBuilder::narrow_dense_cls(const C* col, uint32_t pos, uint32_t begin, uint32_t m) {
  const uint32_t* rows = rows_.data() + begin;
  const uint32_t* pw = pw_.data();
  const uint32_t* pc = pcls_.data();
  uint32_t* cnt = bin_cnt_.data();
  uint32_t lo = std::numeric_limits<uint32_t>::max(), hi = 0;
  for (uint32_t i = 0; i < m; ++i) {
    const uint32_t c = col[rows[i]];
    lo = c < lo ? c : lo;
    hi = c > hi ? c : hi;
    cnt[static_cast<size_t>(c) * KT + pc[i]] += pw[i];
  }
  if (lo == hi) {  // constant in the node: no candidate
    PROF_ADD(N_CONST, 1);
    std::fill(cnt + static_cast<size_t>(lo) * KT, cnt + static_cast<size_t>(lo + 1) * KT, 0u);
    return;
  }
  bool na_rows = false;
  if constexpr (kNA) {
    if (hi == cur_na_) {  // missing rows in the node (and lo < hi: q >= 1)
      na_bin_cls(cnt + static_cast<size_t>(hi) * KT);
      --hi;
      na_rows = true;
    }
  }
  const uint64_t mb = mb_;
  uint64_t NL = 0;
  uint32_t prev = 0;
  bool have = false;
  uint64_t Lk[KT] = {};
  uint64_t Nk[KT];
  for (uint32_t k = 0; k < KT; ++k) Nk[k] = Nk_[k];
  uint64_t sumL2 = 0, sumR2 = sumN2_;
  const double parent = static_cast<double>(sumN2_) / static_cast<double>(N_);
  for (uint32_t c = lo; c <= hi; ++c) {
    uint32_t* cc = cnt + static_cast<size_t>(c) * KT;
    uint64_t wc = 0;
    for (uint32_t k = 0; k < KT; ++k) wc += cc[k];
    if (wc == 0) continue;
    if (have) {
      if (kNA && na_rows) consider_na_left_cls(pos, prev, c, Lk, KT, NL, sumL2, sumR2, parent);
      const uint64_t NR = N_ - NL;
      if (NL >= mb && NR >= mb &&
          !cls_cannot_win(sumL2, sumR2, NL, NR, parent, best_ - tol_)) {
        const double dec = static_cast<double>(sumL2) / static_cast<double>(NL) +
                           static_cast<double>(sumR2) / static_cast<double>(NR) - parent;
        consider(pos, prev, c, dec, kNA && na_rows ? kNaRight : kNaDefault);
      }
    }
    for (uint32_t k = 0; k < KT; ++k) {
      const uint64_t wk = cc[k];
      const uint64_t L = Lk[k], R = Nk[k] - L;
      sumL2 += wk * (2 * L + wk);
      sumR2 -= wk * (2 * R - wk);
      Lk[k] = L + wk;
      cc[k] = 0;
    }
    NL += wc;
    prev = c;
    have = true;
  }
  if (kNA && na_rows) consider_na_only(pos, cur_na_);
}

template <class C, int kMode, bool kNA>
void TreeBuilder::narrow_reg(const C* col, uint32_t pos, uint32_t begin, uint32_t m) {
  const uint32_t* rows = rows_.data() + begin;
  const uint32_t* pw = pw_.data();
  const double* py = pwy_.data();
  uint64_t* bw = bin_w_.data();
  double* bs = bin_s_.data();
  uint64_t* occ = occ_.data();
  uint32_t lo = std::numeric_limits<uint32_t>::max(), hi = 0;
  uint64_t summ = 0;  // kMode 2: non-empty bitmap words
  for (uint32_t i = 0; i < m; ++i) {
    const uint32_t c = col[rows[i]];
    lo = c < lo ? c : lo;
    hi = c > hi ? c : hi;
    bw[c] += pw[i];
    bs[c] += py[i];
    if (kMode) occ[c >> 6] |= uint64_t{1} << (c & 63);
    if (kMode == 2) summ |= uint64_t{1} << (c >> 6);
  }
  if (lo == hi) {
    PROF_ADD(N_CONST, 1);
    bw[lo] = 0;
    bs[lo] = 0.0;
    if (kMode) occ[lo >> 6] = 0;
    return;
  }
  if constexpr (kNA) {
    if (hi == cur_na_) {  // missing rows in the node (and lo < hi: q >= 1)
      naW_ = bw[hi];
      naS_ = bs[hi];
      bw[hi] = 0;
      bs[hi] = 0.0;
      if (kMode) occ[hi >> 6] &= ~(uint64_t{1} << (hi & 63));
      sweep_reg<kMode, true>(pos, 0, lo, hi - 1, summ);
      consider_na_only(pos, cur_na_);
      return;
    }
  }
  sweep_reg<kMode>(pos, 0, lo, hi, summ);
}

template <class C, int kMode, bool kNA>
void TreeBuilder::search_narrow(const C* col, uint32_t pos, uint32_t begin, uint32_t m) {
  if (!P_.classification) return narrow_reg<C, kMode, kNA>(col, pos, begin, m);
  if (kMode == 0) switch (K_) {
      case 2: return narrow_dense_cls<C, 2, kNA>(col, pos, begin, m);
      case 3: return narrow_dense_cls<C, 3, kNA>(col, pos, begin, m);
      case 4: return narrow_dense_cls<C, 4, kNA>(col, pos, begin, m);
      case 5: return narrow_dense_cls<C, 5, kNA>(col, pos, begin, m);
      default: break;
    }
  switch (K_) {
    case 2: return narrow_cls<C, kMode, 2, kNA>(col, pos, begin, m);
    case 3: return narrow_cls<C, kMode, 3, kNA>(col, pos, begin, m);
    case 4: return narrow_cls<C, kMode, 4, kNA>(col, pos, begin, m);
    case 5: return narrow_cls<C, kMode, 5, kNA>(col, pos, begin, m);
    default: return narrow_cls<C, kMode, 0, kNA>(col, pos, begin, m);
  }
}

// One stable pass into about m buckets by the top bits of (code - min), then an
// insertion sort over the whole (nearly sorted) array.  The result is the exact
// full-key order, so it matches every other sort.  Returns the sorted array, or
// nullptr (keys untouched) when some bucket holds more than kBucketMaxLoad keys
// (clustered codes), where the caller falls back to another sort.
uint64_t* TreeBuilder::bucket_sort(uint64_t* keys, uint32_t m, uint32_t mn, uint32_t range) {
  uint32_t lb = 0;
  while ((uint32_t{1} << lb) < m) ++lb;
  uint32_t rbits = 0;
  while (rbits < 32 && ((range - 1) >> rbits) != 0) ++rbits;
  const uint32_t shift = rbits > lb ? rbits - lb : 0;
  const uint32_t nb = ((range - 1) >> shift) + 1;
  uint32_t* cnt = bucket_cnt_.data();
  std::fill(cnt, cnt + nb + 1, 0u);
  for (uint32_t i = 0; i < m; ++i) ++cnt[((static_cast<uint32_t>(keys[i] >> 32) - mn) >> shift) + 1];
  uint32_t load = 0;
  for (uint32_t b = 1; b <= nb; ++b) {
    load = std::max(load, cnt[b]);
    cnt[b] += cnt[b - 1];
  }
  if (load > kBucketMaxLoad) return nullptr;
  uint64_t* out = keys2_.data();
  for (uint32_t i = 0; i < m; ++i)
    out[cnt[(static_cast<uint32_t>(keys[i] >> 32) - mn) >> shift]++] = keys[i];
  for (uint32_t i = 1; i < m; ++i) {
    const uint64_t v = out[i];
    uint32_t j = i;
    while (j > 0 && out[j - 1] > v) {
      out[j] = out[j - 1];
      --j;
    }
    out[j] = v;
  }
  return out;
}

// LSD radix sort of keys[0..m) on the bits of code - mn (keys start in local-index order,
// so a stable sort on the code bits alone gives the full-key order).  Digits of db bits,
// passes = ceil(bits / 11), db = max(8, ceil(bits / passes)) (e.g. 17 bits: 2 x 9).
// Histograms are exclusive prefix sums kept in a register (no store-to-load chain).  Two
// passes (12-22 bits, the common case) read the keys once for both histograms, and the
// second histogram has only 2^(bits - db) bins.  Returns the sorted array (keys or keys2_).
uint64_t* TreeBuilder::radix_sort(uint64_t* keys, uint32_t m, uint32_t mn, uint32_t range) {
  uint32_t bits = 0;
  while (bits < 32 && ((range - 1) >> bits) != 0) ++bits;
  uint32_t passes = (bits + 10) / 11;
  uint32_t db = std::max<uint32_t>(8, (bits + passes - 1) / passes);
  // A small node with a 9-11-bit range: one pass would clear and prefix-sum 2^bits bins
  // for a few hundred keys; two passes of about bits / 2 bits each cost less.
  if (passes == 1 && (uint64_t{1} << bits) > uint64_t{kRadixBinsPerKey} * m) {
    passes = 2;
    db = (bits + 1) / 2;
  }
  const uint32_t nb = uint32_t{1} << db;
  const uint32_t mask = nb - 1;
  uint32_t* c = radix_cnt_.data();
  uint64_t* src = keys;
  uint64_t* dst = keys2_.data();
  const auto prefix = [](uint32_t* h, uint32_t n) {
    uint32_t s = 0;
    for (uint32_t b = 0; b < n; ++b) {
      const uint32_t t = h[b];
      h[b] = s;
      s += t;
    }
  };
  if (passes == 2) {
    const uint32_t nb1 = uint32_t{1} << (bits - db);
    uint32_t* c0 = c;
    uint32_t* c1 = c + nb;
    std::fill(c, c + nb + nb1, 0u);
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t d = static_cast<uint32_t>(src[i] >> 32) - mn;
      ++c0[d & mask];
      ++c1[d >> db];
    }
    prefix(c0, nb);
    prefix(c1, nb1);
    for (uint32_t i = 0; i < m; ++i)
      dst[c0[(static_cast<uint32_t>(src[i] >> 32) - mn) & mask]++] = src[i];
    for (uint32_t i = 0; i < m; ++i)
      src[c1[(static_cast<uint32_t>(dst[i] >> 32) - mn) >> db]++] = dst[i];
    return src;
  }
  for (uint32_t shift = 0; shift < bits; shift += db) {
    std::fill(c, c + nb, 0u);
    for (uint32_t i = 0; i < m; ++i)
      ++c[((static_cast<uint32_t>(src[i] >> 32) - mn) >> shift) & mask];
    prefix(c, nb);
    for (uint32_t i = 0; i < m; ++i)
      dst[c[((static_cast<uint32_t>(src[i] >> 32) - mn) >> shift) & mask]++] = src[i];
    std::swap(src, dst);
  }
  return src;
}

// Radix sort with both histograms already built by the gather (hdb > 0): absolute code
// digits code & (2^hdb - 1), then code >> hdb.  When every code shares its high digit
// one pass on the low digit suffices.
uint64_t* TreeBuilder::radix_sort_fused(uint64_t* keys, uint32_t m, uint32_t mn, uint32_t mx,
                                        uint32_t hdb) {
  const uint32_t nb = uint32_t{1} << hdb;
  const uint32_t mask = nb - 1;
  uint32_t* c0 = radix_cnt_.data();
  uint32_t* c1 = c0 + nb;
  const auto prefix = [](uint32_t* h, uint32_t lo, uint32_t hi) {
    uint32_t s = 0;
    for (uint32_t b = lo; b <= hi; ++b) {
      const uint32_t t = h[b];
      h[b] = s;
      s += t;
    }
  };
  uint64_t* dst = keys2_.data();
  if ((mn >> hdb) == (mx >> hdb)) {
    prefix(c0, mn & mask, mx & mask);
    for (uint32_t i = 0; i < m; ++i) dst[c0[static_cast<uint32_t>(keys[i] >> 32) & mask]++] = keys[i];
    return dst;
  }
  prefix(c0, 0, mask);
  prefix(c1, mn >> hdb, mx >> hdb);
  for (uint32_t i = 0; i < m; ++i) dst[c0[static_cast<uint32_t>(keys[i] >> 32) & mask]++] = keys[i];
  for (uint32_t i = 0; i < m; ++i) keys[c1[static_cast<uint32_t>(dst[i] >> 32) >> hdb]++] = dst[i];
  return keys;
}

template <bool kNA>
void TreeBuilder::scan_sorted(uint32_t pos, uint32_t m, uint32_t mn, uint32_t range,
                              uint32_t hdb) {
  uint64_t* keys = keys_.data();  // code << 32 | low, built by gather_codes
  PROF_ONLY(const uint64_t prof_t0 = ::frf::prof::now_ns(); int prof_kind = 0;)
  if (m <= kInsertionSortMax) {
    PROF_ONLY(prof_kind = ::frf::prof::T_SORT_INS; PROF_ADD(N_INS, 1);)
    // Rank sort: key i goes to #{j : k_j < k_i} + #{j < i : k_j == k_i} (equal keys
    // keep their order; they are identical anyway).  Branch-free, m^2 compares.
    uint64_t* out = keys2_.data();
    for (uint32_t i = 0; i < m; ++i) {
      const uint64_t v = keys[i];
      uint32_t r = 0;
      for (uint32_t j = 0; j < i; ++j) r += keys[j] <= v;
      for (uint32_t j = i + 1; j < m; ++j) r += keys[j] < v;
      out[r] = v;
    }
    keys = out;
  } else if (uint64_t* bs = m < kRadixSortMin ? bucket_sort(keys, m, mn, range) : nullptr) {
    PROF_ONLY(prof_kind = ::frf::prof::T_SORT_STD; PROF_ADD(N_STD, 1);)  // (bucket)
    keys = bs;
  } else if (m < kRadixSortMin) {
    PROF_ONLY(prof_kind = ::frf::prof::T_SORT_STD; PROF_ADD(N_STD, 1);)
    std::sort(keys, keys + m);
  } else {
    PROF_ONLY(prof_kind = ::frf::prof::T_SORT_RADIX; PROF_ADD(N_RADIX, 1);)
    keys = hdb ? radix_sort_fused(keys, m, mn, mn + (range - 1), hdb)
               : radix_sort(keys, m, mn, range);
  }
  PROF_ONLY(::frf::prof::add(prof_kind, ::frf::prof::now_ns() - prof_t0);)
  PROF_SCOPE(T_SCAN_SORTED);
  if (!P_.classification) {
    scan_sorted_reg<kNA>(pos, keys, m);
    return;
  }
  if (packed_) {
    switch (K_) {
      case 2: scan_sorted_cls<2, true, kNA>(pos, keys, m); return;
      case 3: scan_sorted_cls<3, true, kNA>(pos, keys, m); return;
      case 4: scan_sorted_cls<4, true, kNA>(pos, keys, m); return;
      case 5: scan_sorted_cls<5, true, kNA>(pos, keys, m); return;
      default: scan_sorted_cls<0, true, kNA>(pos, keys, m); return;
    }
  }
  scan_sorted_cls<0, false, kNA>(pos, keys, m);
}

namespace {
// Left class counts of the sorted scan.  add() takes a row's class k and weight w, with
// NL the left weight before it, and updates sumL2 = sum_k L_k^2 and sumR2 = sum_k R_k^2
// (exact integers, so any arrangement giving the same integers is bitwise safe).
// KT >= 3: a local array; KT = 2: L_1 alone in a register (L_0 = NL - L_1);
// KT = 0: K at run time, the builder's arrays.
template <uint32_t KT>
struct ClassCounts {
  uint64_t L[KT] = {}, Nk[KT];
  ClassCounts(const uint64_t* n, uint64_t*, uint32_t) {
    for (uint32_t k = 0; k < KT; ++k) Nk[k] = n[k];
  }
  inline void add(uint32_t k, uint64_t w, uint64_t, uint64_t& sumL2, uint64_t& sumR2) {
    const uint64_t Lk = L[k], R = Nk[k] - Lk;
    sumL2 += w * (2 * Lk + w);
    sumR2 -= w * (2 * R - w);
    L[k] = Lk + w;
  }
  // sum_k L_k A_k (the NA-left update, SPEC 11.3)
  inline uint64_t dot(const uint64_t* A, uint64_t) const {
    uint64_t d = 0;
    for (uint32_t k = 0; k < KT; ++k) d += L[k] * A[k];
    return d;
  }
};
template <>
struct ClassCounts<2> {
  uint64_t L1 = 0, N0, N1;
  ClassCounts(const uint64_t* n, uint64_t*, uint32_t) : N0(n[0]), N1(n[1]) {}
  inline void add(uint32_t k, uint64_t w, uint64_t NL, uint64_t& sumL2, uint64_t& sumR2) {
    const uint64_t Lk = k ? L1 : NL - L1, R = (k ? N1 : N0) - Lk;
    sumL2 += w * (2 * Lk + w);
    sumR2 -= w * (2 * R - w);
    L1 += k ? w : 0;
  }
  inline uint64_t dot(const uint64_t* A, uint64_t NL) const { return (NL - L1) * A[0] + L1 * A[1]; }
};
template <>
struct ClassCounts<0> {
  uint64_t* L;
  const uint64_t* Nk;
  uint32_t K;
  ClassCounts(const uint64_t* n, uint64_t* l, uint32_t K_) : L(l), Nk(n), K(K_) {
    std::fill(l, l + K, uint64_t{0});
  }
  inline uint64_t dot(const uint64_t* A, uint64_t) const {
    uint64_t d = 0;
    for (uint32_t k = 0; k < K; ++k) d += L[k] * A[k];
    return d;
  }
  inline void add(uint32_t k, uint64_t w, uint64_t, uint64_t& sumL2, uint64_t& sumR2) {
    const uint64_t Lk = L[k], R = Nk[k] - Lk;
    sumL2 += w * (2 * Lk + w);
    sumR2 -= w * (2 * R - w);
    L[k] = Lk + w;
  }
};
}  // namespace

// Sorted scan, classification.  keys: code << 32 | low, sorted; low is the packed
// payload w << 8 | class (kPacked) or the local row index.  Every boundary between two
// codes is a candidate.  The node's constants and the filter bound live in locals (the
// bound is refreshed after each consider(), the only place best_ changes).
template <uint32_t KT, bool kPacked, bool kNA>
void TreeBuilder::scan_sorted_cls(uint32_t pos, const uint64_t* keys, uint32_t m) {
  const uint64_t mb = mb_;
  const uint64_t N = N_;
  const uint32_t* pw = pw_.data();
  const uint32_t* pc = pcls_.data();
  const double parent = static_cast<double>(sumN2_) / static_cast<double>(N);
  // Sound form of cls_cannot_win: reject iff L2 * nr + R2 * nl < rhs * (nl * nr), with
  // rhs = (thr + parent) * (1 - 1e-12) when thr = best - tol > 0, else -inf (no filter).
  const auto bound = [&]() {
    const double thr = best_ - tol_;
    return thr > 0 ? (thr + parent) * (1.0 - 1e-12) : -std::numeric_limits<double>::infinity();
  };
  double rhs = bound();
  ClassCounts<KT> cc(Nk_.data(), Lk_.data(), K_);
  uint64_t sumL2 = 0, sumR2 = sumN2_, NL = 0;
  const auto add = [&](uint64_t key) {
    const uint32_t low = static_cast<uint32_t>(key);
    const uint64_t w = kPacked ? low >> 8 : pw[low];
    const uint32_t k = kPacked ? (low & 0xFFu) : pc[low];
    cc.add(k, w, NL, sumL2, sumR2);
    NL += w;
  };
  uint32_t prev = static_cast<uint32_t>(keys[0] >> 32);
  add(keys[0]);
  for (uint32_t j = 1; j < m; ++j) {
    const uint64_t key = keys[j];
    const uint32_t c = static_cast<uint32_t>(key >> 32);
    if (c != prev) {
      if constexpr (kNA) {
        // NA LEFT: L + A on the left, N - L - A on the right, in exact integers:
        // sum (L + A)^2 = sumL2 + 2 D + A2, sum (R - A)^2 = sumR2 - 2 (sum N A - D) + A2.
        const uint64_t NLa = NL + naW_, NRa = N - NLa;
        if (NLa >= mb && NRa >= mb) {
          const uint64_t D = cc.dot(naA_.data(), NL);
          const uint64_t L2a = sumL2 + 2 * D + naA2_, R2a = sumR2 - 2 * (naDot_ - D) + naA2_;
          const double nl = static_cast<double>(NLa), nr = static_cast<double>(NRa);
          const double l2 = static_cast<double>(L2a), r2 = static_cast<double>(R2a);
          if (!(l2 * nr + r2 * nl < rhs * (nl * nr))) {
            consider(pos, prev, c, l2 / nl + r2 / nr - parent, kNaLeft);
            rhs = bound();
          }
        }
      }
      const uint64_t NR = N - NL;
      if (NL >= mb && NR >= mb) {
        const double nl = static_cast<double>(NL), nr = static_cast<double>(NR);
        const double l2 = static_cast<double>(sumL2), r2 = static_cast<double>(sumR2);
        if (!(l2 * nr + r2 * nl < rhs * (nl * nr))) {
          consider(pos, prev, c, l2 / nl + r2 / nr - parent, kNA ? kNaRight : kNaDefault);
          rhs = bound();
        }
      }
      prev = c;
    }
    add(key);
  }
}

// Sorted scan, regression.  keys: code << 32 | local row index, sorted (rows of one
// code in ascending index).  Each code's payload is summed first (from its first row,
// which equals 0.0 + first up to the sign of a zero, and SL, SR enter only squared),
// then added to SL: the same operation order as the counting path.
template <bool kNA>
void TreeBuilder::scan_sorted_reg(uint32_t pos, const uint64_t* keys, uint32_t m) {
  const uint64_t mb = mb_;
  const uint64_t N = N_;
  const double Stot = Stot_;
  const uint32_t* pw = pw_.data();
  const double* py = pwy_.data();
  // Sound form of reg_cannot_win (see scan_sorted_cls).
  const auto bound = [&]() {
    const double thr = best_ - tol_;
    return thr > 0 ? thr * (1.0 - 1e-12) : -std::numeric_limits<double>::infinity();
  };
  double rhs = bound();
  uint64_t NL = 0;
  double SL = 0.0;
  uint32_t prev = static_cast<uint32_t>(keys[0] >> 32);
  uint64_t gw = pw[static_cast<uint32_t>(keys[0])];
  double gs = py[static_cast<uint32_t>(keys[0])];
  for (uint32_t j = 1; j < m; ++j) {
    const uint64_t key = keys[j];
    const uint32_t c = static_cast<uint32_t>(key >> 32);
    const uint32_t idx = static_cast<uint32_t>(key);
    const uint64_t w = pw[idx];
    const double y = py[idx];
    if (c != prev) {
      NL += gw;
      SL += gs;
      if constexpr (kNA) {  // NA LEFT, before NA RIGHT (canonical order)
        const uint64_t NLa = NL + naW_, NRa = N - NLa;
        const double SLa = SL + naS_;
        const double SRa = Stot - SLa;
        if (NLa >= mb && NRa >= mb) {
          const double nl = static_cast<double>(NLa), nr = static_cast<double>(NRa);
          if (!(SLa * SLa * nr + SRa * SRa * nl < rhs * (nl * nr))) {
            consider(pos, prev, c, SLa * SLa / nl + SRa * SRa / nr, kNaLeft);
            rhs = bound();
          }
        }
      }
      const uint64_t NR = N - NL;
      const double SR = Stot - SL;
      if (NL >= mb && NR >= mb) {
        const double nl = static_cast<double>(NL), nr = static_cast<double>(NR);
        if (!(SL * SL * nr + SR * SR * nl < rhs * (nl * nr))) {
          consider(pos, prev, c, SL * SL / nl + SR * SR / nr, kNA ? kNaRight : kNaDefault);
          rhs = bound();
        }
      }
      prev = c;
      gw = w;
      gs = y;
    } else {
      gw += w;
      gs += y;
    }
  }
}

// ---- Factor splits (SPEC 11.4) -------------------------------------------------------

// One pass over the node's rows scatters each row into its category's bin (absolute code;
// the NA code k_j is the NA category) and lists the categories on first touch (every
// in-bag row has w > 0, so a bin is empty iff untouched).  The present categories, sorted
// by index, then hold their totals in fw_ / fs_ / fcnt_, and the bins are cleared.
void TreeBuilder::search_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t m) {
  const uint32_t* rows = rows_.data() + begin;
  const uint32_t* pw = pw_.data();
  uint64_t* bw = bin_w_.data();
  uint32_t* cats = fcat_.data();
  const uint32_t K = K_;
  uint32_t q = 0;
#ifdef FRF_PROF
  struct FacHist {
    uint32_t m;
    uint64_t t0;
    ~FacHist() {
      const int b = ::frf::prof::bucket(m);
      ::frf::prof::hadd(::frf::prof::hist_fac_ns, b, ::frf::prof::now_ns() - t0);
      ::frf::prof::hadd(::frf::prof::hist_fac_n, b, 1);
    }
  } fac_hist{m, ::frf::prof::now_ns()};
#endif
  PROF_ADD(N_FAC_SEARCH, 1);
  PROF_ADD(RV_FAC, m);
  {
    PROF_SCOPE(T_FAC_GATHER);
    with_column(*d_.codes, var, [&](auto col) {
      if (P_.classification) {
        const uint32_t* pc = pcls_.data();
        uint32_t* cnt = bin_cnt_.data();
        for (uint32_t i = 0; i < m; ++i) {
          const uint32_t c = col[rows[i]];
          cats[q] = c;
          q += bw[c] == 0;
          bw[c] += pw[i];
          cnt[static_cast<size_t>(c) * K + pc[i]] += pw[i];
        }
      } else {
        const double* py = pwy_.data();
        double* bs = bin_s_.data();
        for (uint32_t i = 0; i < m; ++i) {
          const uint32_t c = col[rows[i]];
          cats[q] = c;
          q += bw[c] == 0;
          bw[c] += pw[i];
          bs[c] += py[i];
        }
      }
    });
  }
  PROF_ADD(N_SEARCH, 1);
  PROF_ADD(RV_ALL, m);
  // Index order matters only to the exhaustive search and to the PCA sums (K >= 3); the
  // ordered search breaks score ties by the code itself.
  PROF_ONLY(const uint64_t prof_prep0 = ::frf::prof::now_ns());
  const bool by_index = P_.classification && K >= 3;
  if (by_index) {
    // Ascending codes: through a bitmap over the k + 1 codes when it is small next to q.
    const uint32_t nw = (d_.codes->n_codes[var] + 1 + 63) / 64;
    if (nw <= 2 * q) {
      if (fbm_.size() < nw) fbm_.resize(nw, 0);
      uint64_t* bm = fbm_.data();
      for (uint32_t i = 0; i < q; ++i) bm[cats[i] >> 6] |= uint64_t{1} << (cats[i] & 63u);
      uint32_t j = 0;
      for (uint32_t w = 0; w < nw; ++w) {
        for (uint64_t x = bm[w]; x; x &= x - 1)
          cats[j++] = w * 64 + static_cast<uint32_t>(__builtin_ctzll(x));
        bm[w] = 0;
      }
    } else {
      std::sort(cats, cats + q);
    }
  }
  if (fw_.size() < q) {
    fw_.resize(q);
    fscore_.resize(q);
    ford_.resize(q);
    fkey_.resize(q);
    if (P_.classification) fcnt_.resize(static_cast<size_t>(q) * K);
    else fs_.resize(q);
  }
  if (P_.classification && K >= 3 && fK_ < K) {  // present classes only (absent: all 0)
    uint32_t* cnt = bin_cnt_.data();
    const uint32_t Kp = fK_;
    const uint32_t* kp = kp_.data();
    for (uint32_t i = 0; i < q; ++i) {
      const uint32_t c = cats[i];
      fw_[i] = bw[c];
      bw[c] = 0;
      uint32_t* cc = cnt + static_cast<size_t>(c) * K;
      uint64_t* fc = fcnt_.data() + static_cast<size_t>(i) * Kp;
      for (uint32_t j = 0; j < Kp; ++j) {
        fc[j] = cc[kp[j]];
        cc[kp[j]] = 0;
      }
    }
  } else if (P_.classification) {
    uint32_t* cnt = bin_cnt_.data();
    for (uint32_t i = 0; i < q; ++i) {
      const uint32_t c = cats[i];
      fw_[i] = bw[c];
      bw[c] = 0;
      uint32_t* cc = cnt + static_cast<size_t>(c) * K;
      uint64_t* fc = fcnt_.data() + static_cast<size_t>(i) * K;
      for (uint32_t k = 0; k < K; ++k) {
        fc[k] = cc[k];
        cc[k] = 0;
      }
    }
  } else {
    double* bs = bin_s_.data();
    for (uint32_t i = 0; i < q; ++i) {
      const uint32_t c = cats[i];
      fw_[i] = bw[c];
      fs_[i] = bs[c];
      bw[c] = 0;
      bs[c] = 0.0;
    }
  }
  PROF_ADD(T_FAC_PREP, ::frf::prof::now_ns() - prof_prep0);
  if (q <= 1) {  // one category: no candidate
    PROF_ADD(N_CONST, 1);
    PROF_ADD(N_FAC_Q1, 1);
    return;
  }
  PROF_ADD(N_FAC_Q2, q == 2);
  std::vector<uint32_t>& order = fac_order_[pos];
  if (P_.classification && K >= 3 && q <= 12) {  // exhaustive, categories by index
    PROF_SCOPE(T_FAC_EXH);
    PROF_ADD(N_FAC_EXH, 1);
    PROF_ADD(N_FAC_MASKS, (uint64_t{1} << (q - 1)) - 1);
#ifdef FRF_PROF
    uint64_t kpres = 0;
    for (uint32_t k = 0; k < K; ++k) kpres += Nk_[k] > 0;
    PROF_ADD(N_MASK_KPRES, kpres * ((uint64_t{1} << (q - 1)) - 1));
    struct QHist {
      uint32_t q;
      uint64_t t0;
      ~QHist() {
        ::frf::prof::hadd(::frf::prof::hist_exhq_ns, static_cast<int>(q), ::frf::prof::now_ns() - t0);
        ::frf::prof::hadd(::frf::prof::hist_exhq_n, static_cast<int>(q), 1);
      }
    } qhist{q, ::frf::prof::now_ns()};
#endif
    order.assign(cats, cats + q);
    // Both searches give the same candidates; the Gray walk is cheaper for small q.
    if (q >= (fK_ <= 5 ? 7u : 4u)) return factor_exhaustive_mitm(pos, q);
    switch (fK_) {
      case 2: return factor_exhaustive<2>(pos, q);
      case 3: return factor_exhaustive<3>(pos, q);
      case 4: return factor_exhaustive<4>(pos, q);
      case 5: return factor_exhaustive<5>(pos, q);
      default: return factor_exhaustive<0>(pos, q);
    }
  }
  // Ordered search: categories by score ascending, ties by category index.
  PROF_SCOPE(T_FAC_ORD);
  PROF_ADD(N_FAC_ORD, 1);
#ifdef FRF_PROF
  struct PHist {
    uint32_t q;
    bool on;
    uint64_t t0;
    ~PHist() {
      if (!on) return;
      const int b = ::frf::prof::bucket(q);
      ::frf::prof::hadd(::frf::prof::hist_pcaq_ns, b, ::frf::prof::now_ns() - t0);
      ::frf::prof::hadd(::frf::prof::hist_pcaq_n, b, 1);
    }
  } phist{q, P_.classification && K >= 3, ::frf::prof::now_ns()};
#endif
  uint32_t* ord = ford_.data();
  for (uint32_t i = 0; i < q; ++i) ord[i] = i;
  if (P_.classification && K == 2) {
    // share of the second class, compared exactly: a1 / n_a < b1 / n_b iff a1 n_b < b1 n_a
    const uint64_t* cn = fcnt_.data();
    const uint64_t* w = fw_.data();
    std::sort(ord, ord + q, [cn, w, cats](uint32_t a, uint32_t b) {
      const uint64_t l = cn[2 * a + 1] * w[b], r = cn[2 * b + 1] * w[a];
      return l < r || (l == r && cats[a] < cats[b]);
    });
  } else {
    if (P_.classification) {
      PROF_SCOPE(T_FAC_PCA);
      PROF_ADD(N_FAC_PCA, 1);
      factor_pca_scores(q);
    } else {
      for (uint32_t i = 0; i < q; ++i) fscore_[i] = fs_[i] / static_cast<double>(fw_[i]);
    }
    // (score, code) pairs sorted in place: contiguous, no indirection in the compares
    PROF_SCOPE(T_FAC_SORT);
    FacKey* fk = fkey_.data();
    for (uint32_t i = 0; i < q; ++i) fk[i] = FacKey{fscore_[i], cats[i], i};
    std::sort(fk, fk + q, [](const FacKey& a, const FacKey& b) {
      return a.s < b.s || (a.s == b.s && a.c < b.c);
    });
    for (uint32_t i = 0; i < q; ++i) ord[i] = fk[i].i;
  }
  order.resize(q);
  for (uint32_t r = 0; r < q; ++r) order[r] = cats[ord[r]];
  factor_ordered(pos, ord, q);
}

// Coppersmith-Hong-Hosking scores (SPEC 11.4, K >= 3, q > 12) into fscore_: the class
// proportions p_c projected on the first eigenvector of S = sum_c n_c (p_c - pbar)(p_c -
// pbar)^T, by 64 power iterations from e_k, k = argmax diag(S) (lowest index on ties).
void TreeBuilder::factor_pca_scores(uint32_t q) {
  const uint32_t K = fK_;  // present classes: the absent ones add exact zeros throughout
  pca_p_.resize(static_cast<size_t>(q) * K);
  pca_S_.assign(static_cast<size_t>(K) * K, 0.0);
  pca_v_.assign(static_cast<size_t>(3) * K, 0.0);
  pca_u_.resize(K);
  double* P = pca_p_.data();
  double* S = pca_S_.data();
  double* u = pca_u_.data();
  const double N = static_cast<double>(N_);
  for (uint32_t k = 0; k < K; ++k) u[k] = static_cast<double>(Nkp_[k]) / N;  // pbar
  for (uint32_t i = 0; i < q; ++i) {
    const double n = static_cast<double>(fw_[i]);
    double* p = P + static_cast<size_t>(i) * K;
    const uint64_t* fc = fcnt_.data() + static_cast<size_t>(i) * K;
    for (uint32_t k = 0; k < K; ++k) p[k] = static_cast<double>(fc[k]) / n;
    for (uint32_t a = 0; a < K; ++a) {
      const double da = n * (p[a] - u[a]);
      for (uint32_t b = a; b < K; ++b) S[a * K + b] += da * (p[b] - u[b]);
    }
  }
  for (uint32_t a = 0; a < K; ++a)
    for (uint32_t b = 0; b < a; ++b) S[a * K + b] = S[b * K + a];
  uint32_t k0 = 0;
  for (uint32_t k = 1; k < K; ++k)
    if (S[k * K + k] > S[k0 * K + k0]) k0 = k;
  // v_{i+1} = F(v_i) is a fixed map, so once the iterate repeats (bitwise) with period 1
  // or 2, v_64 is known: the same result as all 64 iterations, without them.
  double* vp = pca_v_.data();      // v_{i-1}
  double* v = vp + K;              // v_i
  double* vn = v + K;              // v_{i+1}
  auto same = [K](const double* x, const double* y) {  // bitwise
    for (uint32_t a = 0; a < K; ++a)
      if (std::memcmp(x + a, y + a, sizeof(double)) != 0) return false;
    return true;
  };
  v[k0] = 1.0;
  for (int it = 0; it < 64; ++it) {
    PROF_ADD(N_PCA_IT, 1);
    double nrm = 0.0;
    for (uint32_t a = 0; a < K; ++a) {
      double t = 0.0;
      for (uint32_t b = 0; b < K; ++b) t += S[a * K + b] * v[b];
      u[a] = t;
      nrm += t * t;
    }
    nrm = std::sqrt(nrm);
    if (nrm == 0.0) break;
    for (uint32_t a = 0; a < K; ++a) vn[a] = u[a] / nrm;
    if (same(vn, v)) break;  // fixed point: v_64 = v_i
    if (it >= 1 && same(vn, vp)) {
      // period 2 from v_{i-1}: v_64 = v_{i-1} if 64 - (i - 1) is even, else v_i
      if (((64 - (it - 1)) & 1) == 0) v = vp;
      PROF_ADD(N_PCA_P2, 1);
      break;
    }
    double* t = vp;
    vp = v;
    v = vn;
    vn = t;
  }
  for (uint32_t i = 0; i < q; ++i) {
    const double* p = P + static_cast<size_t>(i) * K;
    double t = 0.0;
    for (uint32_t k = 0; k < K; ++k) t += p[k] * v[k];
    fscore_[i] = t;
  }
}

// Ordered search: the first r categories of ord (positions into the present categories)
// LEFT, r = 1 .. q - 1 ascending (the canonical order).
void TreeBuilder::factor_ordered(uint32_t pos, const uint32_t* ord, uint32_t q) {
  const uint64_t mb = mb_;
  uint64_t NL = 0;
  if (!P_.classification) {
    double SL = 0.0;
    for (uint32_t r = 1; r < q; ++r) {
      const uint32_t i = ord[r - 1];
      NL += fw_[i];
      SL += fs_[i];
      const uint64_t NR = N_ - NL;
      const double SR = Stot_ - SL;
      if (NL >= mb && NR >= mb && !reg_cannot_win(SL, SR, NL, NR, best_ - tol_))
        consider(pos, r, 0,
                 SL * SL / static_cast<double>(NL) + SR * SR / static_cast<double>(NR),
                 kFactorPrefix);
    }
    return;
  }
  const uint32_t K = fK_;
  const uint64_t* Nk = K_ >= 3 ? Nkp_.data() : Nk_.data();
  uint64_t* L = Lk_.data();
  std::fill(L, L + K, uint64_t{0});
  uint64_t sumL2 = 0, sumR2 = sumN2_;
  const double parent = static_cast<double>(sumN2_) / static_cast<double>(N_);
  for (uint32_t r = 1; r < q; ++r) {
    const uint32_t i = ord[r - 1];
    const uint64_t* cc = fcnt_.data() + static_cast<size_t>(i) * K;
    for (uint32_t k = 0; k < K; ++k) {
      const uint64_t w = cc[k], Lv = L[k], R = Nk[k] - Lv;
      sumL2 += w * (2 * Lv + w);
      sumR2 -= w * (2 * R - w);
      L[k] = Lv + w;
    }
    NL += fw_[i];
    const uint64_t NR = N_ - NL;
    if (NL >= mb && NR >= mb && !cls_cannot_win(sumL2, sumR2, NL, NR, parent, best_ - tol_))
      consider(pos, r, 0,
               static_cast<double>(sumL2) / static_cast<double>(NL) +
                   static_cast<double>(sumR2) / static_cast<double>(NR) - parent,
               kFactorPrefix);
  }
}

// Exhaustive search (K >= 3, q <= 12): every mask over the first q - 1 categories (the
// last one always RIGHT), walked in Gray-code order so each step moves one category; the
// sums are exact integers, so each mask's decrease does not depend on the walk.  The tied
// candidates of this variable (the tail of cands_) are then put in mask order (canonical).
template <uint32_t KT>
void TreeBuilder::factor_exhaustive(uint32_t pos, uint32_t q) {
  const uint32_t K = KT ? KT : fK_;
  const uint64_t mb = mb_;
  uint64_t Lfix[KT ? KT : 1] = {};
  if (!KT) std::fill(Lk_.begin(), Lk_.end(), uint64_t{0});
  uint64_t* L = KT ? Lfix : Lk_.data();
  const uint64_t* Nk = Nkp_.data();
  const uint64_t* fcnt = fcnt_.data();
  uint64_t sumL2 = 0, sumR2 = sumN2_, NL = 0;
  const double parent = static_cast<double>(sumN2_) / static_cast<double>(N_);
  const uint32_t nm = uint32_t{1} << (q - 1);
  uint32_t g = 0;
  for (uint32_t i = 1; i < nm; ++i) {
    const uint32_t b = static_cast<uint32_t>(__builtin_ctz(i));
    g ^= uint32_t{1} << b;
    const uint64_t* cc = fcnt + static_cast<size_t>(b) * K;
    if ((g >> b) & 1u) {  // category b joins the left side
      for (uint32_t k = 0; k < K; ++k) {
        const uint64_t w = cc[k], Lv = L[k], R = Nk[k] - Lv;
        sumL2 += w * (2 * Lv + w);
        sumR2 -= w * (2 * R - w);
        L[k] = Lv + w;
      }
      NL += fw_[b];
    } else {  // category b leaves it
      for (uint32_t k = 0; k < K; ++k) {
        const uint64_t w = cc[k], Lv = L[k], R = Nk[k] - Lv;
        sumL2 -= w * (2 * Lv - w);
        sumR2 += w * (2 * R + w);
        L[k] = Lv - w;
      }
      NL -= fw_[b];
    }
    const uint64_t NR = N_ - NL;
    if (NL >= mb && NR >= mb && !cls_cannot_win(sumL2, sumR2, NL, NR, parent, best_ - tol_))
      consider(pos, g, 0,
               static_cast<double>(sumL2) / static_cast<double>(NL) +
                   static_cast<double>(sumR2) / static_cast<double>(NR) - parent,
               kFactorMask);
  }
  size_t j = cands_.size();
  while (j > 0 && cands_[j - 1].pos == pos) --j;
  std::sort(cands_.begin() + static_cast<std::ptrdiff_t>(j), cands_.end(),
            [](const Candidate& x, const Candidate& y) { return x.a < y.a; });
}

// Exhaustive search (K >= 3, q <= 12), split in two halves.  Categories 0 .. q-2 move
// (q-1 is always RIGHT); a mask is A | B << na, A over the na low categories, B over the
// nb high ones.  With c_i the class-count vector of category i and G_ij = c_i . c_j,
//   sum_k L_k^2 = Q(A) + Q(B) + 2 X(A, B),  X(A, B) = sum_{i in A} sum_{j in B} G_ij,
//   sum_k R_k^2 = sum_k N_k^2 - 2 N . L + sum_k L_k^2,  N . L = D(A) + D(B),
// all exact (wrapping) 64-bit integers, so each mask's decrease is exactly the one the
// direct sums give.  Q, D and the weights W come from tables over each half; X(., B) over
// A is one addition per mask.  Masks are visited in ascending order (canonical).
void TreeBuilder::factor_exhaustive_mitm(uint32_t pos, uint32_t q) {
  const uint32_t K = fK_;
  const uint32_t qm = q - 1;
  const uint32_t na = (qm + 1) / 2, nb = qm - na;
  const uint64_t* fcnt = fcnt_.data();
  const uint64_t* Nk = Nkp_.data();
  const uint64_t* fw = fw_.data();
  uint64_t G[11][11], dN[11];
  for (uint32_t i = 0; i < qm; ++i) {
    const uint64_t* ci = fcnt + static_cast<size_t>(i) * K;
    uint64_t d = 0;
    for (uint32_t k = 0; k < K; ++k) d += Nk[k] * ci[k];
    dN[i] = d;
    for (uint32_t j = 0; j <= i; ++j) {
      const uint64_t* cj = fcnt + static_cast<size_t>(j) * K;
      uint64_t g = 0;
      for (uint32_t k = 0; k < K; ++k) g += ci[k] * cj[k];
      G[i][j] = g;
      G[j][i] = g;
    }
  }
  // Q, D, W over the subsets of categories base .. base + n - 1 (block doubling).
  uint64_t QA[64], DA[64], WA[64], QB[32], DB[32], WB[32];
  auto tables = [&](uint32_t base, uint32_t n, uint64_t* Q, uint64_t* D, uint64_t* W) {
    uint64_t C[32];
    Q[0] = D[0] = W[0] = 0;
    for (uint32_t t = 0; t < n; ++t) {
      const uint32_t ct = base + t, h = uint32_t{1} << t;
      C[0] = 0;  // C[S] = sum_{s in S} G[ct][base + s], S over the t lower categories
      for (uint32_t s = 0; s < t; ++s) {
        const uint32_t hs = uint32_t{1} << s;
        const uint64_t g = G[ct][base + s];
        for (uint32_t r = 0; r < hs; ++r) C[hs | r] = C[r] + g;
      }
      const uint64_t gtt = G[ct][ct], d = dN[ct], w = fw[ct];
      for (uint32_t r = 0; r < h; ++r) {
        Q[h | r] = Q[r] + gtt + 2 * C[r];
        D[h | r] = D[r] + d;
        W[h | r] = W[r] + w;
      }
    }
  };
  tables(0, na, QA, DA, WA);
  tables(na, nb, QB, DB, WB);
  const uint64_t mb = mb_, N = N_, sumN2 = sumN2_;
  const double parent = static_cast<double>(sumN2) / static_cast<double>(N);
  // Prefilter as cls_cannot_win, with (thr + parent)(1 - 1e-12) hoisted (re-read after
  // every kept candidate): a candidate is skipped only if its decrease is < thr.
  auto cut = [&]() {
    const double thr = best_ - tol_;
    return thr > 0 ? (thr + parent) * (1.0 - 1e-12) : -std::numeric_limits<double>::infinity();
  };
  double c = cut();
  const uint32_t hA = uint32_t{1} << na, hBn = uint32_t{1} << nb;
  uint64_t X[64], r[6];
  for (uint32_t B = 0; B < hBn; ++B) {
    std::fill(r, r + na, uint64_t{0});  // r[i] = sum_{j in B} G[i][na + j]
    for (uint32_t bb = B; bb; bb &= bb - 1) {
      const uint32_t j = na + static_cast<uint32_t>(__builtin_ctz(bb));
      for (uint32_t i = 0; i < na; ++i) r[i] += G[i][j];
    }
    X[0] = 0;
    for (uint32_t t = 0; t < na; ++t) {
      const uint32_t h = uint32_t{1} << t;
      const uint64_t rt = r[t];
      for (uint32_t a = 0; a < h; ++a) X[h | a] = X[a] + rt;
    }
    const uint64_t qb = QB[B], db = DB[B], wb = WB[B];
    for (uint32_t A = B == 0 ? 1u : 0u; A < hA; ++A) {
      const uint64_t NL = WA[A] + wb, NR = N - NL;
      if (NL < mb || NR < mb) continue;
      const uint64_t L2 = QA[A] + qb + 2 * X[A];
      const uint64_t R2 = sumN2 - 2 * (DA[A] + db) + L2;
      const double nl = static_cast<double>(NL), nr = static_cast<double>(NR);
      const double l2 = static_cast<double>(L2), r2 = static_cast<double>(R2);
      if (l2 * nr + r2 * nl < c * (nl * nr)) continue;
      consider(pos, A | (B << na), 0, l2 / nl + r2 / nr - parent, kFactorMask);
      c = cut();
    }
  }
}

// The chosen factor split (SPEC 11.4, 11.6): rows go by their category's side; the bitset
// (appended to out.bits, value = its word offset) holds the LEFT levels, absent levels on
// the larger child (LEFT on equal sizes); NA goes to the NA category's side if present,
// else to the larger child (LEFT on equal sizes).  Returns the partition point.
uint32_t TreeBuilder::split_factor(const Candidate& ch, uint32_t var, uint32_t begin,
                                   uint32_t end, Tree& out, bool& na_right, double& value) {
  PROF_SCOPE(T_FAC_SPLIT);
  const std::vector<uint32_t>& order = fac_order_[ch.pos];
  const uint32_t q = static_cast<uint32_t>(order.size());
  const uint32_t k = d_.codes->n_codes[var];
  uint8_t* side = side_.data();
  bool na_present = false;
  for (uint32_t i = 0; i < q; ++i) {
    side[order[i]] = ch.na == kFactorPrefix ? static_cast<uint8_t>(i < ch.a)
                                            : static_cast<uint8_t>((ch.a >> i) & 1u);
    na_present = na_present || order[i] == k;
  }
  uint64_t NL = 0;
  const uint32_t mid = with_column(*d_.codes, var, [&](auto col) {
    uint32_t* rows = rows_.data();
    uint32_t* tmp = tmp_.data();
    const uint32_t* w = w_.data();
    uint32_t l = begin, nr = 0;
    uint64_t nl = 0;
    for (uint32_t i = begin; i < end; ++i) {
      const uint32_t r = rows[i];
      const uint32_t go_left = side[col[r]];
      rows[l] = r;
      tmp[nr] = r;
      l += go_left;
      nr += 1 - go_left;
      nl += w[r] & (0u - go_left);
    }
    std::copy(tmp, tmp + nr, rows + l);
    NL = nl;
    return l;
  });
  const uint64_t NR = N_ - NL;
  const bool larger_left = NL >= NR;
  na_right = na_present ? side[k] == 0 : NR > NL;
  const uint32_t nw = (k + 31) / 32;
  if (P_.bitset_words != nullptr &&
      P_.bitset_words->fetch_add(nw, std::memory_order_relaxed) + nw > P_.max_bitset_words)
    throw std::runtime_error(kBitsetLimitMsg);
  const size_t off = out.bits.size();
  out.bits.resize(off + nw, larger_left ? ~0u : 0u);
  uint32_t* bt = out.bits.data() + off;
  if (larger_left && (k & 31u) != 0) bt[nw - 1] = (uint32_t{1} << (k & 31u)) - 1u;  // padding 0
  for (uint32_t i = 0; i < q; ++i) {
    const uint32_t c = order[i];
    if (c == k) continue;
    const uint32_t bit = uint32_t{1} << (c & 31u);
    if (side[c]) bt[c >> 5] |= bit;
    else bt[c >> 5] &= ~bit;
  }
  value = static_cast<double>(off);
  return mid;
}

// Bitsets in node order (SPEC 11.6); growth appends them in processing order.
void TreeBuilder::relayout_bits(Tree& out) {
  if (out.bits.empty()) return;
  std::vector<uint32_t> nb;
  nb.reserve(out.bits.size());
  for (Node& nd : out.nodes) {
    if (nd.left == 0 || (nd.var_flags & kFactorBit) == 0) continue;
    const uint32_t nw = (d_.codes->n_codes[nd.var_flags & kVarMask] + 31) / 32;
    const size_t off = static_cast<size_t>(nd.value);
    nd.value = static_cast<double>(nb.size());
    nb.insert(nb.end(), out.bits.begin() + static_cast<std::ptrdiff_t>(off),
              out.bits.begin() + static_cast<std::ptrdiff_t>(off + nw));
  }
  out.bits.swap(nb);
}

template <class C>
uint32_t TreeBuilder::partition(const C* col, uint32_t split_code, uint32_t begin,
                                uint32_t end) {
  uint32_t* rows = rows_.data();
  uint32_t* tmp = tmp_.data();
  uint32_t l = begin, nr = 0;
  // Branch-free: write the row to both destinations and advance one cursor (the
  // left cursor never passes the read position, so the in-place writes are safe).
  for (uint32_t i = begin; i < end; ++i) {
    const uint32_t r = rows[i];
    const uint32_t go_left = col[r] <= split_code;
    rows[l] = r;
    tmp[nr] = r;
    l += go_left;
    nr += 1 - go_left;
  }
  std::copy(tmp, tmp + nr, rows + l);
  return l;
}

// As partition, with the missing rows (code == na) LEFT too.
template <class C>
uint32_t TreeBuilder::partition_na_left(const C* col, uint32_t split_code, uint32_t na,
                                        uint32_t begin, uint32_t end) {
  uint32_t* rows = rows_.data();
  uint32_t* tmp = tmp_.data();
  uint32_t l = begin, nr = 0;
  for (uint32_t i = begin; i < end; ++i) {
    const uint32_t r = rows[i];
    const uint32_t c = col[r];
    const uint32_t go_left = (c <= split_code) | (c == na);
    rows[l] = r;
    tmp[nr] = r;
    l += go_left;
    nr += 1 - go_left;
  }
  std::copy(tmp, tmp + nr, rows + l);
  return l;
}

void TreeBuilder::process(const StackItem& item, Tree& out) {
  const uint32_t node = item.node;
  Stream rng(item.key);
  PROF_ONLY(const uint64_t prof_g0 = ::frf::prof::now_ns();)
  gather_payload(item.begin, item.end);
  const uint32_t m = item.end - item.begin;
  PROF_ONLY(::frf::prof::hadd(::frf::prof::hist_payload_ns, ::frf::prof::bucket(m),
                                  ::frf::prof::now_ns() - prof_g0);
            ::frf::prof::hadd(::frf::prof::hist_payload_rows,
                                  ::frf::prof::bucket(m), m);)
  PROF_ADD(N_NODES, 1);
  PROF_ONLY(::frf::prof::hadd(::frf::prof::hist_nodes, ::frf::prof::bucket(m), 1);)
  if (fix_node_ != kNoValue32) {
    // This is the left child of fix_node_ (pushed last, popped first): the parent's
    // default NA direction is RIGHT iff the right child is the larger, N_L < N_P - N_L.
    if (2 * N_ < fix_N_) out.nodes[fix_node_].var_flags |= kNaRightBit;
    fix_node_ = kNoValue32;
  }

  TreeDebug& dbg = out.dbg;
  if (P_.debug) {
    dbg.depth[node] = item.depth;
    dbg.size[node] = static_cast<uint32_t>(N_);
    dbg.n_rows[node] = m;
    for (uint32_t k = 0; k < K_; ++k)
      dbg.counts[static_cast<size_t>(node) * K_ + k] = static_cast<uint32_t>(Nk_[k]);
  }

  bool pure;
  if (P_.classification) {
    uint32_t nonzero = 0;
    for (uint32_t k = 0; k < K_; ++k) nonzero += Nk_[k] > 0;
    pure = nonzero <= 1;
  } else {
    pure = ymin_ == ymax_;
  }
  // SPEC 22.8: probability_frf (pure_split) does not stop at a pure node; it takes the
  // first tied candidate there (grf's first admissible split)
  const bool first_wins = pure && P_.pure_split;
  if (N_ <= P_.min_node_size || (P_.max_depth > 0 && item.depth >= P_.max_depth) ||
      (pure && !P_.pure_split) ||
      (!P_.min_node_class.empty() && class_too_small())) {  // SPEC 20.1
    make_leaf(node, rng, out);
    return;
  }

  // mtry distinct variables, uniformly without replacement: partial Fisher-Yates on
  // the identity permutation, undone afterwards so the next node starts from identity.
  const uint32_t p = static_cast<uint32_t>(d_.p);
  uint32_t mtry;
  PROF_ONLY(const uint64_t prof_m0 = ::frf::prof::now_ns();)
  if (vsel_) {  // SPEC 22.4
    mtry = draw_select(rng);
  } else {
    mtry = node_mtry(rng);  // SPEC 15.3
    for (uint32_t k = 0; k < mtry; ++k) {
      const uint32_t j = k + rng.bounded(p - k);
      std::swap(perm_[k], perm_[j]);
      swaps_[k] = j;
      vars_[k] = perm_[k];
    }
    for (uint32_t k = mtry; k-- > 0;) std::swap(perm_[k], perm_[swaps_[k]]);
  }
  PROF_ADD(T_MTRY, ::frf::prof::now_ns() - prof_m0);
  if (P_.debug) {
    dbg.mtry_start[node] = static_cast<uint32_t>(dbg.mtry_flat.size());
    dbg.mtry_len[node] = static_cast<int32_t>(mtry);
    dbg.mtry_flat.insert(dbg.mtry_flat.end(), vars_.begin(), vars_.begin() + mtry);
  }

  tol_ = P_.classification ? 1e-12 * static_cast<double>(N_) : 1e-12 * SS_;
  best_ = -std::numeric_limits<double>::infinity();
  cands_.clear();
  if (P_.alpha > 0) {  // SPEC 15.1: alpha as a per-node min.bucket
    const double k = std::ceil(P_.alpha * static_cast<double>(N_));
    mb_ = std::max<uint64_t>(P_.min_bucket, static_cast<uint64_t>(k));
  }
  if (reg_)  // SPEC 22.6: the parent term sum_k N_k^2 / N (regression 0)
    reg_node(mtry, item.depth,
             P_.classification ? static_cast<double>(sumN2_) / static_cast<double>(N_) : 0.0);
  PROF_ONLY(const uint64_t prof_s0 = ::frf::prof::now_ns();)
  if (P_.extratrees) {  // SPEC 17 (extra.cpp)
    et_search(mtry, item.begin, item.end, rng, node, out);
  } else if (pen_) {  // SPEC 15.2: the generic penalty path
    for (uint32_t pos = 0; pos < mtry; ++pos) {
      pen_table(vars_[pos], item.begin, item.end);
      search_var(pos, vars_[pos], item.begin, item.end);
      pen_clear(vars_[pos]);
    }
  } else {
    for (uint32_t pos = 0; pos < mtry; ++pos) search_var(pos, vars_[pos], item.begin, item.end);
  }
  PROF_ONLY(::frf::prof::hadd(::frf::prof::hist_search_ns, ::frf::prof::bucket(m),
                                  ::frf::prof::now_ns() - prof_s0);
            ::frf::prof::hadd(::frf::prof::hist_rowvar, ::frf::prof::bucket(m),
                                  uint64_t{m} * mtry);)
  // SPEC 15.2: lambda > 0 needs a gain; SPEC 22.8: probability_frf compares grf's score
  // (the decrease plus the parent term) with the penalty
  if (cands_.empty() ||
      (pen_ && !(best_ + (P_.pure_split ? static_cast<double>(sumN2_) / static_cast<double>(N_)
                                        : 0.0) > 0))) {
    make_leaf(node, rng, out);
    return;
  }

  PROF_ONLY(const uint64_t prof_v0 = ::frf::prof::now_ns();)
  const uint32_t n_tied = static_cast<uint32_t>(cands_.size());
  Candidate ch = cands_[n_tied > 1 && !first_wins ? rng.bounded(n_tied) : 0];
  double et_sv = 0.0;
  if (P_.extratrees) et_resolve(ch, et_sv);  // SPEC 17: to a section-5 / 11.4 candidate
  const uint32_t var = vars_[ch.pos];
  reg_mark(var);  // SPEC 22.6
  const std::vector<double>& hi = d_.codes->hi[var];
  const std::vector<double>& lo = d_.codes->lo[var];
  const uint32_t nc = d_.codes->n_codes[var];
  PROF_ADD(SV_GAP_LOG2, prof::bucket(ch.b - ch.a));
  PROF_ADD(SV_ADJ, ch.b == ch.a + 1);
  double sv = 0.0;
  uint32_t sc = kNoValue32;
  const bool fac = ch.na >= kFactorPrefix;
  if (fac) {
    // SPEC 11.4: split_factor below (value = bitset offset, no split code)
  } else if (P_.extratrees) {  // SPEC 17: the drawn value (after the binned snap)
    sv = et_sv;
    sc = ch.a;
  } else if (ch.na == kNaOnly) {
    // SPEC 11.3: every non-missing value goes left (code <= nc - 1, x <= +Inf).
    sv = std::numeric_limits<double>::infinity();
    sc = nc - 1;
  } else {
    sv = midpoint(hi[ch.a], lo[ch.b]);
    // split_code = max{c : hi_c <= split_value}; it lies in [a, b).
    sc = static_cast<uint32_t>(
        std::upper_bound(hi.begin() + ch.a, hi.begin() + ch.b, sv) - hi.begin() - 1);
    // Straddle rule (binned mode only; cannot fire in exact mode, where lo == hi): the
    // midpoint falls inside bin t = s + 1, which only OOB rows occupy.  Move the split to
    // the nearer boundary of bin t; exact ties go to the lower one.
    const uint32_t t = sc + 1;
    if (t < ch.b && lo[t] <= sv) {
      const double L = midpoint(hi[sc], lo[t]);
      const double U = midpoint(hi[t], lo[t + 1]);
      if (sv - L <= U - sv) {
        sv = L;
      } else {
        sv = U;
        sc = t;
      }
    }
  }
  PROF_ADD(T_SPLITVAL, ::frf::prof::now_ns() - prof_v0);
  uint64_t w_missing = 0;  // debug export only
  if (P_.debug && has_na_[var])
    with_column(*d_.codes, var, [&](auto col) {
      for (uint32_t i = item.begin; i < item.end; ++i)
        if (col[rows_[i]] == nc) w_missing += w_[rows_[i]];
    });
  PROF_ONLY(const uint64_t prof_p0 = ::frf::prof::now_ns();)
  // Missing rows (code nc > sc) go right in partition; NA-left splits use the variant.
  bool fac_na_right = false;
  const uint32_t mid =
      fac ? split_factor(ch, var, item.begin, item.end, out, fac_na_right, sv)
      : ch.na != kNaLeft
          ? with_column(*d_.codes, var,
                        [&](auto col) { return partition(col, sc, item.begin, item.end); })
          : with_column(*d_.codes, var, [&](auto col) {
              return partition_na_left(col, sc, nc, item.begin, item.end);
            });
  PROF_ADD(T_PARTITION, ::frf::prof::now_ns() - prof_p0);

  const uint32_t left = static_cast<uint32_t>(out.nodes.size());
  out.nodes.push_back(Node{0, 0, 0.0});
  out.nodes.push_back(Node{0, 0, 0.0});
  out.split_code.push_back(kNoValue32);
  out.split_code.push_back(kNoValue32);
  const bool na_right = fac ? fac_na_right : (ch.na == kNaRight || ch.na == kNaOnly);
  out.nodes[node] = Node{left, var | (na_right ? kNaRightBit : 0u) | (fac ? kFactorBit : 0u), sv};
  out.split_code[node] = sc;
  if (ch.na == kNaDefault) {
    fix_node_ = node;
    fix_N_ = N_;
  }
  if (keep_dec_) {  // impurity importance (SPEC 12) or node.stats (SPEC 22.7)
    out.decrease.resize(out.nodes.size(), 0.0);
    out.decrease[node] = ch.raw;  // SPEC 15.2: unpenalised
  }
  if (P_.debug) {
    dbg.resize(out.nodes.size(), K_);
    dbg.decrease[node] = ch.raw;
    dbg.decrease_pen[node] = ch.decrease;
    dbg.n_ties[node] = n_tied;
    dbg.w_missing[node] = static_cast<uint32_t>(w_missing);
  }
  stack_.push_back(StackItem{left + 1, mid, item.end, item.depth + 1, right_key(item.key)});
  stack_.push_back(StackItem{left, item.begin, mid, item.depth + 1, left_key(item.key)});
}

}  // namespace frf
