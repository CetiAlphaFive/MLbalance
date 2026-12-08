// Weighted regression trees (SPEC 16.3): grf's sample weights in frf().  The split
// criterion and the leaf estimates use w_i * omega_i; every count-based rule (min.node.size,
// min.bucket, alpha, the imbalance penalty, the default NA direction, absent factor
// levels) stays on the counts w_i.  A generic search (one per-code accumulation, then a
// sweep, as the causal path), so the tuned unweighted searches are untouched.
#include "fpcontract.h"  // first: see the header
#include "grow.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace frf {

namespace {
inline double wmidpoint(double p, double q) {
  const double m = p + (q - p) / 2;
  return m >= q ? p : m;
}
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
}  // namespace

// As consider(), with the unpenalised decrease given (SPEC 15.2).
void TreeBuilder::consider_raw(uint32_t pos, uint32_t a, uint32_t b, double dec, double raw,
                               uint32_t na) {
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

// SPEC 16.3 leaf: m = sum w (the estimation rows' count), Omega = sum w omega,
// Sy = sum w omega y; value = Sy / Omega (= m_y / m_1), NaN when |Omega| <= 1e-16 (no
// prediction) or m = 0 (empty); leaf_weight m_1 = Omega / m (NaN when empty).
void TreeBuilder::wreg_set_leaf(uint32_t node, double m, double om, double sy, Tree& out) {
  out.nodes[node].left = 0;
  out.nodes[node].var_flags = 0;
  out.nodes[node].value = (m == 0 || !(std::fabs(om) > 1e-16)) ? kNaN : sy / om;
  out.split_code[node] = kNoValue32;
  out.lweight[node] = m == 0 ? kNaN : om / m;
}

// The leaf of in-bag rows rows_[begin, end) (adaptive trees; SPEC 13's s = d root).
void TreeBuilder::wreg_leaf(uint32_t node, uint32_t begin, uint32_t end, Tree& out) {
  const double* y = d_.yreg;
  const double* sw = d_.sw;
  uint64_t N = 0;
  double om = 0.0, sy = 0.0;
  for (uint32_t i = begin; i < end; ++i) {
    const uint32_t r = rows_[i];
    const double wo = static_cast<double>(w_[r]) * sw[r];
    N += w_[r];
    om += wo;
    sy += wo * y[r];
  }
  wreg_set_leaf(node, static_cast<double>(N), om, sy, out);
  if (P_.debug) {
    out.dbg.wsum[node] = om;
    out.dbg.wysum[node] = sy;
  }
}

void TreeBuilder::process_wreg(const StackItem& item, Tree& out) {
  const uint32_t node = item.node;
  Stream rng(item.key);
  const uint32_t m = item.end - item.begin;
  const uint32_t* rows = rows_.data() + item.begin;
  const double* y = d_.yreg;
  const double* sw = d_.sw;
  // Payload: counts w, w omega, its positivity; the node's weighted mean mu.
  uint64_t N = 0;
  uint32_t npos = 0;
  double om = 0.0, sy = 0.0;
  double lo = std::numeric_limits<double>::infinity(), hi = -lo;
  for (uint32_t i = 0; i < m; ++i) {
    const uint32_t r = rows[i];
    const uint32_t wi = w_[r];
    const double wo = static_cast<double>(wi) * sw[r];
    pw_[i] = wi;
    cw_[i] = wo;
    cpos_[i] = wo > 0;
    npos += wo > 0;
    N += wi;
    om += wo;
    sy += wo * y[r];
    lo = std::min(lo, y[r]);
    hi = std::max(hi, y[r]);
  }
  const double mu = om > 0 ? sy / om : 0.0;
  double st = 0.0, ss = 0.0;
  for (uint32_t i = 0; i < m; ++i) {
    const double dl = y[rows[i]] - mu;
    const double v = cw_[i] * dl;
    crho_[i] = v;
    st += v;
    ss += v * dl;
  }
  N_ = N;
  wW_ = om;
  wP_ = npos;
  Stot_ = st;
  SS_ = ss;
  if (fix_node_ != kNoValue32) {
    // the left child of fix_node_: the parent's default NA direction (SPEC 11.3, counts)
    if (2 * N_ < fix_N_) out.nodes[fix_node_].var_flags |= kNaRightBit;
    fix_node_ = kNoValue32;
  }
  TreeDebug& dbg = out.dbg;
  if (P_.debug) {
    dbg.depth[node] = item.depth;
    dbg.size[node] = static_cast<uint32_t>(N_);
    dbg.n_rows[node] = m;
    dbg.wsum[node] = om;
    dbg.wysum[node] = sy;
  }
  if (N_ <= P_.min_node_size || (P_.max_depth > 0 && item.depth >= P_.max_depth) || lo == hi) {
    wreg_set_leaf(node, static_cast<double>(N_), om, sy, out);
    return;
  }

  // mtry (SPEC 4 / 15.3), as process()
  const uint32_t p = static_cast<uint32_t>(d_.p);
  uint32_t mtry;
  if (vsel_) {  // SPEC 22.4
    mtry = draw_select(rng);
  } else {
    mtry = node_mtry(rng);
    for (uint32_t k = 0; k < mtry; ++k) {
      const uint32_t j = k + rng.bounded(p - k);
      std::swap(perm_[k], perm_[j]);
      swaps_[k] = j;
      vars_[k] = perm_[k];
    }
    for (uint32_t k = mtry; k-- > 0;) std::swap(perm_[k], perm_[swaps_[k]]);
  }
  if (P_.debug) {
    dbg.mtry_start[node] = static_cast<uint32_t>(dbg.mtry_flat.size());
    dbg.mtry_len[node] = static_cast<int32_t>(mtry);
    dbg.mtry_flat.insert(dbg.mtry_flat.end(), vars_.begin(), vars_.begin() + mtry);
  }

  tol_ = 1e-12 * SS_;
  best_ = -std::numeric_limits<double>::infinity();
  cands_.clear();
  if (P_.alpha > 0) {  // SPEC 15.1 (counts)
    const double k = std::ceil(P_.alpha * static_cast<double>(N_));
    mb_ = std::max<uint64_t>(P_.min_bucket, static_cast<uint64_t>(k));
  }
  if (reg_) reg_node(mtry, item.depth, 0.0);  // SPEC 22.6 (regression: parent term 0)
  for (uint32_t pos = 0; pos < mtry; ++pos) {
    const uint32_t var = vars_[pos];
    if (d_.codes->is_factor[var])
      wreg_search_factor(pos, var, item.begin, item.end);
    else
      wreg_search_var(pos, var, item.begin, item.end);
  }
  if (cands_.empty() || (P_.imbalance > 0 && !(best_ > 0))) {  // SPEC 15.2 gain rule
    wreg_set_leaf(node, static_cast<double>(N_), om, sy, out);
    return;
  }

  const uint32_t n_tied = static_cast<uint32_t>(cands_.size());
  const Candidate ch = cands_[n_tied > 1 ? rng.bounded(n_tied) : 0];
  const uint32_t var = vars_[ch.pos];
  reg_mark(var);  // SPEC 22.6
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
    const std::vector<double>& hiv = d_.codes->hi[var];
    const std::vector<double>& lov = d_.codes->lo[var];
    sv = wmidpoint(hiv[ch.a], lov[ch.b]);
    sc = static_cast<uint32_t>(
        std::upper_bound(hiv.begin() + ch.a, hiv.begin() + ch.b, sv) - hiv.begin() - 1);
    const uint32_t t = sc + 1;  // straddle rule (binned mode only; SPEC 5)
    if (t < ch.b && lov[t] <= sv) {
      const double L = wmidpoint(hiv[sc], lov[t]);
      const double U = wmidpoint(hiv[t], lov[t + 1]);
      if (sv - L <= U - sv) {
        sv = L;
      } else {
        sv = U;
        sc = t;
      }
    }
  }
  uint64_t w_missing = 0;
  if (P_.debug && has_na_[var])
    with_column(*d_.codes, var, [&](auto col) {
      for (uint32_t i = item.begin; i < item.end; ++i)
        if (col[rows_[i]] == nc) w_missing += w_[rows_[i]];
    });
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
  out.lweight.resize(out.nodes.size(), kNaN);
  const bool na_right = fac ? fac_na_right : (ch.na == kNaRight || ch.na == kNaOnly);
  out.nodes[node] = Node{left, var | (na_right ? kNaRightBit : 0u) | (fac ? kFactorBit : 0u), sv};
  out.split_code[node] = sc;
  if (ch.na == kNaDefault) {
    fix_node_ = node;
    fix_N_ = N_;
  }
  if (keep_dec_) {
    out.decrease.resize(out.nodes.size(), 0.0);
    out.decrease[node] = ch.raw;  // SPEC 16.3: the weighted decrease, unpenalised
  }
  if (P_.debug) {
    dbg.resize(out.nodes.size(), 0);
    dbg.resize_weighted(out.nodes.size());
    dbg.decrease[node] = ch.raw;
    dbg.decrease_pen[node] = ch.decrease;
    dbg.n_ties[node] = n_tied;
    dbg.w_missing[node] = static_cast<uint32_t>(w_missing);
  }
  stack_.push_back(StackItem{left + 1, mid, item.end, item.depth + 1, right_key(item.key)});
  stack_.push_back(StackItem{left, item.begin, mid, item.depth + 1, left_key(item.key)});
}

// One candidate (SPEC 16.3) from its left side: NL counts, pL rows with w omega > 0, WL =
// Omega_L, SL = sum w omega (y - mu).  Omega_L <= 0 or Omega_R <= 0 (pL = 0 or pR = 0) is
// inadmissible.
inline void TreeBuilder::wreg_eval(uint32_t pos, uint32_t a, uint32_t b, uint32_t na, uint64_t NL,
                                   uint32_t pL, double WL, double SL) {
  const uint64_t NR = N_ - NL;
  if (NL < mb_ || NR < mb_) return;
  if (pL == 0 || pL == wP_) return;
  const double WR = wW_ - WL, SR = Stot_ - SL;
  const double raw = SL * SL / WL + SR * SR / WR;
  const double lam = P_.imbalance;
  double dec =
      lam > 0 ? raw - lam * (1.0 / static_cast<double>(NL) + 1.0 / static_cast<double>(NR)) : raw;
  if (reg_) dec = reg_apply(pos, dec);  // SPEC 22.6
  consider_raw(pos, a, b, dec, raw, na);
}

void TreeBuilder::wreg_search_var(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end) {
  const uint32_t m = end - begin;
  const uint32_t nc = d_.codes->n_codes[var];
  const bool col_na = has_na_[var] != 0;
  uint32_t k = 0, mn = ~0u, mx = 0;
  uint64_t naN = 0;
  uint32_t naP = 0;
  double naS = 0.0, naW = 0.0;
  with_column(*d_.codes, var, [&](auto col) {
    const uint32_t* rows = rows_.data() + begin;
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t c = col[rows[i]];
      if (col_na && c == nc) {
        naN += pw_[i];
        naP += cpos_[i];
        naS += crho_[i];
        naW += cw_[i];
        continue;
      }
      keys_[k++] = (static_cast<uint64_t>(c) << 32) | i;
      mn = std::min(mn, c);
      mx = std::max(mx, c);
    }
  });
  if (k == 0 || mn == mx) {
    if (k == 0 || naN == 0) return;
  }
  // Per-code totals, codes ascending (bins over a small range, else sorted keys); each code
  // sums its rows in local-index order.
  uint32_t q = 0;
  const uint32_t range = mx - mn + 1;
  if (range <= 2 * k + 64) {
    for (uint32_t j = 0; j < k; ++j) {
      const uint32_t c = static_cast<uint32_t>(keys_[j] >> 32) - mn;
      const uint32_t i = static_cast<uint32_t>(keys_[j]);
      cbn_[c] += pw_[i];
      cbp_[c] += cpos_[i];
      cbS_[c] += crho_[i];
      cbW_[c] += cw_[i];
    }
    for (uint32_t c = 0; c < range; ++c) {
      if (cbn_[c] == 0) continue;
      qcode_[q] = c + mn;
      qn_[q] = cbn_[c];
      qp_[q] = cbp_[c];
      qS_[q] = cbS_[c];
      qW_[q] = cbW_[c];
      ++q;
      cbn_[c] = cbp_[c] = 0;
      cbS_[c] = cbW_[c] = 0.0;
    }
  } else {
    std::sort(keys_.begin(), keys_.begin() + k);
    uint32_t prev = ~0u;
    for (uint32_t j = 0; j < k; ++j) {
      const uint32_t c = static_cast<uint32_t>(keys_[j] >> 32);
      const uint32_t i = static_cast<uint32_t>(keys_[j]);
      if (c != prev) {
        qcode_[q] = c;
        qn_[q] = qp_[q] = 0;
        qS_[q] = qW_[q] = 0.0;
        ++q;
        prev = c;
      }
      qn_[q - 1] += pw_[i];
      qp_[q - 1] += cpos_[i];
      qS_[q - 1] += crho_[i];
      qW_[q - 1] += cw_[i];
    }
  }
  // Sweep (SPEC 11.3 canonical order).
  uint64_t nL = 0;
  uint32_t pL = 0;
  double SL = 0.0, WL = 0.0;
  for (uint32_t j = 0; j + 1 < q; ++j) {
    nL += qn_[j];
    pL += qp_[j];
    SL += qS_[j];
    WL += qW_[j];
    if (naN == 0) {
      wreg_eval(pos, qcode_[j], qcode_[j + 1], kNaDefault, nL, pL, WL, SL);
    } else {
      wreg_eval(pos, qcode_[j], qcode_[j + 1], kNaLeft, nL + naN, pL + naP, WL + naW, SL + naS);
      wreg_eval(pos, qcode_[j], qcode_[j + 1], kNaRight, nL, pL, WL, SL);
    }
  }
  if (naN > 0 && q >= 1)
    wreg_eval(pos, 0, 0, kNaOnly, N_ - naN, wP_ - naP, wW_ - naW, Stot_ - naS);
}

void TreeBuilder::wreg_search_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end) {
  // SPEC 11.4 ordered search with weights: the present categories (count > 0; NA = k_j)
  // by their weighted mean of the centred y, sum w omega (y - mu) / sum w omega, ascending
  // (0 for a category without positive weight), ties by category index.
  const uint32_t m = end - begin;
  uint32_t q = 0;
  with_column(*d_.codes, var, [&](auto col) {
    const uint32_t* rows = rows_.data() + begin;
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t c = col[rows[i]];
      if (cbn_[c] == 0) fcat_[q++] = c;
      cbn_[c] += pw_[i];
      cbp_[c] += cpos_[i];
      cbS_[c] += crho_[i];
      cbW_[c] += cw_[i];
    }
  });
  fkey_.resize(q);
  for (uint32_t j = 0; j < q; ++j) {
    const uint32_t c = fcat_[j];
    fkey_[j] = FacKey{cbp_[c] > 0 ? cbS_[c] / cbW_[c] : 0.0, c, j};
  }
  std::sort(fkey_.begin(), fkey_.end(), [](const FacKey& a, const FacKey& b) {
    return a.s < b.s || (a.s == b.s && a.c < b.c);
  });
  std::vector<uint32_t>& order = fac_order_[pos];
  order.resize(q);
  uint64_t nL = 0;
  uint32_t pL = 0;
  double SL = 0.0, WL = 0.0;
  for (uint32_t r = 0; r < q; ++r) {
    const uint32_t c = fkey_[r].c;
    order[r] = c;
    if (r + 1 < q) {
      nL += cbn_[c];
      pL += cbp_[c];
      SL += cbS_[c];
      WL += cbW_[c];
      wreg_eval(pos, r + 1, 0, kFactorPrefix, nL, pL, WL, SL);
    }
  }
  for (uint32_t j = 0; j < q; ++j) {
    const uint32_t c = fcat_[j];
    cbn_[c] = cbp_[c] = 0;
    cbS_[c] = cbW_[c] = 0.0;
  }
}

}  // namespace frf
