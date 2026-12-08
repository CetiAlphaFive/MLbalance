// Weighted Gini trees (SPEC 22.5): ranger's class weights and grf's sample weights in a
// classification or probability frf().  With W_k = sum w omega [y = k] over a side and
// N its count,  score = sum_k c_k W_Lk^2 / N_L + sum_k c_k W_Rk^2 / N_R  and the decrease
// subtracts the parent term P = sum_k c_k W_k^2 / N.  Every count-based rule stays on the
// counts w.  A generic search (one per-code accumulation, then a sweep, as wreg.cpp), so
// the tuned integer searches are untouched.
#include "fpcontract.h"  // first: see the header
#include "grow.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <numeric>

namespace frf {

namespace {
inline double gmidpoint(double p, double q) {
  const double m = p + (q - p) / 2;
  return m >= q ? p : m;
}
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
}  // namespace

// Payload of rows_[begin, end): counts pw_, classes pcls_, w omega gwo_; the node's N_,
// class counts Nk_ and weighted class sums gW_.
void TreeBuilder::wcls_payload(uint32_t begin, uint32_t end) {
  const uint32_t m = end - begin;
  const uint32_t* rows = rows_.data() + begin;
  const int* y = d_.ycls;
  const double* sw = d_.sw;
  std::fill(Nk_.begin(), Nk_.end(), 0);
  std::fill(gW_.begin(), gW_.end(), 0.0);
  uint64_t N = 0;
  for (uint32_t i = 0; i < m; ++i) {
    const uint32_t r = rows[i];
    const uint32_t wi = w_[r];
    const uint32_t k = static_cast<uint32_t>(y[r]);
    const double wo = sw ? static_cast<double>(wi) * sw[r] : static_cast<double>(wi);
    pw_[i] = wi;
    pcls_[i] = k;
    gwo_[i] = wo;
    Nk_[k] += wi;
    gW_[k] += wo;
    N += wi;
  }
  N_ = N;
}

// SPEC 22.5 leaf from m (the estimation rows' count) and the weighted class sums W: the
// label argmax_k c_k W_k (ties uniform on rng), NaN when empty or, with sample weights,
// when |sum W| <= 1e-16; probability: p_k = W_k / Omega; leaf_weight Omega / m.
void TreeBuilder::wcls_set_leaf(uint32_t node, double m, const double* W, Stream* rng,
                                Tree& out) {
  double om = 0.0;
  for (uint32_t k = 0; k < K_; ++k) om += W[k];
  const bool none = m == 0 || !(std::fabs(om) > 1e-16);
  double value = kNaN;
  if (!none) {
    double best = -std::numeric_limits<double>::infinity();
    uint32_t n_best = 0;
    for (uint32_t k = 0; k < K_; ++k) {
      const double v = gc_[k] * W[k];
      if (v > best) {
        best = v;
        n_best = 1;
      } else if (v == best) {
        ++n_best;
      }
    }
    uint32_t pick = n_best > 1 ? rng->bounded(n_best) : 0;
    for (uint32_t k = 0; k < K_; ++k)
      if (gc_[k] * W[k] == best) {
        if (pick == 0) {
          value = static_cast<double>(k);
          break;
        }
        --pick;
      }
  }
  out.nodes[node] = Node{0, 0, value};
  out.split_code[node] = kNoValue32;
  if (P_.probability) {
    if (out.lprob.size() < out.nodes.size() * K_) out.lprob.resize(out.nodes.size() * K_, 0.0);
    double* pk = &out.lprob[static_cast<size_t>(node) * K_];
    for (uint32_t k = 0; k < K_; ++k) pk[k] = none ? kNaN : W[k] / om;
  }
  if (P_.weighted) out.lweight[node] = m == 0 ? kNaN : om / m;
}

// A growth leaf from the node's payload.
void TreeBuilder::wcls_leaf(uint32_t node, Stream& rng, Tree& out) {
  if (P_.honesty) {  // the J2 class tie-break continues this stream (SPEC 6 / 13)
    if (leaf_rng_.size() < out.nodes.size()) leaf_rng_.resize(out.nodes.size());
    leaf_rng_[node] = rng;
  }
  wcls_set_leaf(node, static_cast<double>(N_), gW_.data(), &rng, out);
}

void TreeBuilder::process_wcls(const StackItem& item, Tree& out) {
  const uint32_t node = item.node;
  Stream rng(item.key);
  const uint32_t m = item.end - item.begin;
  wcls_payload(item.begin, item.end);
  if (fix_node_ != kNoValue32) {
    // the left child of fix_node_: the parent's default NA direction (SPEC 11.3, counts)
    if (2 * N_ < fix_N_) out.nodes[fix_node_].var_flags |= kNaRightBit;
    fix_node_ = kNoValue32;
  }
  double om = 0.0, P = 0.0;
  for (uint32_t k = 0; k < K_; ++k) {
    om += gW_[k];
    P += gc_[k] * gW_[k] * gW_[k];
  }
  P /= static_cast<double>(N_);
  gP_ = P;
  TreeDebug& dbg = out.dbg;
  if (P_.debug) {
    dbg.depth[node] = item.depth;
    dbg.size[node] = static_cast<uint32_t>(N_);
    dbg.n_rows[node] = m;
    for (uint32_t k = 0; k < K_; ++k)
      dbg.counts[static_cast<size_t>(node) * K_ + k] = static_cast<uint32_t>(Nk_[k]);
    if (P_.weighted) dbg.wsum[node] = om;
  }
  uint32_t nonzero = 0;
  for (uint32_t k = 0; k < K_; ++k) nonzero += Nk_[k] > 0;
  if (N_ <= P_.min_node_size || (P_.max_depth > 0 && item.depth >= P_.max_depth) ||
      (nonzero <= 1 && !P_.pure_split) ||  // SPEC 22.8
      (!P_.min_node_class.empty() && class_too_small()) ||
      (!P_.min_bucket_class.empty() && bucket_blocked())) {  // SPEC 31.2
    wcls_leaf(node, rng, out);
    return;
  }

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
  tol_ = 1e-12 * P;
  best_ = -std::numeric_limits<double>::infinity();
  cands_.clear();
  if (P_.alpha > 0) {  // SPEC 15.1 (counts)
    const double k = std::ceil(P_.alpha * static_cast<double>(N_));
    mb_ = std::max<uint64_t>(P_.min_bucket, static_cast<uint64_t>(k));
  }
  if (reg_) reg_node(mtry, item.depth, P);  // SPEC 22.6
  for (uint32_t pos = 0; pos < mtry; ++pos) {
    const uint32_t var = vars_[pos];
    if (d_.codes->is_factor[var])
      wcls_search_factor(pos, var, item.begin, item.end);
    else
      wcls_search_var(pos, var, item.begin, item.end);
  }
  // SPEC 15.2 gain rule; SPEC 22.8: probability_frf adds the parent term back (grf's score)
  if (cands_.empty() || (P_.imbalance > 0 && !(best_ + (P_.pure_split ? P : 0.0) > 0))) {
    wcls_leaf(node, rng, out);
    return;
  }

  const uint32_t n_tied = static_cast<uint32_t>(cands_.size());
  const bool first_wins = nonzero <= 1;  // SPEC 22.8 (only reached with pure_split)
  const Candidate ch = cands_[n_tied > 1 && !first_wins ? rng.bounded(n_tied) : 0];
  const uint32_t var = vars_[ch.pos];
  reg_mark(var);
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
    sv = gmidpoint(hiv[ch.a], lov[ch.b]);
    sc = static_cast<uint32_t>(
        std::upper_bound(hiv.begin() + ch.a, hiv.begin() + ch.b, sv) - hiv.begin() - 1);
    const uint32_t t = sc + 1;  // straddle rule (binned mode only; SPEC 5)
    if (t < ch.b && lov[t] <= sv) {
      const double L = gmidpoint(hiv[sc], lov[t]);
      const double U = gmidpoint(hiv[t], lov[t + 1]);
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
  if (P_.weighted) out.lweight.resize(out.nodes.size(), kNaN);
  const bool na_right = fac ? fac_na_right : (ch.na == kNaRight || ch.na == kNaOnly);
  out.nodes[node] = Node{left, var | (na_right ? kNaRightBit : 0u) | (fac ? kFactorBit : 0u), sv};
  out.split_code[node] = sc;
  if (ch.na == kNaDefault) {
    fix_node_ = node;
    fix_N_ = N_;
  }
  if (keep_dec_) {
    out.decrease.resize(out.nodes.size(), 0.0);
    out.decrease[node] = ch.raw;
  }
  if (P_.debug) {
    dbg.resize(out.nodes.size(), K_);
    if (P_.weighted) dbg.resize_weighted(out.nodes.size());
    dbg.decrease[node] = ch.raw;
    dbg.decrease_pen[node] = ch.decrease;
    dbg.n_ties[node] = n_tied;
    dbg.w_missing[node] = static_cast<uint32_t>(w_missing);
  }
  stack_.push_back(StackItem{left + 1, mid, item.end, item.depth + 1, right_key(item.key)});
  stack_.push_back(StackItem{left, item.begin, mid, item.depth + 1, left_key(item.key)});
}

// One candidate from its left side: NL counts, WL its weighted class sums.
inline void TreeBuilder::wcls_eval(uint32_t pos, uint32_t a, uint32_t b, uint32_t na, uint64_t NL,
                                   const double* WL) {
  const uint64_t NR = N_ - NL;
  if (NL < mb_ || NR < mb_) return;
  if (!P_.min_bucket_class.empty()) {  // SPEC 31.2: WL are counts (no sample weights)
    for (uint32_t k = 0; k < K_; ++k) {
      const double b = static_cast<double>(P_.min_bucket_class[k]);
      if (WL[k] < b || gW_[k] - WL[k] < b) return;
    }
  }
  double sL = 0.0, sR = 0.0;
  for (uint32_t k = 0; k < K_; ++k) {
    const double L = WL[k], R = gW_[k] - WL[k];
    sL += gc_[k] * L * L;
    sR += gc_[k] * R * R;
  }
  const double nl = static_cast<double>(NL), nr = static_cast<double>(NR);
  const double raw = sL / nl + sR / nr - gP_;
  double dec = P_.imbalance > 0 ? raw - P_.imbalance * (1.0 / nl + 1.0 / nr) : raw;
  if (reg_) dec = reg_apply(pos, dec);  // SPEC 22.6
  consider_raw(pos, a, b, dec, raw, na);
}

void TreeBuilder::wcls_search_var(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end) {
  const uint32_t m = end - begin;
  const uint32_t K = K_;
  const uint32_t nc = d_.codes->n_codes[var];
  const bool col_na = has_na_[var] != 0;
  uint32_t k = 0, mn = ~0u, mx = 0;
  uint64_t naN = 0;
  double* naW = gnaW_.data();
  std::fill(gnaW_.begin(), gnaW_.end(), 0.0);
  with_column(*d_.codes, var, [&](auto col) {
    const uint32_t* rows = rows_.data() + begin;
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t c = col[rows[i]];
      if (col_na && c == nc) {
        naN += pw_[i];
        naW[pcls_[i]] += gwo_[i];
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
  // Per-code totals, codes ascending; each code sums its rows in local-index order.
  uint32_t q = 0;
  double* qW = gqW_.data();
  const uint32_t range = mx - mn + 1;
  if (range <= 2 * k + 64) {
    double* bW = gbW_.data();
    for (uint32_t j = 0; j < k; ++j) {
      const uint32_t c = static_cast<uint32_t>(keys_[j] >> 32) - mn;
      const uint32_t i = static_cast<uint32_t>(keys_[j]);
      cbn_[c] += pw_[i];
      bW[static_cast<size_t>(c) * K + pcls_[i]] += gwo_[i];
    }
    for (uint32_t c = 0; c < range; ++c) {
      if (cbn_[c] == 0) continue;
      qcode_[q] = c + mn;
      qn_[q] = cbn_[c];
      double* bc = bW + static_cast<size_t>(c) * K;
      std::memcpy(qW + static_cast<size_t>(q) * K, bc, K * sizeof(double));
      std::fill(bc, bc + K, 0.0);
      cbn_[c] = 0;
      ++q;
    }
  } else {
    std::sort(keys_.begin(), keys_.begin() + k);
    uint32_t prev = ~0u;
    for (uint32_t j = 0; j < k; ++j) {
      const uint32_t c = static_cast<uint32_t>(keys_[j] >> 32);
      const uint32_t i = static_cast<uint32_t>(keys_[j]);
      if (c != prev) {
        qcode_[q] = c;
        qn_[q] = 0;
        std::fill(qW + static_cast<size_t>(q) * K, qW + static_cast<size_t>(q + 1) * K, 0.0);
        ++q;
        prev = c;
      }
      qn_[q - 1] += pw_[i];
      qW[static_cast<size_t>(q - 1) * K + pcls_[i]] += gwo_[i];
    }
  }
  // Sweep (SPEC 11.3 canonical order: per threshold NA left, then NA right; NA only last).
  double* WL = gL_.data();
  double* W2 = gL2_.data();
  std::fill(gL_.begin(), gL_.end(), 0.0);
  uint64_t nL = 0;
  for (uint32_t j = 0; j + 1 < q; ++j) {
    nL += qn_[j];
    const double* qj = qW + static_cast<size_t>(j) * K;
    for (uint32_t c = 0; c < K; ++c) WL[c] += qj[c];
    if (naN == 0) {
      wcls_eval(pos, qcode_[j], qcode_[j + 1], kNaDefault, nL, WL);
    } else {
      for (uint32_t c = 0; c < K; ++c) W2[c] = WL[c] + naW[c];
      wcls_eval(pos, qcode_[j], qcode_[j + 1], kNaLeft, nL + naN, W2);
      wcls_eval(pos, qcode_[j], qcode_[j + 1], kNaRight, nL, WL);
    }
  }
  if (naN > 0 && q >= 1) {
    for (uint32_t c = 0; c < K; ++c) W2[c] = gW_[c] - naW[c];
    wcls_eval(pos, 0, 0, kNaOnly, N_ - naN, W2);
  }
}

// Factor columns: categories (present; NA = n_codes) ordered by their projection on the
// first principal component of V_ik = sqrt(c_k) W_ik / n_i (weights n_i), ties by
// category; prefix candidates.
void TreeBuilder::wcls_search_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end) {
  const uint32_t m = end - begin;
  const uint32_t K = K_;
  double* bW = gbW_.data();
  uint32_t q = 0;
  with_column(*d_.codes, var, [&](auto col) {
    const uint32_t* rows = rows_.data() + begin;
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t c = col[rows[i]];
      if (cbn_[c] == 0) fcat_[q++] = c;
      cbn_[c] += pw_[i];
      bW[static_cast<size_t>(c) * K + pcls_[i]] += gwo_[i];
    }
  });
  if (q >= 2) {
    // V (q x K), its weighted mean and scatter S (K x K)
    pca_p_.assign(static_cast<size_t>(q) * K, 0.0);
    pca_S_.assign(static_cast<size_t>(K) * K, 0.0);
    pca_u_.assign(K, 0.0);
    double* V = pca_p_.data();
    double* S = pca_S_.data();
    double* vb = pca_u_.data();
    const double N = static_cast<double>(N_);
    for (uint32_t i = 0; i < q; ++i) {
      const uint32_t c = fcat_[i];
      const double ni = static_cast<double>(cbn_[c]);
      for (uint32_t k = 0; k < K; ++k) {
        V[static_cast<size_t>(i) * K + k] = std::sqrt(gc_[k]) * bW[static_cast<size_t>(c) * K + k] / ni;
        vb[k] += ni * V[static_cast<size_t>(i) * K + k];
      }
    }
    for (uint32_t k = 0; k < K; ++k) vb[k] /= N;
    for (uint32_t i = 0; i < q; ++i) {
      const double ni = static_cast<double>(cbn_[fcat_[i]]);
      const double* v = V + static_cast<size_t>(i) * K;
      for (uint32_t a = 0; a < K; ++a) {
        const double da = ni * (v[a] - vb[a]);
        for (uint32_t b = a; b < K; ++b) S[a * K + b] += da * (v[b] - vb[b]);
      }
    }
    for (uint32_t a = 0; a < K; ++a)
      for (uint32_t b = 0; b < a; ++b) S[a * K + b] = S[b * K + a];
    uint32_t k0 = 0;
    for (uint32_t k = 1; k < K; ++k)
      if (S[k * K + k] > S[k0 * K + k0]) k0 = k;
    pca_v_.assign(2 * static_cast<size_t>(K), 0.0);
    double* ev = pca_v_.data();
    double* nv = ev + K;
    ev[k0] = 1.0;
    for (int it = 0; it < 64; ++it) {
      double nrm = 0.0;
      for (uint32_t a = 0; a < K; ++a) {
        double t = 0.0;
        for (uint32_t b = 0; b < K; ++b) t += S[a * K + b] * ev[b];
        nv[a] = t;
        nrm += t * t;
      }
      nrm = std::sqrt(nrm);
      if (nrm == 0.0) break;
      bool same = true;
      for (uint32_t a = 0; a < K; ++a) {
        nv[a] /= nrm;
        same = same && std::memcmp(nv + a, ev + a, sizeof(double)) == 0;
      }
      std::memcpy(ev, nv, K * sizeof(double));
      if (same) break;
    }
    fkey_.resize(q);
    for (uint32_t i = 0; i < q; ++i) {
      double t = 0.0;
      for (uint32_t k = 0; k < K; ++k) t += ev[k] * V[static_cast<size_t>(i) * K + k];
      fkey_[i] = FacKey{t, fcat_[i], i};
    }
    std::sort(fkey_.begin(), fkey_.end(), [](const FacKey& a, const FacKey& b) {
      return a.s < b.s || (a.s == b.s && a.c < b.c);
    });
    std::vector<uint32_t>& order = fac_order_[pos];
    order.resize(q);
    double* WL = gL_.data();
    std::fill(gL_.begin(), gL_.end(), 0.0);
    uint64_t nL = 0;
    for (uint32_t r = 0; r < q; ++r) {
      const uint32_t c = fkey_[r].c;
      order[r] = c;
      if (r + 1 < q) {
        nL += cbn_[c];
        const double* bc = bW + static_cast<size_t>(c) * K;
        for (uint32_t k = 0; k < K; ++k) WL[k] += bc[k];
        wcls_eval(pos, r + 1, 0, kFactorPrefix, nL, WL);
      }
    }
  }
  for (uint32_t j = 0; j < q; ++j) {
    const uint32_t c = fcat_[j];
    cbn_[c] = 0;
    std::fill(bW + static_cast<size_t>(c) * K, bW + static_cast<size_t>(c + 1) * K, 0.0);
  }
}

}  // namespace frf
