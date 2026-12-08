// Causal trees (SPEC 14): grf 2.6.1's causal forest, i.e. its instrumental forest with
// Z = W and reduced.form.weight = 0, on the centred data (Y - Y.hat, W - W.hat).
// Growth reuses the TreeBuilder's sampling scratch, mtry draw, tie rule (consider),
// default NA directions, factor partition, honest split / estimation and pruning; the
// split search is its own generic path (one per-code accumulation, then a sweep), so the
// tuned regression and classification paths are untouched.  The sample (CausalSampler,
// sample_grf) and the leaf statistics' dispatch are shared, in grfsample.cpp.
#include "fpcontract.h"  // first: see the header
#include "grow.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <numeric>

namespace frf {

namespace {
// mid(p, q) = p + (q - p) / 2, with the rounding guard of SPEC section 5.
inline double cmidpoint(double p, double q) {
  const double m = p + (q - p) / 2;
  return m >= q ? p : m;
}
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
}  // namespace

// A rounded product: the store keeps the compiler from fusing it into a later subtraction
// (FMA contraction), so a - rmul(b, b) is exactly 0 when a == b * b rounded (one estimation
// row: m_ww - m_w^2 = 0, SPEC 14.5 / 14.6).
double causal_rmul(double a, double b) {
  volatile double p = a * b;
  return p;
}

// ---- growth ----

// SPEC 14.5 / 16.4: (m_y, m_w, m_yw, m_ww, m_1) = the omega-weighted sums over the leaf's
// m estimation rows, each divided by m (sum first, then the division: with omega = 1,
// m_1 = 1 exactly).  An empty leaf has all five NaN; a leaf with |sum omega| <= 1e-16
// keeps its computed means but gives no prediction (prediction skips |m_1| <= 1e-16).
void TreeBuilder::causal_set_leaf(uint32_t node, double m, const double* sums, Tree& out) {
  double* ls = &out.lstats[kCausalLS * static_cast<size_t>(node)];
  double value = kNaN;
  if (m == 0) {
    ls[0] = ls[1] = ls[2] = ls[3] = ls[4] = kNaN;
  } else if (std::fabs(sums[4]) <= 1e-16) {
    // SPEC 16.10: the computed means (zeros when every omega is 0); no prediction
    for (size_t c = 0; c < kCausalLS; ++c) ls[c] = sums[c] / m;
  } else {
    ls[0] = sums[0] / m;
    ls[1] = sums[1] / m;
    ls[2] = sums[2] / m;
    ls[3] = sums[3] / m;
    ls[4] = sums[4] / m;
    const double den = causal_rmul(ls[3], ls[4]) - causal_rmul(ls[1], ls[1]);
    if (den != 0) value = (causal_rmul(ls[2], ls[4]) - causal_rmul(ls[0], ls[1])) / den;
  }
  out.nodes[node].left = 0;
  out.nodes[node].var_flags = 0;
  out.nodes[node].value = value;
  out.split_code[node] = kNoValue32;
}

// SPEC 23.2: (m_y, m_w, m_z, m_yz, m_wz, m_zz, m_1), as causal_set_leaf.  With Z = W the
// sums are the causal ones, so tau-hat is bit-identical.
void TreeBuilder::iv_set_leaf(uint32_t node, double m, const double* sums, Tree& out) {
  double* ls = &out.lstats[kIvLS * static_cast<size_t>(node)];
  double value = kNaN;
  if (m == 0) {
    for (size_t c = 0; c < kIvLS; ++c) ls[c] = kNaN;
  } else {
    for (size_t c = 0; c < kIvLS; ++c) ls[c] = sums[c] / m;
    if (std::fabs(sums[6]) > 1e-16) {
      const double den = causal_rmul(ls[4], ls[6]) - causal_rmul(ls[1], ls[2]);
      if (den != 0) value = (causal_rmul(ls[3], ls[6]) - causal_rmul(ls[0], ls[2])) / den;
    }
  }
  out.nodes[node].left = 0;
  out.nodes[node].var_flags = 0;
  out.nodes[node].value = value;
  out.split_code[node] = kNoValue32;
}

void TreeBuilder::causal_leaf(uint32_t node, uint32_t begin, uint32_t end, Tree& out) {
  if (P_.csurv) {  // SPEC 27.5
    double s[kCsLS] = {0.0, 0.0, 0.0};
    for (uint32_t i = begin; i < end; ++i) stat_accum(rows_[i], s);
    cs_set_leaf(node, static_cast<double>(end - begin), s, out);
    return;
  }
  if (P_.iv) {  // SPEC 23.2
    double s[kIvLS] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    for (uint32_t i = begin; i < end; ++i) stat_accum(rows_[i], s);
    iv_set_leaf(node, static_cast<double>(end - begin), s, out);
    return;
  }
  const double* y = d_.yreg;
  const double* z = d_.zins;
  const double* sw = d_.sw;
  double s[kCausalLS] = {0.0, 0.0, 0.0, 0.0, 0.0};
  for (uint32_t i = begin; i < end; ++i) {
    const uint32_t r = rows_[i];
    const double om = sw ? sw[r] : 1.0;
    s[0] += om * y[r];
    s[1] += om * z[r];
    s[2] += om * (y[r] * z[r]);
    s[3] += om * (z[r] * z[r]);
    s[4] += om;
  }
  causal_set_leaf(node, static_cast<double>(end - begin), s, out);
}

void TreeBuilder::grow_causal(uint32_t t, Tree& out) {
  out.nodes.clear();
  out.split_code.clear();
  out.bits.clear();
  out.decrease.clear();
  out.dbg = TreeDebug();
  out.hon = Tree::Honest();
  out.nodes.push_back(Node{0, 0, 0.0});
  out.split_code.push_back(kNoValue32);
  out.lstats.assign(lsw_, kNaN);
  if (P_.debug) {
    out.dbg.resize(1, 0);
    out.dbg.resize_causal(1);
  }
  fix_node_ = kNoValue32;
  const uint64_t tk = tree_key(P_.seed64, t);
  // SPEC 14.3 / 16.2: the sample (weights 1), increasing; OOB = not in it
  uint32_t m = sample_grf(t, tk, out);
  stack_.clear();
  if (P_.honesty && n_est_ == 0) {
    // SPEC 13, s = d (J2 empty): one leaf estimated from J1, no growth.  The debug export
    // still gets the root's relabelling and the first stop rule that holds (SPEC 14.11);
    // when none does (possible only with honesty.fraction > 0.5), code 1.
    if (P_.debug) {
      out.dbg.size[0] = m;
      out.dbg.n_rows[0] = m;
      out.dbg.est_size.assign(1, m);
      const CausalRelabel rl = causal_relabel(rows_.data(), m);
      const bool rule3 = rl.rule3;
      out.dbg.c_zbar[0] = rl.zbar;
      out.dbg.c_den[0] = rl.den;
      out.dbg.c_size[0] = rl.size_node;
      out.dbg.c_tau[0] = rule3 ? kNaN : rl.num / rl.den;
      out.dbg.wsum[0] = rl.W;
      out.dbg.c_stop[0] = m <= P_.min_node_size ? 1 : rule3 ? 3 : 1;
    }
    causal_leaf(0, 0, m, out);
    if (P_.debug) {
      out.hon.split_code = out.split_code;
      out.hon.dbg = out.dbg;
      out.hon.final_to_grown.assign(1, 0);
      out.hon.nodes = out.nodes;
    }
    return;
  }
  stack_.push_back(StackItem{0, 0, m, 0, root_key(tk)});
  while (!stack_.empty()) {
    const StackItem item = stack_.back();
    stack_.pop_back();
    process_causal(item, out);
  }
  relayout_bits(out);
  if (P_.honesty) honest_estimate(out);
}

// SPEC 14.4 / 16.4: the node's relabelling sums over its rows, in increasing row order:
// omega-weighted means y-bar, z-bar, num and den (omega = 1 reduces exactly to SPEC 14.4).
TreeBuilder::CausalRelabel TreeBuilder::causal_relabel(const uint32_t* rows, uint32_t m) const {
  const double* y = d_.yreg;
  const double* z = d_.zins;
  const double* sw = d_.sw;
  CausalRelabel o;
  double W = 0.0, sy = 0.0, sz = 0.0, sz2 = 0.0;
  for (uint32_t i = 0; i < m; ++i) {
    const uint32_t r = rows[i];
    const double om = sw ? sw[r] : 1.0;
    W += om;
    sy += om * y[r];
    sz += om * z[r];
    sz2 += om * (z[r] * z[r]);
  }
  o.W = W;
  o.sz = sz;
  o.sz2 = sz2;
  o.ybar = sy / W;
  o.zbar = sz / W;
  double num = 0.0, den = 0.0;
  for (uint32_t i = 0; i < m; ++i) {
    const uint32_t r = rows[i];
    const double om = sw ? sw[r] : 1.0;
    const double dz = z[r] - o.zbar;
    num += om * (dz * (y[r] - o.ybar));
    den += om * (dz * dz);
  }
  o.num = num;
  o.den = den;
  o.size_node = sz2 - sz * sz / W;
  o.rule3 = !(W > 1e-16) || std::fabs(den) <= 1e-10;
  return o;
}

// SPEC 23.2: grf's InstrumentalRelabelingStrategy with omega-weighted means; z-bar, the
// sizes and sz / sz2 are on the raw instrument (the split rule's), num / den on the
// regularised one.  With Z = W and rfw = 0 every sum is causal_relabel's.
TreeBuilder::CausalRelabel TreeBuilder::iv_relabel(const uint32_t* rows, uint32_t m) const {
  const double* y = d_.yreg;
  const double* z = d_.zins;
  const double* w = d_.wtr;
  const double* sw = d_.sw;
  const double rf = d_.rfw;
  CausalRelabel o;
  double W = 0.0, sy = 0.0, sz = 0.0, sz2 = 0.0, sws = 0.0;
  for (uint32_t i = 0; i < m; ++i) {
    const uint32_t r = rows[i];
    const double om = sw ? sw[r] : 1.0;
    W += om;
    sy += om * y[r];
    sz += om * z[r];
    sz2 += om * (z[r] * z[r]);
    sws += om * w[r];
  }
  o.W = W;
  o.sz = sz;
  o.sz2 = sz2;
  o.ybar = sy / W;
  o.zbar = sz / W;
  o.wbar = sws / W;
  o.rbar = rf == 0 ? o.zbar : (1 - rf) * o.zbar + rf * o.wbar;
  double num = 0.0, den = 0.0;
  for (uint32_t i = 0; i < m; ++i) {
    const uint32_t r = rows[i];
    const double om = sw ? sw[r] : 1.0;
    const double zr = rf == 0 ? z[r] : (1 - rf) * z[r] + rf * w[r];
    const double dz = zr - o.rbar;
    num += om * (dz * (y[r] - o.ybar));
    den += om * (dz * (w[r] - o.wbar));
  }
  o.num = num;
  o.den = den;
  o.size_node = sz2 - sz * sz / W;
  o.rule3 = !(W > 1e-16) || std::fabs(den) <= 1e-10;
  return o;
}

void TreeBuilder::process_causal(const StackItem& item, Tree& out) {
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
  TreeDebug& dbg = out.dbg;
  if (P_.debug) {
    dbg.depth[node] = item.depth;
    dbg.size[node] = m;
    dbg.n_rows[node] = m;
  }
  const bool rule1 = N_ <= P_.min_node_size;
  const bool rule2 = P_.max_depth > 0 && item.depth >= P_.max_depth;
  auto leaf = [&](uint8_t code) {
    if (P_.debug) dbg.c_stop[node] = code;
    causal_leaf(node, item.begin, item.end, out);
  };
  if ((rule1 || rule2) && !P_.debug) {
    leaf(rule1 ? 1 : 2);
    return;
  }

  // Relabelling (SPEC 14.4 / 16.4; 23.2), sums in increasing row order.
  const CausalRelabel rl = P_.csurv ? cs_relabel(rows, m)  // SPEC 27.4
                          : P_.iv ? iv_relabel(rows, m) : causal_relabel(rows, m);
  const double zbar = rl.zbar, size_node = rl.size_node;
  const bool rule3 = rl.rule3;
  if (P_.debug) {
    dbg.c_zbar[node] = zbar;
    dbg.c_den[node] = rl.den;
    dbg.c_size[node] = size_node;
    dbg.c_tau[node] = rule3 ? kNaN : rl.num / rl.den;
    dbg.wsum[node] = rl.W;
  }
  if (rule1 || rule2 || rule3) {
    leaf(rule1 ? 1 : rule2 ? 2 : 3);
    return;
  }
  const double* y = d_.yreg;
  const double* z = d_.zins;
  const double* sw = d_.sw;
  const double ybar = rl.ybar;
  const double tau = rl.num / rl.den;
  // Per local row: omega rho, omega z, omega z^2, omega, z < z-bar (rho itself is not
  // weighted; with omega = 1 every product is exact).
  double S = 0.0, SS = 0.0;
  uint32_t small = 0, npos = 0;
  // SPEC 23.2: rho from the regularised instrument and the treatment; the split statistics
  // below stay on the raw instrument z.
  const double* wt = d_.wtr;
  const double rf = d_.rfw, wbar = rl.wbar, rbar = rl.rbar;
  auto row = [&](uint32_t i, uint32_t r, double om, double rho) {
    const double orho = om * rho;
    crho_[i] = orho;
    cz_[i] = om * z[r];
    cz2_[i] = om * (z[r] * z[r]);
    cw_[i] = om;
    cpos_[i] = om > 0;
    npos += om > 0;
    const uint8_t sm = z[r] < zbar;
    csm_[i] = sm;
    small += sm;
    S += orho;
    SS += orho * rho;
  };
  if (P_.csurv) {
    // SPEC 27.4: rho = (num - den tau) / sum omega den; the event flags for the failure rule
    const double* den = d_.wtr;
    const double* fl = d_.cs_fail;
    const double sd = rl.den;
    uint32_t nf = 0;
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t r = rows[i];
      row(i, r, sw ? sw[r] : 1.0, (y[r] - den[r] * tau) / sd);
      const uint8_t f = fl[r] > 0.0;
      cfail_[i] = f;
      nf += f;
    }
    cF_ = nf;
  } else if (P_.iv) {
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t r = rows[i];
      const double zr = rf == 0 ? z[r] : (1 - rf) * z[r] + rf * wt[r];
      row(i, r, sw ? sw[r] : 1.0, (zr - rbar) * ((y[r] - ybar) - tau * (wt[r] - wbar)));
    }
  } else {
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t r = rows[i];
      const double dz = z[r] - zbar;
      row(i, r, sw ? sw[r] : 1.0, dz * ((y[r] - ybar) - tau * dz));
    }
  }
  cW_ = rl.W;
  cP_ = npos;
  const double sz = rl.sz, sz2 = rl.sz2;
  const double nd = static_cast<double>(m);
  cn_ = m;
  cc_ = small;
  cS_ = S;
  cZ_ = sz;
  cZ2_ = sz2;
  cmin_child_ = P_.alpha * size_node;
  {
    const double k = std::ceil(P_.alpha * nd);
    ckmin_ = k < 1.0 ? 1u : static_cast<uint32_t>(k);
  }

  // mtry (SPEC 4): partial Fisher-Yates on the identity permutation, undone afterwards.
  const uint32_t p = static_cast<uint32_t>(d_.p);
  const uint32_t mtry = node_mtry(rng);  // SPEC 15.3 (causal default: Poisson)
  for (uint32_t k = 0; k < mtry; ++k) {
    const uint32_t j = k + rng.bounded(p - k);
    std::swap(perm_[k], perm_[j]);
    swaps_[k] = j;
    vars_[k] = perm_[k];
  }
  for (uint32_t k = mtry; k-- > 0;) std::swap(perm_[k], perm_[swaps_[k]]);
  if (P_.debug) {
    dbg.mtry_start[node] = static_cast<uint32_t>(dbg.mtry_flat.size());
    dbg.mtry_len[node] = static_cast<int32_t>(mtry);
    dbg.mtry_flat.insert(dbg.mtry_flat.end(), vars_.begin(), vars_.begin() + mtry);
  }

  tol_ = 1e-12 * SS;
  best_ = -std::numeric_limits<double>::infinity();
  cands_.clear();
  for (uint32_t pos = 0; pos < mtry; ++pos) {
    const uint32_t var = vars_[pos];
    if (P_.csurv && P_.stabilize) {  // SPEC 27.4: the failure rule
      if (d_.codes->is_factor[var])
        cs_search_factor(pos, var, item.begin, item.end);
      else
        cs_search_var(pos, var, item.begin, item.end);
    } else if (d_.codes->is_factor[var])
      causal_search_factor(pos, var, item.begin, item.end);
    else
      causal_search_var(pos, var, item.begin, item.end);
  }
  if (cands_.empty()) {
    leaf(4);
    return;
  }
  if (!(best_ > 0)) {
    leaf(5);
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
    sv = cmidpoint(hi[ch.a], lo[ch.b]);
    sc = static_cast<uint32_t>(
        std::upper_bound(hi.begin() + ch.a, hi.begin() + ch.b, sv) - hi.begin() - 1);
    const uint32_t t = sc + 1;  // straddle rule (binned mode only; SPEC 5)
    if (t < ch.b && lo[t] <= sv) {
      const double L = cmidpoint(hi[sc], lo[t]);
      const double U = cmidpoint(hi[t], lo[t + 1]);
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
      for (uint32_t i = item.begin; i < item.end; ++i) w_missing += col[rows_[i]] == nc;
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
  out.lstats.resize(lsw_ * out.nodes.size(), kNaN);
  const bool na_right = fac ? fac_na_right : (ch.na == kNaRight || ch.na == kNaOnly);
  out.nodes[node] = Node{left, var | (na_right ? kNaRightBit : 0u) | (fac ? kFactorBit : 0u), sv};
  out.split_code[node] = sc;
  if (ch.na == kNaDefault) {
    fix_node_ = node;
    fix_N_ = N_;
  }
  if (P_.debug) {
    dbg.resize(out.nodes.size(), 0);
    dbg.resize_causal(out.nodes.size());
    dbg.decrease[node] = ch.decrease;  // SPEC 14.4: the decrease includes the penalty
    dbg.decrease_pen[node] = ch.decrease;
    dbg.n_ties[node] = n_tied;
    dbg.w_missing[node] = static_cast<uint32_t>(w_missing);
    dbg.c_stop[node] = 0;
  }
  stack_.push_back(StackItem{left + 1, mid, item.end, item.depth + 1, right_key(item.key)});
  stack_.push_back(StackItem{left, item.begin, mid, item.depth + 1, left_key(item.key)});
}

// One candidate (SPEC 14.4 / 16.4) from its left side; the right side is the node minus
// it.  Counts (n, small z, alpha) are row counts; Omega and the sums are omega-weighted.
// A side without a positive weight (pL = 0 or pR = 0: Omega <= 0) is inadmissible.
inline void TreeBuilder::causal_eval(uint32_t pos, uint32_t a, uint32_t b, uint32_t na,
                                     uint32_t nL, uint32_t cL, uint32_t pL, double WL, double SL,
                                     double ZL, double Z2L) {
  const uint32_t nR = cn_ - nL, cR = cc_ - cL;
  if (pL == 0 || pL == cP_) return;
  const double WR = cW_ - WL;
  const double lam = P_.imbalance;
  double aL, aR;
  if (P_.stabilize) {
    const uint64_t mns = P_.min_node_size;
    if (cL < mns || nL - cL < mns || cR < mns || nR - cR < mns) return;
    const double sizeL = Z2L - ZL * ZL / WL;
    if (sizeL < cmin_child_ || (lam > 0 && !(sizeL > 0))) return;
    const double ZR = cZ_ - ZL, Z2R = cZ2_ - Z2L;
    const double sizeR = Z2R - ZR * ZR / WR;
    if (sizeR < cmin_child_ || (lam > 0 && !(sizeR > 0))) return;
    aL = sizeL;
    aR = sizeR;
  } else {
    if (nL < ckmin_ || nR < ckmin_) return;
    aL = nL;
    aR = nR;
  }
  const double SR = cS_ - SL;
  double dec = SL * SL / WL + SR * SR / WR;
  if (lam > 0) dec -= lam * (1.0 / aL + 1.0 / aR);
  consider(pos, a, b, dec, na);
}

void TreeBuilder::causal_search_var(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end) {
  const uint32_t m = end - begin;
  const uint32_t nc = d_.codes->n_codes[var];
  const bool col_na = has_na_[var] != 0;
  // Missing rows set apart; the others' (code, local index) keys.
  uint32_t k = 0, mn = ~0u, mx = 0;
  uint32_t naN = 0, naC = 0, naP = 0;
  double naS = 0.0, naZ = 0.0, naZ2 = 0.0, naW = 0.0;
  with_column(*d_.codes, var, [&](auto col) {
    const uint32_t* rows = rows_.data() + begin;
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t c = col[rows[i]];
      if (col_na && c == nc) {
        ++naN;
        naC += csm_[i];
        naP += cpos_[i];
        naS += crho_[i];
        naZ += cz_[i];
        naZ2 += cz2_[i];
        naW += cw_[i];
        continue;
      }
      keys_[k++] = (static_cast<uint64_t>(c) << 32) | i;
      mn = std::min(mn, c);
      mx = std::max(mx, c);
    }
  });
  if (k == 0 || mn == mx) {
    // no threshold; with missing rows the NA-only split remains (q = 1)
    if (k == 0 || naN == 0) return;
  }
  // Per-code totals, codes ascending: count into bins over [mn, mx] when the range is
  // small, else sort the keys.  Either way each code sums its rows in local-index order.
  uint32_t q = 0;
  const uint32_t range = mx - mn + 1;
  if (range <= 2 * k + 64) {  // the bins are zero between calls
    for (uint32_t j = 0; j < k; ++j) {
      const uint32_t c = static_cast<uint32_t>(keys_[j] >> 32) - mn;
      const uint32_t i = static_cast<uint32_t>(keys_[j]);
      ++cbn_[c];
      cbc_[c] += csm_[i];
      cbp_[c] += cpos_[i];
      cbS_[c] += crho_[i];
      cbZ_[c] += cz_[i];
      cbZ2_[c] += cz2_[i];
      cbW_[c] += cw_[i];
    }
    for (uint32_t c = 0; c < range; ++c) {
      if (cbn_[c] == 0) continue;
      qcode_[q] = c + mn;
      qn_[q] = cbn_[c];
      qc_[q] = cbc_[c];
      qp_[q] = cbp_[c];
      qS_[q] = cbS_[c];
      qZ_[q] = cbZ_[c];
      qZ2_[q] = cbZ2_[c];
      qW_[q] = cbW_[c];
      ++q;
      cbn_[c] = cbc_[c] = cbp_[c] = 0;
      cbS_[c] = cbZ_[c] = cbZ2_[c] = cbW_[c] = 0.0;
    }
  } else {
    std::sort(keys_.begin(), keys_.begin() + k);
    uint32_t prev = ~0u;
    for (uint32_t j = 0; j < k; ++j) {
      const uint32_t c = static_cast<uint32_t>(keys_[j] >> 32);
      const uint32_t i = static_cast<uint32_t>(keys_[j]);
      if (c != prev) {
        qcode_[q] = c;
        qn_[q] = qc_[q] = qp_[q] = 0;
        qS_[q] = qZ_[q] = qZ2_[q] = qW_[q] = 0.0;
        ++q;
        prev = c;
      }
      ++qn_[q - 1];
      qc_[q - 1] += csm_[i];
      qp_[q - 1] += cpos_[i];
      qS_[q - 1] += crho_[i];
      qZ_[q - 1] += cz_[i];
      qZ2_[q - 1] += cz2_[i];
      qW_[q - 1] += cw_[i];
    }
  }
  // Sweep (SPEC 11.3 canonical order): thresholds ascending, NA-left then NA-right at each,
  // the NA-only split last.
  uint32_t nL = 0, cL = 0, pL = 0;
  double SL = 0.0, ZL = 0.0, Z2L = 0.0, WL = 0.0;
  for (uint32_t j = 0; j + 1 < q; ++j) {
    nL += qn_[j];
    cL += qc_[j];
    pL += qp_[j];
    SL += qS_[j];
    ZL += qZ_[j];
    Z2L += qZ2_[j];
    WL += qW_[j];
    if (naN == 0) {
      causal_eval(pos, qcode_[j], qcode_[j + 1], kNaDefault, nL, cL, pL, WL, SL, ZL, Z2L);
    } else {
      causal_eval(pos, qcode_[j], qcode_[j + 1], kNaLeft, nL + naN, cL + naC, pL + naP, WL + naW,
                  SL + naS, ZL + naZ, Z2L + naZ2);
      causal_eval(pos, qcode_[j], qcode_[j + 1], kNaRight, nL, cL, pL, WL, SL, ZL, Z2L);
    }
  }
  if (naN > 0 && q >= 1) {
    // every non-missing row LEFT: the node minus the missing rows
    causal_eval(pos, 0, 0, kNaOnly, cn_ - naN, cc_ - naC, cP_ - naP, cW_ - naW, cS_ - naS,
                cZ_ - naZ, cZ2_ - naZ2);
  }
}

void TreeBuilder::causal_search_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end) {
  // SPEC 11.4 ordered search: the present categories (levels, then NA = k_j) by their
  // omega-weighted mean rho ascending (0 for a category without positive weight), ties
  // by category index; the q - 1 prefixes go LEFT.
  const uint32_t m = end - begin;
  uint32_t q = 0;
  with_column(*d_.codes, var, [&](auto col) {
    const uint32_t* rows = rows_.data() + begin;
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t c = col[rows[i]];
      if (cbn_[c] == 0) fcat_[q++] = c;
      ++cbn_[c];
      cbc_[c] += csm_[i];
      cbp_[c] += cpos_[i];
      cbS_[c] += crho_[i];
      cbZ_[c] += cz_[i];
      cbZ2_[c] += cz2_[i];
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
  uint32_t nL = 0, cL = 0, pL = 0;
  double SL = 0.0, ZL = 0.0, Z2L = 0.0, WL = 0.0;
  for (uint32_t r = 0; r < q; ++r) {
    const uint32_t c = fkey_[r].c;
    order[r] = c;
    if (r + 1 < q) {
      nL += cbn_[c];
      cL += cbc_[c];
      pL += cbp_[c];
      SL += cbS_[c];
      ZL += cbZ_[c];
      Z2L += cbZ2_[c];
      WL += cbW_[c];
      causal_eval(pos, r + 1, 0, kFactorPrefix, nL, cL, pL, WL, SL, ZL, Z2L);
    }
  }
  for (uint32_t j = 0; j < q; ++j) {  // bins back to zero
    const uint32_t c = fcat_[j];
    cbn_[c] = cbc_[c] = cbp_[c] = 0;
    cbS_[c] = cbZ_[c] = cbZ2_[c] = cbW_[c] = 0.0;
  }
}

}  // namespace frf
