// Causal survival trees (SPEC 27): grf 2.6.1's CausalSurvivalRelabelingStrategy,
// CausalSurvivalSplittingRule and CausalSurvivalPredictionStrategy's leaf values, on the
// causal path of causal.cpp (TreeBuilder::process_causal calls in here when P.csurv).
// Data: yreg = psi numerator, wtr = psi denominator, zins = W - W.hat, cs_fail = D.
#include "fpcontract.h"  // first: see the header
#include "grow.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace frf {

// SPEC 27.4: omega-weighted sums in increasing row order; tau = num / den with num and den
// the sums of omega num and omega den; rule 3 = grf's relabel stop.
TreeBuilder::CausalRelabel TreeBuilder::cs_relabel(const uint32_t* rows, uint32_t m) const {
  const double* y = d_.yreg;
  const double* dn = d_.wtr;
  const double* z = d_.zins;
  const double* sw = d_.sw;
  CausalRelabel o;
  double W = 0.0, sz = 0.0, sz2 = 0.0, sn = 0.0, sd = 0.0;
  for (uint32_t i = 0; i < m; ++i) {
    const uint32_t r = rows[i];
    const double om = sw ? sw[r] : 1.0;
    W += om;
    sz += om * z[r];
    sz2 += om * (z[r] * z[r]);
    sn += om * y[r];
    sd += om * dn[r];
  }
  o.W = W;
  o.sz = sz;
  o.sz2 = sz2;
  o.ybar = 0.0;
  o.zbar = sz / W;
  o.num = sn;
  o.den = sd;
  o.size_node = sz2 - sz * sz / W;
  o.rule3 = !(std::fabs(W) > 1e-16) || std::fabs(sd) < 1e-10;
  return o;
}

// SPEC 27.5: (m_num, m_den, m_1) = the omega-weighted sums over the leaf's m estimation
// rows, each divided by m; empty leaves NaN; value = m_num / m_den.
void TreeBuilder::cs_set_leaf(uint32_t node, double m, const double* sums, Tree& out) {
  double* ls = &out.lstats[kCsLS * static_cast<size_t>(node)];
  double value = std::numeric_limits<double>::quiet_NaN();
  if (m == 0) {
    ls[0] = ls[1] = ls[2] = std::numeric_limits<double>::quiet_NaN();
  } else {
    for (size_t c = 0; c < kCsLS; ++c) ls[c] = sums[c] / m;
    if (std::fabs(sums[2]) > 1e-16 && ls[1] != 0) value = ls[0] / ls[1];
  }
  out.nodes[node].left = 0;
  out.nodes[node].var_flags = 0;
  out.nodes[node].value = value;
  out.split_code[node] = kNoValue32;
}

// SPEC 27.4: grf's failure condition, then the causal (stabilised) rule.
inline void TreeBuilder::cs_eval(uint32_t pos, uint32_t a, uint32_t b, uint32_t na, uint32_t nL,
                                 uint32_t cL, uint32_t pL, uint32_t fL, double WL, double SL,
                                 double ZL, double Z2L) {
  if (fL < ckmin_ || cF_ - fL < ckmin_) return;
  // causal_eval's stabilised branch (SPEC 14.4 / 16.4)
  const uint32_t nR = cn_ - nL, cR = cc_ - cL;
  if (pL == 0 || pL == cP_) return;
  const double WR = cW_ - WL;
  const double lam = P_.imbalance;
  const uint64_t mns = P_.min_node_size;
  if (cL < mns || nL - cL < mns || cR < mns || nR - cR < mns) return;
  const double sizeL = Z2L - ZL * ZL / WL;
  if (sizeL < cmin_child_ || (lam > 0 && !(sizeL > 0))) return;
  const double ZR = cZ_ - ZL, Z2R = cZ2_ - Z2L;
  const double sizeR = Z2R - ZR * ZR / WR;
  if (sizeR < cmin_child_ || (lam > 0 && !(sizeR > 0))) return;
  const double SR = cS_ - SL;
  double dec = SL * SL / WL + SR * SR / WR;
  if (lam > 0) dec -= lam * (1.0 / sizeL + 1.0 / sizeR);
  consider(pos, a, b, dec, na);
}

// causal_search_var with the failure counts carried per code.
void TreeBuilder::cs_search_var(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end) {
  const uint32_t m = end - begin;
  const uint32_t nc = d_.codes->n_codes[var];
  const bool col_na = has_na_[var] != 0;
  uint32_t k = 0, mn = ~0u, mx = 0;
  uint32_t naN = 0, naC = 0, naP = 0, naF = 0;
  double naS = 0.0, naZ = 0.0, naZ2 = 0.0, naW = 0.0;
  with_column(*d_.codes, var, [&](auto col) {
    const uint32_t* rows = rows_.data() + begin;
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t c = col[rows[i]];
      if (col_na && c == nc) {
        ++naN;
        naC += csm_[i];
        naP += cpos_[i];
        naF += cfail_[i];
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
    if (k == 0 || naN == 0) return;
  }
  uint32_t q = 0;
  const uint32_t range = mx - mn + 1;
  if (range <= 2 * k + 64) {
    for (uint32_t j = 0; j < k; ++j) {
      const uint32_t c = static_cast<uint32_t>(keys_[j] >> 32) - mn;
      const uint32_t i = static_cast<uint32_t>(keys_[j]);
      ++cbn_[c];
      cbc_[c] += csm_[i];
      cbp_[c] += cpos_[i];
      cbf_[c] += cfail_[i];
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
      qf_[q] = cbf_[c];
      qS_[q] = cbS_[c];
      qZ_[q] = cbZ_[c];
      qZ2_[q] = cbZ2_[c];
      qW_[q] = cbW_[c];
      ++q;
      cbn_[c] = cbc_[c] = cbp_[c] = cbf_[c] = 0;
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
        qn_[q] = qc_[q] = qp_[q] = qf_[q] = 0;
        qS_[q] = qZ_[q] = qZ2_[q] = qW_[q] = 0.0;
        ++q;
        prev = c;
      }
      ++qn_[q - 1];
      qc_[q - 1] += csm_[i];
      qp_[q - 1] += cpos_[i];
      qf_[q - 1] += cfail_[i];
      qS_[q - 1] += crho_[i];
      qZ_[q - 1] += cz_[i];
      qZ2_[q - 1] += cz2_[i];
      qW_[q - 1] += cw_[i];
    }
  }
  uint32_t nL = 0, cL = 0, pL = 0, fL = 0;
  double SL = 0.0, ZL = 0.0, Z2L = 0.0, WL = 0.0;
  for (uint32_t j = 0; j + 1 < q; ++j) {
    nL += qn_[j];
    cL += qc_[j];
    pL += qp_[j];
    fL += qf_[j];
    SL += qS_[j];
    ZL += qZ_[j];
    Z2L += qZ2_[j];
    WL += qW_[j];
    if (naN == 0) {
      cs_eval(pos, qcode_[j], qcode_[j + 1], kNaDefault, nL, cL, pL, fL, WL, SL, ZL, Z2L);
    } else {
      cs_eval(pos, qcode_[j], qcode_[j + 1], kNaLeft, nL + naN, cL + naC, pL + naP, fL + naF,
              WL + naW, SL + naS, ZL + naZ, Z2L + naZ2);
      cs_eval(pos, qcode_[j], qcode_[j + 1], kNaRight, nL, cL, pL, fL, WL, SL, ZL, Z2L);
    }
  }
  if (naN > 0 && q >= 1) {
    cs_eval(pos, 0, 0, kNaOnly, cn_ - naN, cc_ - naC, cP_ - naP, cF_ - naF, cW_ - naW,
            cS_ - naS, cZ_ - naZ, cZ2_ - naZ2);
  }
}

// causal_search_factor with the failure counts carried per category.
void TreeBuilder::cs_search_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end) {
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
      cbf_[c] += cfail_[i];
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
  uint32_t nL = 0, cL = 0, pL = 0, fL = 0;
  double SL = 0.0, ZL = 0.0, Z2L = 0.0, WL = 0.0;
  for (uint32_t r = 0; r < q; ++r) {
    const uint32_t c = fkey_[r].c;
    order[r] = c;
    if (r + 1 < q) {
      nL += cbn_[c];
      cL += cbc_[c];
      pL += cbp_[c];
      fL += cbf_[c];
      SL += cbS_[c];
      ZL += cbZ_[c];
      Z2L += cbZ2_[c];
      WL += cbW_[c];
      cs_eval(pos, r + 1, 0, kFactorPrefix, nL, cL, pL, fL, WL, SL, ZL, Z2L);
    }
  }
  for (uint32_t j = 0; j < q; ++j) {
    const uint32_t c = fcat_[j];
    cbn_[c] = cbc_[c] = cbp_[c] = cbf_[c] = 0;
    cbS_[c] = cbZ_[c] = cbZ2_[c] = cbW_[c] = 0.0;
  }
}

}  // namespace frf
