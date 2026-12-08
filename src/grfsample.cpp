// grf-style sampling (SPEC 14.3 / 16.2) and the leaf statistics' dispatch (SPEC 14.5 / 16.4,
// 23).  The CausalSampler draws each tree's units (rows, or clusters) without replacement,
// in CI groups of G trees sharing a half-sample; causal forests, regression forests with
// clusters or G > 1, and the vector-path forests (multi.cpp) all sample with it, so it
// lives here rather than in causal.cpp.  stat_accum / stat_set_leaf serve the vector path
// and the causal path; with FRF_NO_CAUSAL defined only the vector path's arm is built.
#include "fpcontract.h"  // first: see the header
#include "grow.h"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace frf {

// ---- SPEC 14.3 sampling ----

CausalSampler::CausalSampler(uint64_t seed64, uint32_t n, uint32_t n_s, uint32_t G,
                             const ClusterInfo* cl)
    : seed64_(seed64), nu_(cl ? cl->C : n), n_s_(n_s), G_(G), cl_(cl) {
  perm_.resize(nu_);
  mark_.assign(nu_, 0);
  if (G > 1) half_.reserve(nu_ / 2);
  if (cl) {
    ubuf_.resize(nu_);
    rmark_.assign(n, 0);
    uint32_t mx = 0;
    for (uint32_t c = 0; c < cl->C; ++c) mx = std::max(mx, cl->off[c + 1] - cl->off[c]);
    cbuf_.resize(mx);
  }
}

void CausalSampler::draw_half(uint64_t g) {
  if (g == cached_g_) return;
  // floor(nu / 2) units without replacement (SPEC 3's partial Fisher-Yates) on the
  // group's stream; kept in increasing order.
  const uint32_t h = nu_ / 2;
  std::iota(perm_.begin(), perm_.end(), 0u);
  Stream s(boot_key(group_key(seed64_, g)));
  for (uint32_t k = 0; k < h; ++k) {
    const uint32_t j = k + s.bounded(nu_ - k);
    std::swap(perm_[k], perm_[j]);
    mark_[perm_[k]] = 1;
  }
  half_.clear();
  for (uint32_t i = 0; i < nu_; ++i)
    if (mark_[i]) {
      half_.push_back(i);
      mark_[i] = 0;
    }
  cached_g_ = g;
}

uint32_t CausalSampler::units(uint32_t t, uint32_t* u) {
  Stream s(boot_key(tree_key(seed64_, t)));
  if (G_ <= 1) {
    std::iota(perm_.begin(), perm_.end(), 0u);
    for (uint32_t k = 0; k < n_s_; ++k) {
      const uint32_t j = k + s.bounded(nu_ - k);
      std::swap(perm_[k], perm_[j]);
      mark_[perm_[k]] = 1;
    }
  } else {
    // the tree's draw is from H_g in increasing order
    draw_half(t / G_);
    const uint32_t h = static_cast<uint32_t>(half_.size());
    std::copy(half_.begin(), half_.end(), perm_.begin());
    const uint32_t ns = std::min(n_s_, h);
    for (uint32_t k = 0; k < ns; ++k) {
      const uint32_t j = k + s.bounded(h - k);
      std::swap(perm_[k], perm_[j]);
      mark_[perm_[k]] = 1;
    }
  }
  uint32_t m = 0;
  for (uint32_t i = 0; i < nu_; ++i)
    if (mark_[i]) {
      u[m++] = i;
      mark_[i] = 0;
    }
  return m;
}

uint32_t CausalSampler::expand(uint32_t t, const uint32_t* u, uint32_t k, uint32_t* rows) {
  if (cl_ == nullptr) {
    std::copy(u, u + k, rows);
    return k;
  }
  // SPEC 16.2: a cluster with more than spc rows gives spc of them (SPEC 3's partial
  // Fisher-Yates over its rows in increasing order, on the cluster's stream); smaller
  // clusters give all their rows.  The union is returned in increasing row order.
  const uint64_t tk = tree_key(seed64_, t);
  const uint32_t spc = cl_->spc;
  uint32_t lo = ~0u, hi = 0, m = 0;
  for (uint32_t q = 0; q < k; ++q) {
    const uint32_t c = u[q];
    const uint32_t* cr = cl_->rows.data() + cl_->off[c];
    const uint32_t sz = cl_->off[c + 1] - cl_->off[c];
    if (sz <= spc) {
      for (uint32_t i = 0; i < sz; ++i) rmark_[cr[i]] = 1;
      lo = std::min(lo, cr[0]);
      hi = std::max(hi, cr[sz - 1]);
      m += sz;
      continue;
    }
    std::copy(cr, cr + sz, cbuf_.begin());
    Stream s(cluster_key(tk, c));
    for (uint32_t a = 0; a < spc; ++a) {
      const uint32_t j = a + s.bounded(sz - a);
      std::swap(cbuf_[a], cbuf_[j]);
      rmark_[cbuf_[a]] = 1;
      lo = std::min(lo, cbuf_[a]);
      hi = std::max(hi, cbuf_[a]);
    }
    m += spc;
  }
  uint32_t r = 0;
  if (m > 0)
    for (uint32_t i = lo; i <= hi; ++i)
      if (rmark_[i]) {
        rows[r++] = i;
        rmark_[i] = 0;
      }
  return r;
}

uint32_t CausalSampler::sample(uint32_t t, uint32_t* rows) {
  if (cl_ == nullptr) return units(t, rows);
  const uint32_t k = units(t, ubuf_.data());
  return expand(t, ubuf_.data(), k, rows);
}

uint32_t TreeBuilder::sample_grf(uint32_t t, uint64_t tk, Tree& out) {
  const ClusterInfo* cl = d_.clus;
  const uint32_t n = static_cast<uint32_t>(d_.n);
  uint32_t* u = ubuf_.data();
  const uint32_t k = csamp_->units(t, u);
  const bool g2 = P_.ci_group > 1;
  if (P_.debug) {
    if (cl) {
      out.clus.assign(u, u + k);
      if (g2) out.half_clus = csamp_->half();
    } else if (g2) {
      out.half = csamp_->half();
    }
  }
  // OOB (regression): row i is OOB iff its unit (row, or cluster) is not drawn.
  if (!P_.causal && (P_.oob || P_.importance == 2)) {
    std::vector<uint8_t>& um = umark_;
    for (uint32_t q = 0; q < k; ++q) um[u[q]] = 1;
    out.oob_bits.assign((d_.n + 63) / 64, 0);
    uint64_t* ob = out.oob_bits.data();
    for (uint32_t i = 0; i < n; ++i) {
      const uint32_t unit = cl ? cl->of[i] : i;
      if (!um[unit]) ob[i >> 6] |= uint64_t{1} << (i & 63);
    }
    for (uint32_t q = 0; q < k; ++q) um[u[q]] = 0;
  }
  uint32_t m;
  if (P_.honesty) {
    // SPEC 13 / 16.2: the honest split runs on the units (Fisher-Yates, high index down,
    // on the honest stream); J1 / J2 rows come from J1 / J2 units.
    uint32_t* perm = tmp_.data();
    std::copy(u, u + k, perm);
    Stream st(honest_key(tk));
    for (uint32_t a = k; a-- > 1;) {
      const uint32_t b = st.bounded(a + 1);
      std::swap(perm[a], perm[b]);
    }
    uint32_t s = static_cast<uint32_t>(std::ceil(P_.honesty_fraction * static_cast<double>(k)));
    s = std::max<uint32_t>(1, std::min(s, k));
    std::vector<uint8_t>& um = umark_;
    for (uint32_t q = 0; q < s; ++q) um[perm[q]] = 1;
    uint32_t j1 = 0, j2 = 0;
    uint32_t* u2 = tmp_.data();  // perm no longer needed: J2 units, increasing
    for (uint32_t q = 0; q < k; ++q) {
      const uint32_t x = u[q];
      if (um[x]) {
        u[j1++] = x;
        um[x] = 0;
      } else {
        u2[j2++] = x;
      }
    }
    if (P_.debug && cl) {
      out.hon_split_clus.assign(u, u + j1);
      out.hon_est_clus.assign(u2, u2 + j2);
    }
    m = csamp_->expand(t, u, j1, rows_.data());
    n_est_ = csamp_->expand(t, u2, j2, est_.data());
    if (P_.debug) {
      out.hon.split.assign(rows_.begin(), rows_.begin() + m);
      out.hon.est.assign(est_.begin(), est_.begin() + n_est_);
    }
  } else {
    m = csamp_->expand(t, u, k, rows_.data());
  }
  std::fill(w_.begin(), w_.end(), 0u);
  for (uint32_t q = 0; q < m; ++q) w_[rows_[q]] = 1;
  if (P_.honesty)
    for (uint32_t q = 0; q < n_est_; ++q) w_[est_[q]] = 1;
  if (P_.debug || P_.keep_inbag) out.inbag.assign(w_.begin(), w_.end());
  return m;
}

// One estimation row's omega-weighted contributions to its leaf's sums (SPEC 14.5 / 16.4,
// 23.2, 23.3).
void TreeBuilder::stat_accum(uint32_t r, double* c) const {
  if (P_.multi) {
    multi_accum(r, c);
    return;
  }
#ifndef FRF_NO_CAUSAL
  const double y = d_.yreg[r], z = d_.zins[r];
  const double om = d_.sw ? d_.sw[r] : 1.0;
  if (P_.csurv) {  // SPEC 27.5: y = numerator, wtr = denominator
    c[0] += om * y;
    c[1] += om * d_.wtr[r];
    c[2] += om;
    return;
  }
  if (P_.iv) {
    const double w = d_.wtr[r];
    c[0] += om * y;
    c[1] += om * w;
    c[2] += om * z;
    c[3] += om * (y * z);
    c[4] += om * (w * z);
    c[5] += om * (z * z);
    c[6] += om;
    return;
  }
  c[0] += om * y;
  c[1] += om * z;
  c[2] += om * (y * z);
  c[3] += om * (z * z);
  c[4] += om;
#endif
}

void TreeBuilder::stat_set_leaf(uint32_t node, double m, const double* sums, Tree& out) {
  if (P_.multi) multi_set_leaf(node, m, sums, out);
#ifndef FRF_NO_CAUSAL
  else if (P_.csurv) cs_set_leaf(node, m, sums, out);  // SPEC 27.5
  else if (P_.iv) iv_set_leaf(node, m, sums, out);
  else causal_set_leaf(node, m, sums, out);
#endif
}

}  // namespace frf
