// SPEC 17: extremely randomized trees (Geurts, Ernst & Wehenkel 2006; ranger's
// splitrule = "extratrees").  At a node, each of the m drawn variables gets r random
// candidates from the node's stream (continuing after the mtry draws); they are scored by
// section 5's criterion and the choice, ties and section 15's penalty are section 5's.
// One pass over the node's rows per variable gathers its codes (with min / max and the
// missing rows), a second accumulates per candidate bucket: O(m log r) per variable.
#include "fpcontract.h"  // first: see the header
#include "grow.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>

namespace frf {

namespace {
// mid(p, q) = p + (q - p) / 2, with the rounding guard of SPEC section 5.
inline double et_mid(double p, double q) {
  const double m = p + (q - p) / 2;
  return m >= q ? p : m;
}
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
// Up to this many rows, an exact-mode node finds its in-node thresholds from its own codes
// and defers the global split code to the chosen candidate.  TUNED on x86 (local); re-check
// on arm64.
constexpr uint32_t kEtLazyMaxRows = 16;

// The first code c in [mn, mx] with hi[c] > v, or mx + 1 (std::upper_bound over the
// increasing hi[mn..mx]), searched from an interpolated guess by galloping: a plain binary
// search over a large column costs ~log2(range) cache misses, which dominates the search
// at small nodes.  The result is unique, so it is the binary search's.
inline uint32_t et_upper(const double* hi, uint32_t mn, uint32_t mx, double v) {
  const double f = (v - hi[mn]) / (hi[mx] - hi[mn]);  // hi[mx] > hi[mn]: mn < mx
  uint32_t g = mn;
  if (f > 0) g += static_cast<uint32_t>(std::min(f, 1.0) * static_cast<double>(mx - mn));
  if (hi[g] <= v) {  // the answer is in (g, mx + 1]
    uint32_t s = 1, a = g + 1;
    while (a <= mx && hi[a] <= v) {
      g = a;
      s <<= 1;
      a = g + s;
    }
    const uint32_t b = std::min(a, mx + 1);
    return static_cast<uint32_t>(std::upper_bound(hi + g + 1, hi + b, v) - hi);
  }
  uint32_t b = g, s = 1;  // hi[b] > v: the answer is in [mn, b]
  for (;;) {
    if (b - mn < s) return static_cast<uint32_t>(std::upper_bound(hi + mn, hi + b, v) - hi);
    const uint32_t a = b - s;
    if (hi[a] <= v) return static_cast<uint32_t>(std::upper_bound(hi + a + 1, hi + b, v) - hi);
    b = a;
    s <<= 1;
  }
}
}  // namespace

void TreeBuilder::et_init() {
  const uint32_t r = P_.num_random_splits;
  et_u_.resize(r);
  et_sc_.resize(r);
  et_val_.resize(r);
  et_bw_.resize(static_cast<size_t>(r) + 1);
  et_bs_.resize(static_cast<size_t>(r) + 1);
  if (P_.classification) {
    et_bk_.resize(std::max<size_t>(static_cast<size_t>(r) + 1, 4) * K_);
    et_L_.resize(K_);
  }
  if (d_.codes->any_factor) {
    uint32_t kmax = 0;
    for (size_t j = 0; j < d_.p; ++j)
      if (d_.codes->is_factor[j]) kmax = std::max(kmax, d_.codes->n_codes[j]);
    const size_t nb = static_cast<size_t>(kmax) + 1;  // levels and the NA category
    et_mark_.assign(nb, 0);
    et_fw_.assign(nb, 0);
    if (P_.classification) et_fk_.assign(nb * K_, 0);
    else et_fs_.assign(nb, 0.0);
  }
  et_binned_.assign(d_.p, 0);
  for (size_t j = 0; j < d_.p; ++j) {
    const std::vector<double>& lo = d_.codes->lo[j];
    const std::vector<double>& hi = d_.codes->hi[j];
    for (size_t c = 0; c < lo.size() && c < hi.size(); ++c)
      if (lo[c] != hi[c]) {
        et_binned_[j] = 1;
        break;
      }
  }
  et_cat_start_.resize(vars_.size());
  et_cat_len_.resize(vars_.size());
  et_ready_ = true;
}

// Inserts a candidate into the tied set exactly as consider() does, with the penalty
// (SPEC 15.2) from the known child sizes.  Returns the (penalised) decrease.
double TreeBuilder::et_consider(uint32_t pos, uint32_t a, uint32_t b, uint32_t na, double raw,
                                uint64_t NL, uint64_t NR) {
  double dec = raw;
  if (adj_) {  // SPEC 15.2 penalty, SPEC 22.6 regularization
    if (pen_)
      dec -= P_.imbalance * (1.0 / static_cast<double>(NL) + 1.0 / static_cast<double>(NR));
    if (reg_) dec = reg_apply(pos, dec);
  }
  if (dec > best_) {
    best_ = dec;
    const double thr = best_ - tol_;
    size_t k = 0;
    for (size_t i = 0; i < cands_.size(); ++i)
      if (cands_[i].decrease >= thr) cands_[k++] = cands_[i];
    cands_.resize(k);
  }
  if (dec >= best_ - tol_) cands_.push_back(Candidate{pos, a, b, na, dec, raw});
  return dec;
}

void TreeBuilder::et_search(uint32_t mtry, uint32_t begin, uint32_t end, Stream& rng,
                            uint32_t node, Tree& out) {
  if (!et_ready_) et_init();
  et_v_.clear();
  et_cat_.clear();
  et_fbits_.clear();
  TreeDebug* dbg = nullptr;
  if (P_.debug) {
    dbg = &out.dbg;
    if (dbg->et_len.size() <= node) {
      dbg->et_len.resize(static_cast<size_t>(node) + 1, -1);
      dbg->et_start.resize(static_cast<size_t>(node) + 1, 0);
    }
    dbg->et_start[node] = static_cast<uint32_t>(dbg->et_var.size());
  }
  const uint32_t m = end - begin;
  for (uint32_t pos = 0; pos < mtry; ++pos) {
    const uint32_t var = vars_[pos];
    if (d_.codes->is_factor[var]) et_factor(pos, var, begin, m, rng, dbg);
    else et_numeric(pos, var, begin, m, rng, dbg);
  }
  if (dbg) dbg->et_len[node] = static_cast<int32_t>(dbg->et_var.size() - dbg->et_start[node]);
}

void TreeBuilder::et_numeric(uint32_t pos, uint32_t var, uint32_t begin, uint32_t m,
                             Stream& rng, TreeDebug* dbg) {
  const uint32_t nc = d_.codes->n_codes[var];
  const uint32_t* rows = rows_.data() + begin;
  const uint32_t* pw = pw_.data();
  uint32_t* cb = ncodes_.data();
  const bool cls = P_.classification;
  const uint32_t K = K_;
  // Pass 1: the codes, the range of the non-missing ones, the missing rows' totals.
  uint32_t mn = std::numeric_limits<uint32_t>::max(), mx = 0;
  uint64_t naW = 0;
  double naS = 0.0;
  const bool col_na = has_na_[var] != 0;
  if (col_na && cls) std::fill(naA_.begin(), naA_.end(), 0);
  with_column(*d_.codes, var, [&](auto col) {
    if (!col_na) {
      for (uint32_t i = 0; i < m; ++i) {
        const uint32_t c = col[rows[i]];
        cb[i] = c;
        mn = std::min(mn, c);
        mx = std::max(mx, c);
      }
      return;
    }
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t c = col[rows[i]];
      cb[i] = c;
      if (c == nc) {
        naW += pw[i];
        if (cls) naA_[pcls_[i]] += pw[i];
        else naS += pwy_[i];
      } else {
        mn = std::min(mn, c);
        mx = std::max(mx, c);
      }
    }
  });
  if (mn >= mx) return;  // q <= 1: no candidate, no draw

  // Draws, sorted; split codes and values (SPEC 17.2).
  const uint32_t r = P_.num_random_splits;
  const std::vector<double>& lo = d_.codes->lo[var];
  const std::vector<double>& hi = d_.codes->hi[var];
  // Exact mode: lo == hi, so only hi is read (code tables of continuous columns are
  // large; at small nodes their cache misses dominate the search).
  const bool exact = et_binned_[var] == 0;
  const double vlo = exact ? hi[mn] : lo[mn], vhi = hi[mx];
  for (uint32_t i = 0; i < r; ++i) et_u_[i] = vlo + uniform01(rng) * (vhi - vlo);
  if (r > 1) std::sort(et_u_.begin(), et_u_.begin() + r);
  // Small nodes in exact mode: the in-node threshold (the largest present code with
  // hi <= v) from the node's own codes; the global split code max{c : hi_c <= v}, which
  // gives the same partition of the node, is found only for the chosen candidate
  // (et_resolve; a = kNoValue32 marks it).
  const bool lazy = exact && m <= kEtLazyMaxRows;
  for (uint32_t i = 0; lazy && i < r; ++i) {
    const double v = et_u_[i];
    uint32_t s = mn;  // hi[mn] = lo[mn] <= v
    for (uint32_t j = 0; j < m; ++j) {
      const uint32_t c = cb[j];
      if (c == nc || c <= s) continue;
      if ((c == mx ? vhi : hi[c]) <= v) s = c;
    }
    et_val_[i] = v;
    et_sc_[i] = s;
  }
  for (uint32_t i = 0; !lazy && i < r; ++i) {
    const double v = et_u_[i];
    // t = the first code (from c_1) whose hi exceeds v; v >= lo_{c_1}, so t > c_1 unless v
    // is inside bin c_1 (binned mode only).
    const uint32_t t = et_upper(hi.data(), mn, mx, v);
    if (!exact && t <= mx && lo[t] <= v) {
      // Binned mode: v inside bin t moves to a boundary of it.  The lowest present bin
      // goes left (U), the highest right (L), others to the nearer boundary, ties to L.
      bool up;
      if (t == mn) {
        up = true;
      } else if (t == mx) {
        up = false;
      } else {
        const double L = et_mid(hi[t - 1], lo[t]), U = et_mid(hi[t], lo[t + 1]);
        up = !(v - L <= U - v);
      }
      if (up) {
        et_val_[i] = et_mid(hi[t], lo[t + 1]);
        et_sc_[i] = t;
      } else {
        et_val_[i] = et_mid(hi[t - 1], lo[t]);
        et_sc_[i] = t - 1;
      }
    } else {
      et_val_[i] = v;  // split_code = max{c : hi_c <= v} = t - 1 >= c_1
      et_sc_[i] = t - 1;
    }
  }

  // Pass 2: per bucket b = #{i : sc_i < c}; a row of bucket b goes left for i >= b.
  // Missing rows (code nc > every sc_i) fall in bucket r, which no candidate's left side
  // includes.  r = 1: only the left totals, in registers (bucket 0).
  const uint32_t* sc = et_sc_.data();
  uint64_t* bw = et_bw_.data();
  double* bs = et_bs_.data();
  uint64_t* bk = cls ? et_bk_.data() : nullptr;
  const double* py = cls ? nullptr : pwy_.data();
  const uint32_t* pc = cls ? pcls_.data() : nullptr;
  if (r == 1) {
    const uint32_t s0 = sc[0];
    uint64_t nl = 0;
    if (cls) {
      // Four lanes of class counts (integers: exact in any order), so that consecutive
      // rows of one class do not chain through one memory counter.
      std::fill(bk, bk + 4 * static_cast<size_t>(K), 0);
      uint32_t i = 0;
      for (; i + 4 <= m; i += 4)
        for (uint32_t l = 0; l < 4; ++l) {
          const uint32_t w = cb[i + l] <= s0 ? pw[i + l] : 0u;
          nl += w;
          bk[l * K + pc[i + l]] += w;
        }
      for (; i < m; ++i) {
        const uint32_t w = cb[i] <= s0 ? pw[i] : 0u;
        nl += w;
        bk[pc[i]] += w;
      }
      for (uint32_t l = 1; l < 4; ++l)
        for (uint32_t k = 0; k < K; ++k) bk[k] += bk[l * K + k];
    } else {
      // Four partial sums (one chain of dependent adds per row would bound the loop).
      double sl[4] = {0.0, 0.0, 0.0, 0.0};
      uint32_t i = 0;
      for (; i + 4 <= m; i += 4)
        for (uint32_t l = 0; l < 4; ++l) {
          const bool left = cb[i + l] <= s0;
          nl += left ? pw[i + l] : 0u;
          sl[l] += left ? py[i + l] : 0.0;
        }
      for (; i < m; ++i) {
        const bool left = cb[i] <= s0;
        nl += left ? pw[i] : 0u;
        sl[0] += left ? py[i] : 0.0;
      }
      bs[0] = (sl[0] + sl[1]) + (sl[2] + sl[3]);
    }
    bw[0] = nl;
  } else {
    std::fill(bw, bw + r + 1, 0);
    if (cls) std::fill(bk, bk + static_cast<size_t>(r + 1) * K, 0);
    else std::fill(bs, bs + r + 1, 0.0);
    auto bucket = [&](uint32_t c) -> uint32_t {
      if (r <= 8) {
        uint32_t b = 0;
        for (uint32_t i = 0; i < r; ++i) b += sc[i] < c;
        return b;
      }
      return static_cast<uint32_t>(std::lower_bound(sc, sc + r, c) - sc);
    };
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t b = bucket(cb[i]);
      bw[b] += pw[i];
      if (cls) bk[static_cast<size_t>(b) * K + pc[i]] += pw[i];
      else bs[b] += py[i];
    }
  }

  // Candidates in canonical order: v ascending; NA-left then NA-right when W_NA > 0.
  const double parent = cls ? static_cast<double>(sumN2_) / static_cast<double>(N_) : 0.0;
  uint64_t* L = cls ? et_L_.data() : nullptr;
  if (cls) std::fill(L, L + K, 0);
  uint64_t NLc = 0;
  double SLc = 0.0;
  auto eval = [&](uint32_t i, uint32_t idx, uint32_t na, bool na_left) {
    const uint64_t NL = NLc + (na_left ? naW : 0), NR = N_ - NL;
    double raw = kNaN, pen = kNaN;
    if (NL >= mb_ && NR >= mb_) {
      if (cls) {
        uint64_t l2 = 0, r2 = 0;
        for (uint32_t k = 0; k < K; ++k) {
          const uint64_t lk = L[k] + (na_left ? naA_[k] : 0), rk = Nk_[k] - lk;
          l2 += lk * lk;
          r2 += rk * rk;
        }
        raw = static_cast<double>(l2) / static_cast<double>(NL) +
              static_cast<double>(r2) / static_cast<double>(NR) - parent;
      } else {
        const double SL = SLc + (na_left ? naS : 0.0);
        const double SR = Stot_ - SL;
        raw = SL * SL / static_cast<double>(NL) + SR * SR / static_cast<double>(NR);
      }
      pen = et_consider(pos, lazy ? kNoValue32 : sc[i], idx, na, raw, NL, NR);
    }
    if (dbg) {
      dbg->et_var.push_back(var);
      dbg->et_draw.push_back(et_u_[i]);
      dbg->et_value.push_back(et_val_[i]);
      dbg->et_na.push_back(na == kNaDefault ? -1 : na_left ? 1 : 0);
      dbg->et_dec.push_back(raw);
      dbg->et_dec_pen.push_back(pen);
      dbg->et_bstart.push_back(0);
      dbg->et_blen.push_back(0);
    }
  };
  for (uint32_t i = 0; i < r; ++i) {
    NLc += bw[i];
    if (cls) {
      const uint64_t* row = bk + static_cast<size_t>(i) * K;
      for (uint32_t k = 0; k < K; ++k) L[k] += row[k];
    } else {
      SLc += bs[i];
    }
    const uint32_t idx = static_cast<uint32_t>(et_v_.size());
    et_v_.push_back(et_val_[i]);
    if (naW == 0) {
      eval(i, idx, kNaDefault, false);
    } else {
      eval(i, idx, kNaLeft, true);
      eval(i, idx, kNaRight, false);
    }
  }
}

void TreeBuilder::et_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t m,
                            Stream& rng, TreeDebug* dbg) {
  const uint32_t* rows = rows_.data() + begin;
  const uint32_t* pw = pw_.data();
  const bool cls = P_.classification;
  const uint32_t K = K_;
  uint8_t* mark = et_mark_.data();
  uint64_t* fw = et_fw_.data();
  // One pass: the present categories (levels, and the NA category, code k_j) and totals.
  const size_t cstart = et_cat_.size();
  with_column(*d_.codes, var, [&](auto col) {
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t c = col[rows[i]];
      if (!mark[c]) {
        mark[c] = 1;
        et_cat_.push_back(c);
      }
      fw[c] += pw[i];
      if (cls) et_fk_[static_cast<size_t>(c) * K + pcls_[i]] += pw[i];
      else et_fs_[c] += pwy_[i];
    }
  });
  std::sort(et_cat_.begin() + static_cast<std::ptrdiff_t>(cstart), et_cat_.end());
  const uint32_t q = static_cast<uint32_t>(et_cat_.size() - cstart);
  et_cat_start_[pos] = static_cast<uint32_t>(cstart);
  et_cat_len_[pos] = q;
  const uint32_t* cats = et_cat_.data() + cstart;
  if (q >= 2) {
    const uint32_t r = P_.num_random_splits;
    const double parent = cls ? static_cast<double>(sumN2_) / static_cast<double>(N_) : 0.0;
    uint64_t* L = cls ? et_L_.data() : nullptr;
    for (uint32_t i = 0; i < r; ++i) {
      // q bits from successive uniforms, redrawn while all equal (SPEC 17.2).
      const size_t off = et_fbits_.size();
      et_fbits_.resize(off + q);
      uint8_t* b = et_fbits_.data() + off;
      for (;;) {
        uint32_t ones = 0;
        for (uint32_t j = 0; j < q; ++j) {
          const uint8_t bit = uniform01(rng) < 0.5;
          b[j] = bit;
          ones += bit;
        }
        if (ones != 0 && ones != q) break;
      }
      uint64_t NL = 0;
      double SL = 0.0;
      if (cls) std::fill(L, L + K, 0);
      for (uint32_t j = 0; j < q; ++j) {
        if (!b[j]) continue;
        const uint32_t c = cats[j];
        NL += fw[c];
        if (cls) {
          const uint64_t* row = et_fk_.data() + static_cast<size_t>(c) * K;
          for (uint32_t k = 0; k < K; ++k) L[k] += row[k];
        } else {
          SL += et_fs_[c];
        }
      }
      const uint64_t NR = N_ - NL;
      double raw = kNaN, pen = kNaN;
      if (NL >= mb_ && NR >= mb_) {
        if (cls) {
          uint64_t l2 = 0, r2 = 0;
          for (uint32_t k = 0; k < K; ++k) {
            const uint64_t rk = Nk_[k] - L[k];
            l2 += L[k] * L[k];
            r2 += rk * rk;
          }
          raw = static_cast<double>(l2) / static_cast<double>(NL) +
                static_cast<double>(r2) / static_cast<double>(NR) - parent;
        } else {
          const double SR = Stot_ - SL;
          raw = SL * SL / static_cast<double>(NL) + SR * SR / static_cast<double>(NR);
        }
        pen = et_consider(pos, static_cast<uint32_t>(off), 0, kEtFactor, raw, NL, NR);
      }
      if (dbg) {
        dbg->et_var.push_back(var);
        dbg->et_draw.push_back(kNaN);
        dbg->et_value.push_back(kNaN);
        dbg->et_na.push_back(-1);
        dbg->et_dec.push_back(raw);
        dbg->et_dec_pen.push_back(pen);
        dbg->et_bstart.push_back(static_cast<uint32_t>(dbg->et_bits.size()));
        dbg->et_blen.push_back(q);
        dbg->et_bits.insert(dbg->et_bits.end(), b, b + q);
      }
    }
  }
  for (uint32_t j = 0; j < q; ++j) {  // restore the zero state
    const uint32_t c = cats[j];
    mark[c] = 0;
    fw[c] = 0;
    if (cls) std::fill(et_fk_.begin() + static_cast<std::ptrdiff_t>(c) * K,
                       et_fk_.begin() + static_cast<std::ptrdiff_t>(c + 1) * K, 0);
    else et_fs_[c] = 0.0;
  }
}

void TreeBuilder::et_resolve(Candidate& ch, double& sv) {
  if (ch.na != kEtFactor) {
    sv = et_v_[ch.b];
    if (ch.a == kNoValue32) {  // exact mode, small node: split_code = max{c : hi_c <= v}
      const std::vector<double>& hi = d_.codes->hi[vars_[ch.pos]];
      ch.a = static_cast<uint32_t>(std::upper_bound(hi.begin(), hi.end(), sv) - hi.begin()) - 1;
    }
    return;
  }
  // The left categories first, then the right ones: a prefix candidate for split_factor.
  const uint32_t* cats = et_cat_.data() + et_cat_start_[ch.pos];
  const uint32_t q = et_cat_len_[ch.pos];
  const uint8_t* b = et_fbits_.data() + ch.a;
  std::vector<uint32_t>& ord = fac_order_[ch.pos];
  ord.clear();
  for (uint32_t j = 0; j < q; ++j)
    if (b[j]) ord.push_back(cats[j]);
  const uint32_t nl = static_cast<uint32_t>(ord.size());
  for (uint32_t j = 0; j < q; ++j)
    if (!b[j]) ord.push_back(cats[j]);
  ch.a = nl;
  ch.na = kFactorPrefix;
}

}  // namespace frf
