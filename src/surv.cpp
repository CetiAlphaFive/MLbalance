// SPEC 26: survival trees.  ranger 0.18.0's TreeSurvival (logrank, C, extratrees) on the
// bootstrap path, and grf 2.6.1's SurvivalSplittingRule / AcceleratedSurvivalSplittingRule
// on grf's sampler.  Plain C++ (no R API): runs in worker threads.
#include "fpcontract.h"  // first: see the header
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <numeric>
#include <vector>

#include "codes.h"
#include "forest.h"
#include "grow.h"
#include "rng.h"
#include "surv.h"

namespace frf {

namespace {
inline double smid(double p, double q) {
  const double m = p + (q - p) / 2;
  return m >= q ? p : m;
}
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
}  // namespace

void TreeBuilder::grow_surv(uint32_t t, Tree& out) {
  const size_t n = d_.n;
  if (!sv_) {
    sv_ = std::make_shared<SurvScratch>();
    SurvScratch& X = *sv_;
    X.g.resize(n);
    X.e.resize(n);
    X.w.resize(n);
    X.code.resize(n);
    X.lsum.resize(n);
    X.bin.assign(static_cast<size_t>(d_.codes->max_codes) + 2, 0);
    X.list.resize(static_cast<size_t>(d_.codes->max_codes) + 2);
  }
  cur_t_ = t;
  out.nodes.clear();
  out.split_code.clear();
  out.bits.clear();
  out.decrease.clear();
  out.chf_len.clear();
  out.chf_time.clear();
  out.chf_haz.clear();
  out.dbg = TreeDebug();
  out.hon = Tree::Honest();
  out.nodes.push_back(Node{0, 0, 0.0});
  out.split_code.push_back(kNoValue32);
  fix_node_ = kNoValue32;
  const uint64_t tk = tree_key(P_.seed64, t);
  if (d_.sspec->mode == 1) {  // SPEC 26.9: grf's sampler
    const uint32_t m = sample_grf(t, tk, out);
    stack_.clear();
    stack_.push_back(StackItem{0, 0, m, 0, root_key(tk)});
  } else {
    bootstrap(tk, out);
  }
  if (P_.honesty && n_est_ == 0) {  // SPEC 13, s = d: one leaf estimated from J1
    const uint32_t m0 = stack_.back().end;
    stack_.clear();
    surv_leaves(out, m0);
    return;
  }
  if (reg_) {  // SPEC 22.6: breadth first, then the canonical numbering
    // as grow_bfs (grow.cpp): stack_ as a FIFO, the default NA direction carried to the
    // left child
    std::vector<std::pair<uint32_t, uint64_t>> pend;
    size_t head = 0;
    while (head < stack_.size()) {
      const StackItem item = stack_[head++];
      fix_node_ = kNoValue32;
      if (item.node < pend.size() && pend[item.node].first != kNoValue32) {
        fix_node_ = pend[item.node].first;
        fix_N_ = pend[item.node].second;
      }
      const size_t before = stack_.size();
      process_surv(item, out);
      if (stack_.size() == before + 2) {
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
    renumber_canonical(out);
  } else {
    while (!stack_.empty()) {
      const StackItem item = stack_.back();
      stack_.pop_back();
      process_surv(item, out);
    }
  }
  relayout_bits(out);
  if (P_.honesty) honest_estimate(out);
  surv_leaves(out, kNoValue32);
}

// SPEC 26.4 / 26.9: the node's event levels g_i, the node counts per level, and the
// node-level weights.  Returns true when the node is a leaf before any search (pure node,
// no event; grf: at most one distinct failure value).
bool TreeBuilder::surv_node(const uint32_t* rows, uint32_t m) {
  const SurvSpec& S = *d_.sspec;
  SurvScratch& X = *sv_;
  const int* tix = S.tix;
  const int* st = S.status;
  const uint32_t D = S.D;
  const bool grf = S.mode == 1;
  X.ev.clear();
  if (!grf) {
    // pure node (ranger): every row has the same (time, status)
    const double* tm = S.time;
    bool pure = true;
    const double t0 = tm[rows[0]];
    const int s0 = st[rows[0]];
    for (uint32_t i = 1; i < m && pure; ++i) pure = tm[rows[i]] == t0 && st[rows[i]] == s0;
    if (pure) return true;
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t r = rows[i];
      if (st[r] == 1 && static_cast<uint32_t>(tix[r]) < D) X.ev.push_back(static_cast<uint32_t>(tix[r]));
    }
  } else {
    for (uint32_t i = 0; i < m; ++i)
      if (st[rows[i]] == 1) X.ev.push_back(static_cast<uint32_t>(tix[rows[i]]));
  }
  std::sort(X.ev.begin(), X.ev.end());
  X.ev.erase(std::unique(X.ev.begin(), X.ev.end()), X.ev.end());
  const uint32_t K = static_cast<uint32_t>(X.ev.size());
  if (K == 0 || (grf && K <= 1)) return true;
  X.K = K;
  X.cN.assign(K + 1, 0);
  X.dN.assign(K + 1, 0);
  uint64_t N = 0, F = 0;
  for (uint32_t i = 0; i < m; ++i) {
    const uint32_t r = rows[i];
    const uint32_t a = static_cast<uint32_t>(tix[r]);
    const uint32_t g = static_cast<uint32_t>(std::upper_bound(X.ev.begin(), X.ev.end(), a) - X.ev.begin());
    const uint8_t e = grf ? static_cast<uint8_t>(st[r] == 1) : static_cast<uint8_t>(st[r] == 1 && a < D);
    const uint32_t w = w_[r];
    X.g[i] = g;
    X.e[i] = e;
    X.w[i] = w;
    X.cN[g] += w;
    X.dN[g] += e ? w : 0u;
    N += w;
    F += e ? w : 0u;
  }
  X.N = N;
  X.F = F;
  // at risk per level (Y_0 = N), Nelson-Aalen increments and their cumulated sums
  X.Yd.assign(K + 1, 0.0);
  X.lam.assign(K + 1, 0.0);
  uint64_t run = 0;
  for (uint32_t g = K + 1; g-- > 0;) {
    run += X.cN[g];
    X.Yd[g] = static_cast<double>(run);
  }
  if (grf) {
    X.nw.assign(K + 1, 0.0);
    X.dw.assign(K + 1, 0.0);
    for (uint32_t t = 1; t <= K; ++t) {
      const double Yk = X.Yd[t];
      const double dk = static_cast<double>(X.dN[t]);
      X.nw[t] = dk / Yk;
      X.dw[t] = (Yk - dk) / (Yk - 1) * dk / (Yk * Yk);
      X.lam[t] = X.lam[t - 1] + X.nw[t];
    }
    X.mf = std::max<uint64_t>(static_cast<uint64_t>(std::ceil(static_cast<double>(m) * S.alpha)), 1);
    double gam = 0.0;
    for (uint32_t i = 0; i < m; ++i) {
      X.lsum[i] = X.lam[X.g[i]];
      gam += X.lsum[i];
    }
    X.gamma = gam;
  } else {
    for (uint32_t t = 1; t <= K; ++t)
      X.lam[t] = X.lam[t - 1] + static_cast<double>(X.dN[t]) / X.Yd[t];
  }
  X.cL.assign(K + 1, 0);
  X.dL.assign(K + 1, 0);
  X.cA.assign(K + 1, 0);
  X.dA.assign(K + 1, 0);
  X.cNA.assign(K + 1, 0);
  X.dNA.assign(K + 1, 0);
  return false;
}

// One candidate from its LEFT side: per-level counts cL / dL (arrays), and for grf's fast
// rule the left sums X.fl[0] = sum (e - Lambda), X.fl[1] = sum Lambda, X.fl[2] = n_left,
// X.fl[3] = failures left.  Arrays may be null for the fast rule.
void TreeBuilder::surv_eval(uint32_t pos, uint32_t a, uint32_t b, uint32_t na, const uint64_t* cL,
                            const uint64_t* dL) {
  const SurvSpec& S = *d_.sspec;
  SurvScratch& X = *sv_;
  const uint32_t K = X.K;
  if (S.rule == kSvGrfFast) {
    const uint64_t fL = static_cast<uint64_t>(X.fl[3]);
    if (fL < X.mf || X.F - fL < X.mf) return;
    const double U = X.fl[0], E1 = X.fl[1], E2 = X.gamma - E1;
    double stat = 0.0;
    if (E1 > 0 && E2 > 0) stat = U * U * (1 / E1 + 1 / E2);
    if (stat > 0) consider(pos, a, b, stat, na);
    return;
  }
  uint64_t nL = 0, fL = 0;
  for (uint32_t g = 0; g <= K; ++g) {
    nL += cL[g];
    fL += dL[g];
  }
  if (S.rule == kSvGrf) {  // grf's SurvivalSplittingRule (left side)
    if (fL < X.mf || X.F - fL < X.mf) return;
    double num = 0, den = 0, cum = 0;
    const double nl = static_cast<double>(nL);
    for (uint32_t t = 1; t <= K; ++t) {
      cum = cum + static_cast<double>(cL[t - 1]);
      const double Yl = nl - cum;
      if (Yl == 0) break;
      const double Y = X.Yd[t];
      if (Y < 2) break;
      const double dl = static_cast<double>(dL[t]);
      num = num + dl - Yl * X.nw[t];
      den = den + Yl * (Y - Yl) * X.dw[t];
    }
    if (den > 0) {
      const double stat = num * num / den;
      if (stat > 0) consider(pos, a, b, stat, na);
    }
    return;
  }
  // ranger's logrank on the right child (TreeSurvival::findBestSplitValueLogRank)
  const uint64_t nR = X.N - nL;
  if (nL < mb_ || nR < mb_) return;
  double U = 0, V = 0;
  uint64_t cumR = 0;
  for (uint32_t k = 1; k <= K; ++k) {
    cumR += X.cN[k - 1] - cL[k - 1];
    const uint64_t YR = nR - cumR;
    const double Yi = X.Yd[k];
    if (Yi < 2 || YR < 1) break;
    const double di = static_cast<double>(X.dN[k]);
    const double di1 = static_cast<double>(X.dN[k] - dL[k]);
    const double Yi1 = static_cast<double>(YR);
    U += di1 - Yi1 * (di / Yi);
    V += (Yi1 / Yi) * (1.0 - Yi1 / Yi) * ((Yi - di) / (Yi - 1)) * di;
  }
  if (V == 0) return;
  consider(pos, a, b, std::fabs(U / std::sqrt(V)), na);
}

namespace {
// left (+)= the rows' counts
inline void sv_add(SurvScratch& X, uint32_t i, uint64_t* c, uint64_t* d) {
  c[X.g[i]] += X.w[i];
  if (X.e[i]) d[X.g[i]] += X.w[i];
}
}  // namespace

// Numeric variable (logrank-type rules): thresholds between consecutive present codes,
// SPEC 11.3's NA order.
void TreeBuilder::surv_search_var(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end) {
  SurvScratch& X = *sv_;
  const bool fast = d_.sspec->rule == kSvGrfFast;
  const uint32_t m = end - begin;
  const uint32_t nc = d_.codes->n_codes[var];
  const bool col_na = has_na_[var] != 0;
  const uint32_t K = X.K;
  X.ord.clear();
  uint32_t naN = 0;
  double naU = 0, naE = 0, naF = 0, naR = 0;
  if (!fast) {
    std::fill(X.cNA.begin(), X.cNA.end(), 0);
    std::fill(X.dNA.begin(), X.dNA.end(), 0);
  }
  with_column(*d_.codes, var, [&](auto col) {
    const uint32_t* rows = rows_.data() + begin;
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t c = col[rows[i]];
      if (col_na && c == nc) {
        ++naN;
        if (fast) {
          naU += static_cast<double>(X.e[i]) - X.lsum[i];
          naE += X.lsum[i];
          naF += X.e[i];
          naR += 1;
        } else {
          sv_add(X, i, X.cNA.data(), X.dNA.data());
        }
        continue;
      }
      X.ord.emplace_back(c, i);
    }
  });
  std::sort(X.ord.begin(), X.ord.end());
  const size_t no = X.ord.size();
  if (no == 0 || (naN == 0 && X.ord.front().first == X.ord.back().first)) return;
  std::fill(X.cL.begin(), X.cL.end(), 0);
  std::fill(X.dL.begin(), X.dL.end(), 0);
  double lu = 0, le = 0, lf = 0, ln = 0;
  X.fl.assign(4, 0.0);
  auto eval_na = [&](uint32_t a, uint32_t b) {
    if (naN == 0) {
      if (fast) X.fl = {lu, le, ln, lf};
      surv_eval(pos, a, b, kNaDefault, X.cL.data(), X.dL.data());
      return;
    }
    if (fast) {
      X.fl = {lu + naU, le + naE, ln + naR, lf + naF};
      surv_eval(pos, a, b, kNaLeft, nullptr, nullptr);
      X.fl = {lu, le, ln, lf};
      surv_eval(pos, a, b, kNaRight, nullptr, nullptr);
      return;
    }
    for (uint32_t g = 0; g <= K; ++g) {
      X.cA[g] = X.cL[g] + X.cNA[g];
      X.dA[g] = X.dL[g] + X.dNA[g];
    }
    surv_eval(pos, a, b, kNaLeft, X.cA.data(), X.dA.data());
    surv_eval(pos, a, b, kNaRight, X.cL.data(), X.dL.data());
  };
  size_t q = 0;
  while (q < no) {
    const uint32_t c = X.ord[q].first;
    size_t q2 = q;
    while (q2 < no && X.ord[q2].first == c) {
      const uint32_t i = X.ord[q2].second;
      if (fast) {
        lu += static_cast<double>(X.e[i]) - X.lsum[i];
        le += X.lsum[i];
        lf += X.e[i];
        ln += 1;
      } else {
        sv_add(X, i, X.cL.data(), X.dL.data());
      }
      ++q2;
    }
    if (q2 < no) eval_na(c, X.ord[q2].first);
    q = q2;
  }
  if (naN > 0) {  // every non-missing row LEFT
    if (fast) {
      X.fl = {lu, le, ln, lf};
      surv_eval(pos, 0, 0, kNaOnly, nullptr, nullptr);
    } else {
      surv_eval(pos, 0, 0, kNaOnly, X.cL.data(), X.dL.data());
    }
  }
}

// Factor variable (SPEC 26.4): q <= 12 exhaustive masks, else the ordered search by the
// categories' mean martingale residual; the NA category counts as a category.
void TreeBuilder::surv_search_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end) {
  SurvScratch& X = *sv_;
  const bool fast = d_.sspec->rule == kSvGrfFast;
  const uint32_t m = end - begin;
  const uint32_t K = X.K;
  const size_t W = static_cast<size_t>(K + 1);
  uint32_t* bin = X.bin.data();
  uint32_t* list = X.list.data();
  uint32_t u = 0;
  with_column(*d_.codes, var, [&](auto col) {
    const uint32_t* rows = rows_.data() + begin;
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t c = col[rows[i]];
      X.code[i] = c;
      if (bin[c] == 0) {
        bin[c] = 1;
        list[u++] = c;
      }
    }
  });
  std::sort(list, list + u);
  for (uint32_t j = 0; j < u; ++j) bin[list[j]] = j + 1;
  if (u >= 2) {
    // per category: counts per level (two blocks of W), the fast sums, the score sums
    X.cat.assign(static_cast<size_t>(u) * 2 * W, 0);
    X.fsum.assign(static_cast<size_t>(u) * 4, 0.0);
    X.fw.assign(u, 0.0);
    std::vector<double> score(u, 0.0);
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t j = bin[X.code[i]] - 1;
      uint64_t* cc = X.cat.data() + static_cast<size_t>(j) * 2 * W;
      if (!fast) sv_add(X, i, cc, cc + W);
      double* fs = X.fsum.data() + static_cast<size_t>(j) * 4;
      const double lam = X.lam[X.g[i]];
      fs[0] += static_cast<double>(X.e[i]) - lam;
      fs[1] += lam;
      fs[2] += 1;
      fs[3] += X.e[i];
      X.fw[j] += X.w[i];
      score[j] += static_cast<double>(X.w[i]) * (static_cast<double>(X.e[i]) - lam);
    }
    std::vector<uint32_t>& order = fac_order_[pos];
    auto eval_set = [&](uint32_t a, uint32_t na, auto&& in_left) {
      if (fast) {
        double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
        for (uint32_t r = 0; r < u; ++r) {
          if (!in_left(r)) continue;
          const double* fs = X.fsum.data() + static_cast<size_t>(bin[order[r]] - 1) * 4;
          s0 += fs[0];
          s1 += fs[1];
          s2 += fs[2];
          s3 += fs[3];
        }
        X.fl = {s0, s1, s2, s3};
        surv_eval(pos, a, 0, na, nullptr, nullptr);
        return;
      }
      std::fill(X.cA.begin(), X.cA.end(), 0);
      std::fill(X.dA.begin(), X.dA.end(), 0);
      for (uint32_t r = 0; r < u; ++r) {
        if (!in_left(r)) continue;
        const uint64_t* cc = X.cat.data() + static_cast<size_t>(bin[order[r]] - 1) * 2 * W;
        for (size_t g = 0; g < W; ++g) {
          X.cA[g] += cc[g];
          X.dA[g] += cc[W + g];
        }
      }
      surv_eval(pos, a, 0, na, X.cA.data(), X.dA.data());
    };
    if (u <= 12) {  // exhaustive: e_{q-1} always RIGHT, mask ascending
      order.assign(list, list + u);
      const uint32_t nm = (1u << (u - 1)) - 1;
      for (uint32_t mask = 1; mask <= nm; ++mask)
        eval_set(mask, kFactorMask, [mask](uint32_t r) { return ((mask >> r) & 1u) != 0; });
    } else {  // ordered: score ascending, ties by category index
      std::vector<std::pair<double, uint32_t>> key(u);
      for (uint32_t j = 0; j < u; ++j)
        key[j] = {X.fw[j] > 0 ? score[j] / X.fw[j] : 0.0, list[j]};
      std::sort(key.begin(), key.end());
      order.resize(u);
      for (uint32_t r = 0; r < u; ++r) order[r] = key[r].second;
      for (uint32_t r = 1; r < u; ++r)
        eval_set(r, kFactorPrefix, [r](uint32_t s) { return s < r; });
    }
  }
  for (uint32_t j = 0; j < u; ++j) bin[list[j]] = 0;
}

// ranger's C-index rule (TreeSurvival::findBestSplitValueAUC): integer pair counts per
// split position by a difference array.  Numeric variables without missing values.
void TreeBuilder::surv_search_c(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end) {
  SurvScratch& X = *sv_;
  const SurvSpec& S = *d_.sspec;
  const uint32_t m = end - begin;
  const uint32_t* rows = rows_.data() + begin;
  uint32_t* bin = X.bin.data();
  uint32_t* list = X.list.data();
  uint32_t u = 0;
  with_column(*d_.codes, var, [&](auto col) {
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t c = col[rows[i]];
      X.code[i] = c;
      if (bin[c] == 0) {
        bin[c] = 1;
        list[u++] = c;
      }
    }
  });
  std::sort(list, list + u);
  for (uint32_t j = 0; j < u; ++j) bin[list[j]] = j;
  if (u >= 2) {
    X.diff.assign(u, 0);
    X.nleft.assign(u, 0);
    int64_t N = 0, ign = 0;
    for (uint32_t i = 0; i < m; ++i) {
      const int64_t wi = X.w[i];
      N += wi;
      ign += wi * (wi - 1) / 2;
      X.nleft[bin[X.code[i]]] += X.w[i];
    }
    const double* tm = S.time;
    const int* st = S.status;
    for (uint32_t i = 0; i < m; ++i) {
      const double ti = tm[rows[i]];
      const int si = st[rows[i]];
      const uint32_t pi = bin[X.code[i]];
      const int64_t wi = X.w[i];
      for (uint32_t j = i + 1; j < m; ++j) {
        const double tj = tm[rows[j]];
        const int64_t ww = wi * static_cast<int64_t>(X.w[j]);
        // tied times: ranger's status_smaller stays 0, so the pair is ignored
        if (ti == tj) {
          ign += ww;
          continue;
        }
        const bool i_short = ti < tj;
        if ((i_short ? si : st[rows[j]]) != 1) {
          ign += ww;
          continue;
        }
        const uint32_t pj = bin[X.code[j]];
        const uint32_t a = i_short ? pi : pj, b = i_short ? pj : pi;  // short, long
        if (a < b) {
          X.diff[a] += ww;
          X.diff[b] -= ww;
        } else if (b < a) {
          X.diff[b] -= ww;
          X.diff[a] += ww;
        }
      }
    }
    const int64_t Pp = N * (N - 1) / 2;
    const int64_t total = Pp - ign;
    int64_t run = 0;
    uint64_t nl = 0;
    for (uint32_t s = 0; s + 1 < u; ++s) {
      run += X.diff[s];
      nl += X.nleft[s];
      const uint64_t nr = X.N - nl;
      if (nl < mb_ || nr < mb_) continue;
      if (total == 0) continue;
      const double cnt = static_cast<double>(Pp - ign + run);
      const double auc = std::fabs((cnt / 2) / static_cast<double>(total) - 0.5);
      consider(pos, list[s], list[s + 1], auc, kNaDefault);
    }
  }
  for (uint32_t j = 0; j < u; ++j) bin[list[j]] = 0;
}

// SPEC 17.2's numeric draws and snapping, scored by the logrank (ranger mode).
void TreeBuilder::surv_et_var(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end,
                              Stream& rng) {
  SurvScratch& X = *sv_;
  const uint32_t m = end - begin;
  const uint32_t nc = d_.codes->n_codes[var];
  const bool col_na = has_na_[var] != 0;
  const uint32_t K = X.K;
  uint32_t mn = std::numeric_limits<uint32_t>::max(), mx = 0, naN = 0;
  std::fill(X.cNA.begin(), X.cNA.end(), 0);
  std::fill(X.dNA.begin(), X.dNA.end(), 0);
  with_column(*d_.codes, var, [&](auto col) {
    const uint32_t* rows = rows_.data() + begin;
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t c = col[rows[i]];
      X.code[i] = c;
      if (col_na && c == nc) {
        ++naN;
        sv_add(X, i, X.cNA.data(), X.dNA.data());
      } else {
        mn = std::min(mn, c);
        mx = std::max(mx, c);
      }
    }
  });
  if (mn == std::numeric_limits<uint32_t>::max() || mn >= mx) return;
  const uint32_t r = P_.num_random_splits;
  const std::vector<double>& lo = d_.codes->lo[var];
  const std::vector<double>& hi = d_.codes->hi[var];
  const bool exact = et_binned_[var] == 0;
  const double vlo = exact ? hi[mn] : lo[mn], vhi = hi[mx];
  for (uint32_t i = 0; i < r; ++i) et_u_[i] = vlo + uniform01(rng) * (vhi - vlo);
  if (r > 1) std::sort(et_u_.begin(), et_u_.begin() + r);
  for (uint32_t i = 0; i < r; ++i) {
    const double v = et_u_[i];
    const uint32_t t =
        static_cast<uint32_t>(std::upper_bound(hi.begin() + mn, hi.begin() + mx + 1, v) - hi.begin());
    if (!exact && t <= mx && lo[t] <= v) {
      bool up;
      if (t == mn) {
        up = true;
      } else if (t == mx) {
        up = false;
      } else {
        const double L = smid(hi[t - 1], lo[t]), U = smid(hi[t], lo[t + 1]);
        up = !(v - L <= U - v);
      }
      if (up) {
        et_val_[i] = smid(hi[t], lo[t + 1]);
        et_sc_[i] = t;
      } else {
        et_val_[i] = smid(hi[t - 1], lo[t]);
        et_sc_[i] = t - 1;
      }
    } else {
      et_val_[i] = v;
      et_sc_[i] = t - 1;
    }
  }
  for (uint32_t i = 0; i < r; ++i) {
    const uint32_t sc = et_sc_[i];
    std::fill(X.cL.begin(), X.cL.end(), 0);
    std::fill(X.dL.begin(), X.dL.end(), 0);
    for (uint32_t q = 0; q < m; ++q) {
      const uint32_t c = X.code[q];
      if (c <= sc && !(col_na && c == nc)) sv_add(X, q, X.cL.data(), X.dL.data());
    }
    const uint32_t idx = static_cast<uint32_t>(et_v_.size());
    et_v_.push_back(et_val_[i]);
    if (naN == 0) {
      surv_eval(pos, sc, idx, kNaDefault, X.cL.data(), X.dL.data());
    } else {
      for (uint32_t g = 0; g <= K; ++g) {
        X.cA[g] = X.cL[g] + X.cNA[g];
        X.dA[g] = X.dL[g] + X.dNA[g];
      }
      surv_eval(pos, sc, idx, kNaLeft, X.cA.data(), X.dA.data());
      surv_eval(pos, sc, idx, kNaRight, X.cL.data(), X.dL.data());
    }
  }
}

// SPEC 17.2's random partitions (the NA category last), scored by the logrank.
void TreeBuilder::surv_et_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end,
                                 Stream& rng) {
  SurvScratch& X = *sv_;
  const uint32_t m = end - begin;
  uint8_t* mark = et_mark_.data();
  const size_t cstart = et_cat_.size();
  with_column(*d_.codes, var, [&](auto col) {
    const uint32_t* rows = rows_.data() + begin;
    for (uint32_t i = 0; i < m; ++i) {
      const uint32_t c = col[rows[i]];
      X.code[i] = c;
      if (!mark[c]) {
        mark[c] = 1;
        et_cat_.push_back(c);
      }
    }
  });
  std::sort(et_cat_.begin() + static_cast<std::ptrdiff_t>(cstart), et_cat_.end());
  const uint32_t q = static_cast<uint32_t>(et_cat_.size() - cstart);
  et_cat_start_[pos] = static_cast<uint32_t>(cstart);
  et_cat_len_[pos] = q;
  const uint32_t* cats = et_cat_.data() + cstart;
  uint32_t* bin = X.bin.data();
  for (uint32_t j = 0; j < q; ++j) bin[cats[j]] = j;
  if (q >= 2) {
    const uint32_t r = P_.num_random_splits;
    for (uint32_t i = 0; i < r; ++i) {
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
      std::fill(X.cL.begin(), X.cL.end(), 0);
      std::fill(X.dL.begin(), X.dL.end(), 0);
      for (uint32_t s = 0; s < m; ++s)
        if (b[bin[X.code[s]]]) sv_add(X, s, X.cL.data(), X.dL.data());
      surv_eval(pos, static_cast<uint32_t>(off), 0, kEtFactor, X.cL.data(), X.dL.data());
    }
  }
  for (uint32_t j = 0; j < q; ++j) {
    mark[cats[j]] = 0;
    bin[cats[j]] = 0;
  }
}

void TreeBuilder::process_surv(const StackItem& item, Tree& out) {
  const SurvSpec& S = *d_.sspec;
  const uint32_t node = item.node;
  Stream rng(item.key);
  const uint32_t m = item.end - item.begin;
  const uint32_t* rows = rows_.data() + item.begin;
  uint64_t N = 0;
  for (uint32_t i = 0; i < m; ++i) N += w_[rows[i]];
  N_ = N;
  if (fix_node_ != kNoValue32) {
    // the left child of fix_node_: the parent's default NA direction (SPEC 11.3)
    if (2 * N_ < fix_N_) out.nodes[fix_node_].var_flags |= kNaRightBit;
    fix_node_ = kNoValue32;
  }
  auto leaf = [&]() {
    out.nodes[node] = Node{0, 0, 0.0};
    out.split_code[node] = kNoValue32;
  };
  if (N_ <= P_.min_node_size || (P_.max_depth > 0 && item.depth >= P_.max_depth) ||
      surv_node(rows, m)) {
    leaf();
    return;
  }
  if (S.mode == 0 && S.rule != kSvMaxstat && N_ < 2 * mb_) {  // (SPEC 30.6: not maxstat)  // no child pair can reach min.bucket (ranger)
    leaf();
    return;
  }

  // mtry (SPEC 4 / 15.3 / 22.4), as process()
  const uint32_t p = static_cast<uint32_t>(d_.p);
  uint32_t mtry;
  if (vsel_) {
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
  tol_ = 0.0;  // SPEC 26.4: ties by exact equality
  best_ = -std::numeric_limits<double>::infinity();
  cands_.clear();
  if (reg_) reg_node(mtry, item.depth, 0.0);  // SPEC 22.6
  const bool et = S.rule == kSvExtra;
  if (et) {
    if (!et_ready_) et_init();
    et_v_.clear();
    et_cat_.clear();
    et_fbits_.clear();
  }
  if (S.rule == kSvMaxstat) maxstat_search(mtry, item.begin, item.end, true);  // SPEC 30.6
  for (uint32_t pos = 0; S.rule != kSvMaxstat && pos < mtry; ++pos) {
    const uint32_t var = vars_[pos];
    const bool fac = d_.codes->is_factor[var] != 0;
    if (et) {
      if (fac) surv_et_factor(pos, var, item.begin, item.end, rng);
      else surv_et_var(pos, var, item.begin, item.end, rng);
    } else if (S.rule == kSvC || S.rule == kSvCIgnoreTies) {
      surv_search_c(pos, var, item.begin, item.end);
    } else if (fac) {
      surv_search_factor(pos, var, item.begin, item.end);
    } else {
      surv_search_var(pos, var, item.begin, item.end);
    }
  }
  if (cands_.empty()) {
    leaf();
    return;
  }

  const uint32_t n_tied = static_cast<uint32_t>(cands_.size());
  Candidate ch = cands_[n_tied > 1 ? rng.bounded(n_tied) : 0];
  const uint32_t var = vars_[ch.pos];
  reg_mark(var);  // SPEC 22.6
  double et_sv = 0.0;
  if (et) et_resolve(ch, et_sv);  // SPEC 17: to a section-5 / 11.4 candidate
  const uint32_t nc = d_.codes->n_codes[var];
  double sv = 0.0;
  uint32_t sc = kNoValue32;
  const bool fac = ch.na >= kFactorPrefix;
  if (fac) {
    // split_factor below
  } else if (et) {
    sv = et_sv;
    sc = ch.a;
  } else if (ch.na == kNaOnly) {
    sv = std::numeric_limits<double>::infinity();
    sc = nc - 1;
  } else {
    const std::vector<double>& hiv = d_.codes->hi[var];
    const std::vector<double>& lov = d_.codes->lo[var];
    sv = smid(hiv[ch.a], lov[ch.b]);
    sc = static_cast<uint32_t>(
        std::upper_bound(hiv.begin() + ch.a, hiv.begin() + ch.b, sv) - hiv.begin() - 1);
    const uint32_t t = sc + 1;  // straddle rule (binned mode only; SPEC 5)
    if (t < ch.b && lov[t] <= sv) {
      const double L = smid(hiv[sc], lov[t]);
      const double U = smid(hiv[t], lov[t + 1]);
      if (sv - L <= U - sv) {
        sv = L;
      } else {
        sv = U;
        sc = t;
      }
    }
  }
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
  const bool na_right = fac ? fac_na_right : (ch.na == kNaRight || ch.na == kNaOnly);
  out.nodes[node] = Node{left, var | (na_right ? kNaRightBit : 0u) | (fac ? kFactorBit : 0u), sv};
  out.split_code[node] = sc;
  if (ch.na == kNaDefault) {
    fix_node_ = node;
    fix_N_ = N_;
  }
  if (keep_dec_) {
    out.decrease.resize(out.nodes.size(), 0.0);
    out.decrease[node] = ch.raw;  // the unregularized statistic
  }
  stack_.push_back(StackItem{left + 1, mid, item.end, item.depth + 1, right_key(item.key)});
  stack_.push_back(StackItem{left, item.begin, mid, item.depth + 1, left_key(item.key)});
}

// SPEC 26.5 / 26.9: leaf values and (ranger) leaf curves from the final tree's estimation
// rows: the in-bag rows, J2 with honesty, or (j1_rows != kNoValue32) the first j1_rows of
// rows_ at the root.
void TreeBuilder::surv_leaves(Tree& out, uint32_t j1_rows) {
  const SurvSpec& S = *d_.sspec;
  const CodeMatrix& cm = *d_.codes;
  const size_t G = out.nodes.size();
  const uint32_t n = static_cast<uint32_t>(d_.n);
  std::vector<uint32_t> er;  // estimation rows, increasing
  if (j1_rows != kNoValue32) {
    er.assign(rows_.begin(), rows_.begin() + j1_rows);
    std::sort(er.begin(), er.end());
  } else if (P_.honesty) {
    er.assign(est_.begin(), est_.begin() + n_est_);
  } else {
    for (uint32_t i = 0; i < n; ++i)
      if (w_[i] > 0) er.push_back(i);
  }
  std::vector<uint32_t> lf(er.size());
  std::vector<uint32_t> start(G + 1, 0);
  for (size_t q = 0; q < er.size(); ++q) {
    lf[q] = G == 1 ? 0u : leaf_by_codes(out, cm, er[q]);
    ++start[lf[q] + 1];
  }
  for (size_t g = 0; g < G; ++g) start[g + 1] += start[g];
  std::vector<uint32_t> pos(start.begin(), start.end() - 1), byleaf(er.size());
  for (size_t q = 0; q < er.size(); ++q) byleaf[pos[lf[q]]++] = er[q];
  const int* tix = S.tix;
  const int* st = S.status;
  const uint32_t D = S.D;
  const bool ranger = S.mode == 0;
  if (ranger) out.chf_len.assign(G, 0);
  std::vector<std::pair<uint32_t, uint32_t>> ent;  // (a, row)
  for (size_t g = 0; g < G; ++g) {
    if (out.nodes[g].left != 0) continue;
    const uint32_t b0 = start[g], b1 = start[g + 1];
    if (b0 == b1) {  // empty honest leaf
      out.nodes[g].value = kNaN;
      continue;
    }
    if (!ranger) {  // grf: the event fraction
      uint64_t sw = 0, se = 0;
      for (uint32_t q = b0; q < b1; ++q) {
        const uint32_t r = byleaf[q];
        sw += w_[r];
        se += st[r] == 1 ? w_[r] : 0u;
      }
      out.nodes[g].value = static_cast<double>(se) / static_cast<double>(sw);
      continue;
    }
    ent.clear();
    uint64_t Nl = 0;
    for (uint32_t q = b0; q < b1; ++q) {
      const uint32_t r = byleaf[q];
      ent.emplace_back(static_cast<uint32_t>(tix[r]), r);
      Nl += w_[r];
    }
    std::sort(ent.begin(), ent.end());
    uint64_t before = 0;  // sum w with a' < a
    uint32_t len = 0;
    double chf = 0.0, val = 0.0;
    uint32_t last_t = 0;
    bool any = false;
    for (size_t q = 0; q < ent.size();) {
      const uint32_t a = ent[q].first;
      uint64_t d = 0, wa = 0;
      size_t q2 = q;
      while (q2 < ent.size() && ent[q2].first == a) {
        const uint32_t r = ent[q2].second;
        wa += w_[r];
        if (st[r] == 1 && a < D) d += w_[r];
        ++q2;
      }
      if (d > 0) {
        const double h = static_cast<double>(d) / static_cast<double>(Nl - before);
        if (any) val += chf * static_cast<double>(a - last_t);
        chf += h;
        last_t = a;
        any = true;
        out.chf_time.push_back(a);
        out.chf_haz.push_back(h);
        ++len;
      }
      before += wa;
      q = q2;
    }
    if (any) val += chf * static_cast<double>(D - last_t);
    out.chf_len[g] = len;
    out.nodes[g].value = val;
  }
}

}  // namespace frf
