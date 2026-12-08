// SPEC 30: ranger 0.18.0's remaining split rules.  maxstat (regression and, through
// process_surv, survival), beta and poisson (regression), hellinger (binary classification
// and probability).  Their own per-node search (process_rule, dispatched per tree from
// grow()), so the tuned default searches are untouched.  Plain C++ (no R API): runs in
// worker threads.
#include "fpcontract.h"  // first: see the header
#include "grow.h"
#include "surv.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <numeric>
#include <vector>

namespace frf {

struct RuleScratch {
  std::vector<uint32_t> code;      // per local row: its code (then its group)
  std::vector<uint32_t> mark;      // per code: 1 + group index (zero between variables)
  std::vector<uint32_t> pres;      // present codes ascending (the groups)
  std::vector<std::pair<uint32_t, uint32_t>> ord;  // (code, local row), wide columns
  std::vector<double> gw, g1, g2, g3, g4;          // per group sums
  std::vector<double> gmn, gmx, sfx;               // beta: per group y range; suffix sums
  std::vector<uint64_t> c0, c1;                    // hellinger: per group class counts
  std::vector<double> score;       // maxstat: per local row
  std::vector<uint32_t> idx;       // maxstat: sort scratch
  std::vector<double> fkey;        // hellinger factors: per group N_1 / N
  std::vector<uint32_t> ford;      // hellinger factors: group order
  std::vector<double> ppar;        // poisson: per node, its parent's in-bag mean
};

namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kPi = 3.14159265358979323846;

inline double rmid(double p, double q) {
  const double m = p + (q - p) / 2;
  return m >= q ? p : m;
}

// Thread-safe log-gamma for x > 0 (Lanczos, g = 7, n = 9; |rel. error| ~ 1e-15).  The C
// library's lgamma writes the global signgam (SPEC 30.3).
double lgam(double x) {
  static const double c[9] = {0.99999999999980993,  676.5203681218851,
                              -1259.1392167224028,  771.32342877765313,
                              -176.61502916214059,  12.507343278686905,
                              -0.13857109526572012, 9.9843695780195716e-6,
                              1.5056327351493116e-7};
  if (x < 0.5) return lgam(x + 1.0) - std::log(x);
  x -= 1.0;
  double a = c[0];
  const double t = x + 7.5;
  for (int i = 1; i < 9; ++i) a += c[i] / (x + i);
  return 0.91893853320467274178 + (x + 0.5) * std::log(t) - t + std::log(a);
}

// ranger's betaLogLik summed over a side of n rows with sums of log y, log(1 - y) (y
// clamped to [eps, 1 - eps]); mu and phi clamped as ranger.
double beta_ll(double n, double mu, double phi, double sly, double sl1) {
  if (mu < kEps) mu = kEps;
  else if (mu >= 1) mu = 1 - kEps;
  if (phi < kEps) phi = kEps;
  return n * (lgam(phi) - lgam(mu * phi) - lgam((1 - mu) * phi)) + (mu * phi - 1) * sly +
         ((1 - mu) * phi - 1) * sl1;
}

inline double xlogy(double x, double y) { return x == 0 ? 0.0 : x * std::log(y); }

inline double clamp01(double y) {
  if (y < kEps) return kEps;
  if (y >= 1) return 1 - kEps;
  return y;
}

inline double pstdnorm(double x) { return 0.5 * (1 + std::erf(x / std::sqrt(2.0))); }
inline double dstdnorm(double x) { return std::exp(-0.5 * x * x) / std::sqrt(2 * kPi); }

}  // namespace

// The variable's present codes (rs.pres, ascending) and per local row its group index
// (rs.code).  Counting through rs.mark for narrow columns, else a sort.
void TreeBuilder::rule_group(uint32_t var, uint32_t begin, uint32_t end) {
  RuleScratch& s = *rs_;
  const uint32_t m = end - begin;
  const uint32_t* rows = rows_.data() + begin;
  uint32_t* code = s.code.data();
  with_column(*d_.codes, var, [&](auto col) {
    for (uint32_t i = 0; i < m; ++i) code[i] = col[rows[i]];
  });
  const uint32_t nc = d_.codes->n_codes[var] + 1;  // with the NA code
  s.pres.clear();
  if (nc <= 4u * m + 64u) {
    uint32_t* mk = s.mark.data();
    for (uint32_t i = 0; i < m; ++i) mk[code[i]] = 1;
    for (uint32_t c = 0; c < nc; ++c)
      if (mk[c]) {
        s.pres.push_back(c);
        mk[c] = static_cast<uint32_t>(s.pres.size());
      }
    for (uint32_t i = 0; i < m; ++i) code[i] = mk[code[i]] - 1;
    for (uint32_t c : s.pres) mk[c] = 0;
  } else {
    s.ord.resize(m);
    for (uint32_t i = 0; i < m; ++i) s.ord[i] = {code[i], i};
    std::sort(s.ord.begin(), s.ord.end());
    uint32_t g = 0;
    for (uint32_t k = 0; k < m; ++k) {
      if (k == 0 || s.ord[k].first != s.ord[k - 1].first) {
        s.pres.push_back(s.ord[k].first);
        g = static_cast<uint32_t>(s.pres.size()) - 1;
      }
      code[s.ord[k].second] = g;
    }
  }
}

// Numeric variable (beta, poisson, hellinger): thresholds between consecutive present codes.
void TreeBuilder::rule_search_var(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end) {
  RuleScratch& s = *rs_;
  rule_group(var, begin, end);
  const uint32_t q = static_cast<uint32_t>(s.pres.size());
  if (q < 2) return;
  const uint32_t m = end - begin;
  const uint32_t* rows = rows_.data() + begin;
  const uint32_t* g = s.code.data();
  const uint32_t* pw = pw_.data();
  const uint64_t mb = mb_;
  const int rule = P_.split_rule;
  if (rule == kRuleHellinger) {
    s.c0.assign(q, 0);
    s.c1.assign(q, 0);
    for (uint32_t i = 0; i < m; ++i) (pcls_[i] ? s.c1 : s.c0)[g[i]] += pw[i];
    const double N0 = static_cast<double>(Nk_[0]), N1 = static_cast<double>(Nk_[1]);
    uint64_t L0 = 0, L1 = 0;
    for (uint32_t k = 0; k + 1 < q; ++k) {
      L0 += s.c0[k];
      L1 += s.c1[k];
      const uint64_t NL = L0 + L1, NR = N_ - NL;
      if (NL < mb || NR < mb) continue;
      const double tpr = static_cast<double>(Nk_[1] - L1) / N1;
      const double fpr = static_cast<double>(Nk_[0] - L0) / N0;
      const double a1 = std::sqrt(tpr) - std::sqrt(fpr);
      const double a2 = std::sqrt(1 - tpr) - std::sqrt(1 - fpr);
      const double dec = std::sqrt(a1 * a1 + a2 * a2);
      consider(pos, s.pres[k], s.pres[k + 1], dec, kNaDefault);
    }
    return;
  }
  const double* y = d_.yreg;
  s.gw.assign(q, 0.0);
  s.g1.assign(q, 0.0);
  if (rule == kRulePoisson) {
    for (uint32_t i = 0; i < m; ++i) {
      s.gw[g[i]] += pw[i];
      s.g1[g[i]] += pw[i] * y[rows[i]];
    }
    double S = 0.0;
    for (uint32_t k = 0; k < q; ++k) S += s.g1[k];
    uint64_t NL = 0;
    double SL = 0.0;
    for (uint32_t k = 0; k + 1 < q; ++k) {
      NL += static_cast<uint64_t>(s.gw[k]);
      SL += s.g1[k];
      const uint64_t NR = N_ - NL;
      if (NL < mb || NR < mb) continue;
      const double SR = S - SL;
      const double crit = xlogy(SL, SL / static_cast<double>(NL)) +
                          xlogy(SR, SR / static_cast<double>(NR));
      if (std::isnan(crit)) continue;
      consider(pos, s.pres[k], s.pres[k + 1], crit, kNaDefault);
    }
    return;
  }
  // beta (SPEC 30.3): sums of (y - c), (y - c)^2, log y, log(1 - y) and the y range per
  // group, c = node mean.  The right side's sums are suffix sums (not totals minus the left:
  // that cancellation can fake a variance >= eps), and a side whose y are all equal is
  // inadmissible outright (its variance is 0).
  const double c = mu_;
  const double inf = std::numeric_limits<double>::infinity();
  s.g2.assign(q, 0.0);
  s.g3.assign(q, 0.0);
  s.g4.assign(q, 0.0);
  s.gmn.assign(q, inf);
  s.gmx.assign(q, -inf);
  for (uint32_t i = 0; i < m; ++i) {
    const double w = pw[i], yi = y[rows[i]], d = yi - c, yc = clamp01(yi);
    const uint32_t k = g[i];
    s.gw[k] += w;
    s.g1[k] += w * d;
    s.g2[k] += w * d * d;
    s.g3[k] += w * std::log(yc);
    s.g4[k] += w * std::log(1 - yc);
    s.gmn[k] = std::min(s.gmn[k], yi);
    s.gmx[k] = std::max(s.gmx[k], yi);
  }
  // suffix: per k, the sums over groups k + 1 .. q - 1 (n, d1, d2, l1, l2, min, max)
  s.sfx.assign(static_cast<size_t>(q) * 7, 0.0);
  {
    double R[7] = {0, 0, 0, 0, 0, inf, -inf};
    for (uint32_t k = q; k-- > 1;) {
      R[0] += s.gw[k];
      R[1] += s.g1[k];
      R[2] += s.g2[k];
      R[3] += s.g3[k];
      R[4] += s.g4[k];
      R[5] = std::min(R[5], s.gmn[k]);
      R[6] = std::max(R[6], s.gmx[k]);
      std::copy(R, R + 7, &s.sfx[static_cast<size_t>(k - 1) * 7]);
    }
  }
  auto side = [&](double n, double d1, double d2, double l1, double l2, double lo, double hi,
                  double& ll) {
    if (n < 2 || lo == hi) return false;
    const double var = (d2 - d1 * d1 / n) / (n - 1);
    if (var < kEps) return false;
    const double mu = c + d1 / n;
    ll = beta_ll(n, mu, mu * (1 - mu) / var - 1, l1, l2);
    return true;
  };
  uint64_t NL = 0;
  double A1 = 0, A2 = 0, A3 = 0, A4 = 0, lo = inf, hi = -inf;
  for (uint32_t k = 0; k + 1 < q; ++k) {
    NL += static_cast<uint64_t>(s.gw[k]);
    A1 += s.g1[k];
    A2 += s.g2[k];
    A3 += s.g3[k];
    A4 += s.g4[k];
    lo = std::min(lo, s.gmn[k]);
    hi = std::max(hi, s.gmx[k]);
    const uint64_t NR = N_ - NL;
    if (NL < mb || NR < mb) continue;
    const double* R = &s.sfx[static_cast<size_t>(k) * 7];
    double llL, llR;
    if (!side(static_cast<double>(NL), A1, A2, A3, A4, lo, hi, llL) ||
        !side(static_cast<double>(NR), R[1], R[2], R[3], R[4], R[5], R[6], llR))
      continue;
    const double crit = llL + llR;
    if (std::isnan(crit)) continue;
    consider(pos, s.pres[k], s.pres[k + 1], crit, kNaDefault);
  }
}

// Hellinger on an unordered factor (SPEC 30.5): categories by N_1 / N, ties by code, prefix
// candidates over fac_order_[pos].
void TreeBuilder::rule_search_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end) {
  RuleScratch& s = *rs_;
  rule_group(var, begin, end);
  const uint32_t q = static_cast<uint32_t>(s.pres.size());
  if (q < 2) return;
  const uint32_t m = end - begin;
  const uint32_t* g = s.code.data();
  const uint32_t* pw = pw_.data();
  s.c0.assign(q, 0);
  s.c1.assign(q, 0);
  for (uint32_t i = 0; i < m; ++i) (pcls_[i] ? s.c1 : s.c0)[g[i]] += pw[i];
  s.fkey.resize(q);
  s.ford.resize(q);
  for (uint32_t k = 0; k < q; ++k) {
    s.fkey[k] = static_cast<double>(s.c1[k]) / static_cast<double>(s.c0[k] + s.c1[k]);
    s.ford[k] = k;
  }
  std::sort(s.ford.begin(), s.ford.end(), [&](uint32_t a, uint32_t b) {
    return s.fkey[a] < s.fkey[b] || (s.fkey[a] == s.fkey[b] && a < b);
  });
  std::vector<uint32_t>& order = fac_order_[pos];
  order.resize(q);
  for (uint32_t k = 0; k < q; ++k) order[k] = s.pres[s.ford[k]];
  const double N0 = static_cast<double>(Nk_[0]), N1 = static_cast<double>(Nk_[1]);
  const uint64_t mb = mb_;
  uint64_t L0 = 0, L1 = 0;
  for (uint32_t r = 1; r < q; ++r) {
    const uint32_t k = s.ford[r - 1];
    L0 += s.c0[k];
    L1 += s.c1[k];
    const uint64_t NL = L0 + L1, NR = N_ - NL;
    if (NL < mb || NR < mb) continue;
    const double tpr = static_cast<double>(Nk_[1] - L1) / N1;
    const double fpr = static_cast<double>(Nk_[0] - L0) / N0;
    const double a1 = std::sqrt(tpr) - std::sqrt(fpr);
    const double a2 = std::sqrt(1 - tpr) - std::sqrt(1 - fpr);
    consider(pos, r, 0, std::sqrt(a1 * a1 + a2 * a2), kFactorPrefix);
  }
}

// SPEC 30.6: maximally selected rank statistics over the node's mtry variables; leaves at
// most one candidate (decrease = T) in cands_.
void TreeBuilder::maxstat_search(uint32_t mtry, uint32_t begin, uint32_t end, bool surv) {
  if (!rs_) {
    rs_ = std::make_shared<RuleScratch>();
    rs_->code.resize(d_.n);
    rs_->mark.assign(static_cast<size_t>(d_.codes->max_codes) + 2, 0);
  }
  RuleScratch& s = *rs_;
  const uint32_t m = end - begin;
  const uint32_t* rows = rows_.data() + begin;
  // weights of the local rows (process_surv does not fill pw_)
  uint64_t N = 0;
  for (uint32_t i = 0; i < m; ++i) N += w_[rows[i]];
  const double Nd = static_cast<double>(N);
  // scores per local row
  s.score.resize(m);
  s.idx.resize(m);
  std::iota(s.idx.begin(), s.idx.end(), 0u);
  if (!surv) {
    const double* y = d_.yreg;
    std::sort(s.idx.begin(), s.idx.end(), [&](uint32_t a, uint32_t b) {
      const double ya = y[rows[a]], yb = y[rows[b]];
      return ya < yb || (ya == yb && a < b);
    });
    uint64_t cum = 0;
    for (uint32_t k = 0; k < m;) {
      uint32_t e = k;
      uint64_t W = 0;
      const double yk = y[rows[s.idx[k]]];
      while (e < m && y[rows[s.idx[e]]] == yk) W += w_[rows[s.idx[e++]]];
      const double rk = static_cast<double>(cum) + (static_cast<double>(W) + 1) / 2;
      for (uint32_t j = k; j < e; ++j) s.score[s.idx[j]] = rk;
      cum += W;
      k = e;
    }
  } else {
    const SurvSpec& S = *d_.sspec;
    const double* t = S.time;
    const int* st = S.status;
    std::sort(s.idx.begin(), s.idx.end(), [&](uint32_t a, uint32_t b) {
      const double ta = t[rows[a]], tb = t[rows[b]];
      return ta < tb || (ta == tb && a < b);
    });
    uint64_t cum = 0;
    double cs = 0.0;
    for (uint32_t k = 0; k < m;) {
      uint32_t e = k;
      uint64_t W = 0, D = 0;
      const double tk = t[rows[s.idx[k]]];
      while (e < m && t[rows[s.idx[e]]] == tk) {
        const uint32_t r = rows[s.idx[e++]];
        W += w_[r];
        if (st[r] == 1) D += w_[r];
      }
      cum += W;
      // ranger: status / (n - i), i the group's last expanded position
      cs += static_cast<double>(D) / static_cast<double>(N - (cum - 1));
      for (uint32_t j = k; j < e; ++j) s.score[s.idx[j]] = (st[rows[s.idx[j]]] == 1 ? 1.0 : 0.0) - cs;
      k = e;
    }
  }
  double A = 0.0;
  for (uint32_t i = 0; i < m; ++i) A += w_[rows[i]] * s.score[i];
  const double mean = A / Nd;
  double Q = 0.0;
  for (uint32_t i = 0; i < m; ++i) {
    const double d = s.score[i] - mean;
    Q += w_[rows[i]] * d * d;
  }
  const double minprop = P_.minprop, maxprop = 1 - minprop;
  const uint64_t minsplit =
      Nd * minprop > 1 ? static_cast<uint64_t>(Nd * minprop - 1) : uint64_t{0};
  const uint64_t maxsplit = static_cast<uint64_t>(Nd * maxprop - 1);
  const double logprop = std::log((maxprop * (1 - minprop)) / ((1 - maxprop) * minprop));
  const double nn1 = static_cast<double>(N * (N - 1));

  double best_p = std::numeric_limits<double>::max(), best_T = 0.0;
  uint32_t best_pos = 0, best_a = 0, best_b = 0;
  uint32_t n_stat = 0;
  std::vector<double>& pv = s.fkey;  // the variables' p-values
  pv.clear();
  for (uint32_t pos = 0; pos < mtry; ++pos) {
    const uint32_t var = vars_[pos];
    rule_group(var, begin, end);
    const uint32_t q = static_cast<uint32_t>(s.pres.size());
    if (q < 2) continue;
    s.gw.assign(q, 0.0);
    s.g1.assign(q, 0.0);
    const uint32_t* g = s.code.data();
    for (uint32_t i = 0; i < m; ++i) {
      const double w = w_[rows[i]];
      s.gw[g[i]] += w;
      s.g1[g[i]] += w * s.score[i];
    }
    double T = -1.0;
    uint32_t ca = 0;
    uint64_t nl = 0;
    double S = 0.0;
    for (uint32_t k = 0; k + 1 < q; ++k) {
      nl += static_cast<uint64_t>(s.gw[k]);
      S += s.g1[k];
      const uint64_t i = nl - 1;
      if (i > maxsplit) break;
      if (i < minsplit) continue;
      const double E = static_cast<double>(nl) / Nd * A;
      const double V = static_cast<double>(nl) * static_cast<double>(N - nl) / nn1 * Q;
      const double t = std::fabs((S - E) / std::sqrt(V));
      if (t > T) {
        T = t;
        ca = k;
      }
    }
    if (!(T > -1.0)) continue;
    // p-value: min(Lau92, Lau94); survival drops the last count (unadjusted if one is left)
    const double b = T;
    const uint32_t nm = surv ? q - 1 : q;
    double p;
    if (surv && nm == 1) {
      p = 2 * pstdnorm(-b);
    } else {
      double p92;
      if (b < 1) {
        p92 = 1.0;
      } else {
        const double db = dstdnorm(b);
        const double x = 4 * db / b + db * (b - 1 / b) * logprop;
        p92 = x > 0 ? x : 0.0;
      }
      double D = 0.0;
      uint64_t c1 = 0;
      for (uint32_t k = 0; k + 1 < nm; ++k) {
        c1 += static_cast<uint64_t>(s.gw[k]);
        const double m1 = static_cast<double>(c1);
        const double m2 = static_cast<double>(c1 + static_cast<uint64_t>(s.gw[k + 1]));
        const double tt = std::sqrt(1.0 - m1 * (Nd - m2) / ((Nd - m1) * m2));
        D += 1 / kPi * std::exp(-b * b / 2) * (tt - (b * b / 4 - 1) * (tt * tt * tt) / 6);
      }
      const double p94 = 2 * (1 - pstdnorm(b)) + D;
      p = std::min(p92, p94);
    }
    pv.push_back(p);
    ++n_stat;
    if (p < best_p) {
      best_p = p;
      best_T = T;
      best_pos = pos;
      best_a = s.pres[ca];
      best_b = s.pres[ca + 1];
    }
  }
  if (n_stat == 0) return;
  // Benjamini-Hochberg adjusted value of the smallest p: min_k (n / k) p_(k)
  std::sort(pv.begin(), pv.end());
  double adj = std::numeric_limits<double>::infinity();
  for (uint32_t k = 0; k < n_stat; ++k)
    adj = std::min(adj, static_cast<double>(n_stat) / static_cast<double>(k + 1) * pv[k]);
  if (adj > P_.ms_alpha) return;
  cands_.push_back(Candidate{best_pos, best_a, best_b, kNaDefault, best_T, best_T});
}

// A leaf from the node's payload; poisson's all-zero leaf (SPEC 30.4).
void TreeBuilder::rule_leaf(uint32_t node, Stream& rng, Tree& out) {
  make_leaf(node, rng, out);
  if (P_.split_rule == kRulePoisson && mu_ == 0.0) {
    double v = 0.0;
    if (node != 0) {
      const double mp = rs_->ppar[node];
      const double a = static_cast<double>(N_) * mp / (static_cast<double>(N_) * mp + P_.poisson_tau);
      v = a * mu_ + (1 - a) * mp;
    }
    out.nodes[node].value = v;
  }
}

void TreeBuilder::process_rule(const StackItem& item, Tree& out) {
  if (!rs_) {
    rs_ = std::make_shared<RuleScratch>();
    rs_->code.resize(d_.n);
    rs_->mark.assign(static_cast<size_t>(d_.codes->max_codes) + 2, 0);
  }
  const uint32_t node = item.node;
  Stream rng(item.key);
  gather_payload(item.begin, item.end);
  const uint32_t m = item.end - item.begin;
  if (fix_node_ != kNoValue32) {
    // the left child of fix_node_: the parent's default NA direction (SPEC 11.3)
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
  if (N_ <= P_.min_node_size || (P_.max_depth > 0 && item.depth >= P_.max_depth) || pure ||
      (!P_.min_node_class.empty() && class_too_small())) {
    rule_leaf(node, rng, out);
    return;
  }
  const uint32_t p = static_cast<uint32_t>(d_.p);
  uint32_t mtry;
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
  if (P_.debug) {
    dbg.mtry_start[node] = static_cast<uint32_t>(dbg.mtry_flat.size());
    dbg.mtry_len[node] = static_cast<int32_t>(mtry);
    dbg.mtry_flat.insert(dbg.mtry_flat.end(), vars_.begin(), vars_.begin() + mtry);
  }
  tol_ = 0.0;  // SPEC 30.2: exact ties
  best_ = -std::numeric_limits<double>::infinity();
  cands_.clear();
  if (P_.alpha > 0) {  // SPEC 15.1
    const double k = std::ceil(P_.alpha * static_cast<double>(N_));
    mb_ = std::max<uint64_t>(P_.min_bucket, static_cast<uint64_t>(k));
  }
  if (P_.split_rule == kRuleMaxstat) {
    maxstat_search(mtry, item.begin, item.end, false);
  } else {
    for (uint32_t pos = 0; pos < mtry; ++pos) {
      const uint32_t var = vars_[pos];
      if (d_.codes->is_factor[var])
        rule_search_factor(pos, var, item.begin, item.end);
      else
        rule_search_var(pos, var, item.begin, item.end);
    }
  }
  if (cands_.empty()) {
    rule_leaf(node, rng, out);
    return;
  }
  const uint32_t n_tied = static_cast<uint32_t>(cands_.size());
  Candidate ch = cands_[n_tied > 1 ? rng.bounded(n_tied) : 0];
  // SPEC 30.3 / 30.4: ranger's impurity value for beta and poisson, the criterion minus the
  // variance rule's parent term S^2 / N (TreeRegression::addImpurityImportance)
  if (P_.split_rule == kRuleBeta || P_.split_rule == kRulePoisson)
    ch.raw = ch.decrease - static_cast<double>(N_) * mu_ * mu_;
  const uint32_t var = vars_[ch.pos];
  const bool fac = ch.na >= kFactorPrefix;
  double sv = 0.0;
  uint32_t sc = kNoValue32;
  if (!fac) {
    const std::vector<double>& hiv = d_.codes->hi[var];
    const std::vector<double>& lov = d_.codes->lo[var];
    sv = rmid(hiv[ch.a], lov[ch.b]);
    sc = static_cast<uint32_t>(
        std::upper_bound(hiv.begin() + ch.a, hiv.begin() + ch.b, sv) - hiv.begin() - 1);
    const uint32_t t = sc + 1;  // straddle rule (binned mode only; SPEC 5)
    if (t < ch.b && lov[t] <= sv) {
      const double L = rmid(hiv[sc], lov[t]);
      const double U = rmid(hiv[t], lov[t + 1]);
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
    mid = with_column(*d_.codes, var, [&](auto col) {
      uint32_t* rw = rows_.data();
      uint32_t* tmp = tmp_.data();
      uint32_t l = item.begin, nr = 0;
      for (uint32_t i = item.begin; i < item.end; ++i) {
        const uint32_t r = rw[i];
        const uint32_t go_left = col[r] <= sc;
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
  out.nodes[node] =
      Node{left, var | (fac_na_right ? kNaRightBit : 0u) | (fac ? kFactorBit : 0u), sv};
  out.split_code[node] = sc;
  if (!fac) {
    fix_node_ = node;
    fix_N_ = N_;
  }
  if (keep_dec_) {
    out.decrease.resize(out.nodes.size(), 0.0);
    out.decrease[node] = ch.raw;
  }
  if (P_.debug) {
    dbg.resize(out.nodes.size(), K_);
    dbg.decrease[node] = ch.raw;
    dbg.decrease_pen[node] = ch.decrease;
    dbg.n_ties[node] = n_tied;
    dbg.w_missing[node] = 0;
  }
  if (P_.split_rule == kRulePoisson) {  // SPEC 30.4: the children's parent mean
    if (rs_->ppar.size() < out.nodes.size()) rs_->ppar.resize(out.nodes.size(), 0.0);
    rs_->ppar[left] = rs_->ppar[left + 1] = mu_;
  }
  stack_.push_back(StackItem{left + 1, mid, item.end, item.depth + 1, right_key(item.key)});
  stack_.push_back(StackItem{left, item.begin, mid, item.depth + 1, left_key(item.key)});
}

}  // namespace frf
