// SPEC 22: ranger's frf() options in the tree builder.  Sampling (22.3: manual inbag,
// case-weighted draws, holdout), the variable draw (22.4: split select weights,
// always-split variables), regularization (22.6) and node statistics (22.7).  Each is
// reached only through its own flag, so the default path never runs this code.
#include "fpcontract.h"  // first: see the header
#include "grow.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace frf {

void TreeBuilder::ropts_init() {
  const size_t n = d_.n, p = d_.p;
  if (P_.case_w != nullptr) {
    eskeys_.reserve(n);
    last_pos_ = 0;
    for (size_t i = 0; i < n; ++i)
      if (P_.case_w[i] > 0) last_pos_ = static_cast<uint32_t>(i);
  }
  if (vsel_) {
    isA_.assign(p, 0);
    for (uint32_t a : P_.always) isA_[a] = 1;
    elig_.clear();
    for (uint32_t j = 0; j < p; ++j)
      if (!isA_[j]) elig_.push_back(j);
    if (P_.ssw != nullptr) {
      vtaken_.assign(p, 0);
      npos_.assign(P_.n_ssw, 0);
      for (uint32_t s = 0; s < P_.n_ssw; ++s) {
        const double* wv = P_.ssw + static_cast<size_t>(s) * p;
        for (size_t j = 0; j < p; ++j) npos_[s] += wv[j] > 0 && !isA_[j];
      }
    }
  }
  if (reg_) regf_.assign(p, 1.0);
  if (P_.wgini) {
    const size_t nb = static_cast<size_t>(d_.codes->max_codes) + 1;
    gwo_.resize(n);
    gW_.assign(K_, 0.0);
    gL_.assign(K_, 0.0);
    gnaW_.assign(K_, 0.0);
    gL2_.assign(K_, 0.0);
    gc_ = P_.class_w.empty() ? std::vector<double>(K_, 1.0) : P_.class_w;
    gbW_.assign(nb * K_, 0.0);
    gqW_.resize((n + 1) * K_);
    cbn_.assign(nb, 0);
    qcode_.resize(n + 1);
    qn_.resize(n + 1);
    if (Nk_.size() != K_) Nk_.assign(K_, 0);
  }
}

// SPEC 22.3: w_ for tree cur_t_ (w_ is zero on entry).
void TreeBuilder::draw_special(uint64_t tk) {
  const uint32_t n = static_cast<uint32_t>(d_.n);
  if (P_.inbag != nullptr) {
    const int* col = P_.inbag + static_cast<size_t>(cur_t_) * n;
    for (uint32_t i = 0; i < n; ++i) w_[i] = static_cast<uint32_t>(col[i]);
    return;
  }
  if (P_.cls_ns != nullptr) {  // SPEC 31.1
    clsw_draw(d_.ycls, n, K_, P_.cls_ns, P_.replace, tk, w_.data(), clsw_off_, clsw_rows_);
    return;
  }
  casew_draw(P_.case_w, P_.case_cum, n, P_.n_sample, P_.replace, last_pos_, tk, w_.data(),
             eskeys_);
}

void casew_draw(const double* cw, const double* cum, uint32_t n, uint32_t n_s, bool replace,
                uint32_t last_pos, uint64_t tk, uint32_t* w,
                std::vector<std::pair<double, uint32_t>>& keys) {
  Stream s(casew_key(tk));
  if (replace) {
    // Inverse CDF on the running sums C_i (row order): the smallest i with C_i > u W.
    const double W = cum[n - 1];
    for (uint32_t k = 0; k < n_s; ++k) {
      const double t = uniform01(s) * W;
      uint32_t i = static_cast<uint32_t>(std::upper_bound(cum, cum + n, t) - cum);
      if (i >= n) i = last_pos;
      ++w[i];
    }
    return;
  }
  // Without replacement: Efraimidis-Spirakis keys log(u) / cw_i, u in (0, 1]; the n_s
  // largest (ties: smaller row first).
  keys.clear();
  for (uint32_t i = 0; i < n; ++i) {
    if (!(cw[i] > 0)) continue;
    const double u = static_cast<double>((s.next() >> 11) + 1) * 0x1.0p-53;
    keys.emplace_back(std::log(u) / cw[i], i);
  }
  const size_t k = std::min<size_t>(n_s, keys.size());
  auto better = [](const std::pair<double, uint32_t>& a, const std::pair<double, uint32_t>& b) {
    return a.first > b.first || (a.first == b.first && a.second < b.second);
  };
  if (k < keys.size()) std::nth_element(keys.begin(), keys.begin() + k, keys.end(), better);
  for (size_t q = 0; q < k; ++q) w[keys[q].second] = 1;
}

// SPEC 22.3: with holdout the OOB rows are exactly those with case weight 0.
void TreeBuilder::holdout_bits(Tree& out) const {
  const size_t n = d_.n;
  out.oob_bits.assign((n + 63) / 64, 0);
  uint64_t* ob = out.oob_bits.data();
  for (size_t i = 0; i < n; ++i)
    if (P_.case_w[i] == 0) ob[i >> 6] |= uint64_t{1} << (i & 63);
}

// SPEC 22.4: the node's variables into vars_: the random draw (Fisher-Yates over the
// eligible variables, or successive sampling by the split select weights), then the
// always-split variables in increasing order.  Returns their number.
uint32_t TreeBuilder::draw_select(Stream& rng) {
  const uint32_t p = static_cast<uint32_t>(d_.p);
  const double* wv = nullptr;
  uint32_t pe = static_cast<uint32_t>(elig_.size());
  if (P_.ssw != nullptr) {
    const uint32_t set = P_.n_ssw > 1 ? cur_t_ : 0;
    wv = P_.ssw + static_cast<size_t>(set) * p;
    pe = npos_[set];
  }
  uint32_t m = P_.mtry;
  if (P_.poisson_mtry) {  // SPEC 15.3: K first
    const uint64_t k = poisson_draw(rng, static_cast<double>(P_.mtry));
    m = static_cast<uint32_t>(std::max<uint64_t>(1, std::min<uint64_t>(k, pe)));
  }
  m = std::min(m, pe);
  if (wv == nullptr) {
    uint32_t* e = elig_.data();
    for (uint32_t k = 0; k < m; ++k) {
      const uint32_t j = k + rng.bounded(pe - k);
      std::swap(e[k], e[j]);
      swaps_[k] = j;
      vars_[k] = e[k];
    }
    for (uint32_t k = m; k-- > 0;) std::swap(e[k], e[swaps_[k]]);
  } else {
    for (uint32_t k = 0; k < m; ++k) {
      double R = 0.0;
      uint32_t last = p;
      for (uint32_t j = 0; j < p; ++j)
        if (wv[j] > 0 && !isA_[j] && !vtaken_[j]) {
          R += wv[j];
          last = j;
        }
      const double t = uniform01(rng) * R;
      double run = 0.0;
      uint32_t pick = last;
      for (uint32_t j = 0; j < p; ++j)
        if (wv[j] > 0 && !isA_[j] && !vtaken_[j]) {
          run += wv[j];
          if (run > t) {
            pick = j;
            break;
          }
        }
      vtaken_[pick] = 1;
      vars_[k] = pick;
    }
    for (uint32_t k = 0; k < m; ++k) vtaken_[vars_[k]] = 0;
  }
  for (uint32_t a : P_.always) vars_[m++] = a;
  return m;
}

// SPEC 22.6: per draw position the factor f^e of a variable not yet used (1 otherwise),
// and the node's parent term.
void TreeBuilder::reg_node(uint32_t mtry, uint32_t depth, double parent) {
  regP_ = parent;
  for (uint32_t pos = 0; pos < mtry; ++pos) {
    const uint32_t j = vars_[pos];
    const double f = P_.reg_f[j];
    if (f == 1.0 || P_.reg_used[j]) {
      regf_[pos] = 1.0;
    } else {
      regf_[pos] = P_.reg_depth ? std::pow(f, static_cast<double>(depth) + 1.0) : f;
    }
  }
}

double TreeBuilder::adjust(uint32_t pos, uint32_t a, uint32_t na, double dec) const {
  if (pen_) dec -= pen_penalty(pos, a, na);  // SPEC 15.2
  if (reg_) dec = reg_apply(pos, dec);       // SPEC 22.6
  return dec;
}

// SPEC 22.7: each estimation row (J2 when honest; otherwise, and for an honest tree that
// did not grow, the in-bag rows) descends the final tree; per node its count, and the
// weighted class sums or (sum w omega y, sum w omega).
void TreeBuilder::node_stats_pass(Tree& out) {
  const size_t G = out.nodes.size();
  const double kNaN = std::numeric_limits<double>::quiet_NaN();
  const uint32_t K = P_.classification ? K_ : 0;
  const size_t width = K ? K : 2;
  std::vector<double> acc(G * width, 0.0);
  out.nsize.assign(G, 0);
  const CodeMatrix& cm = *d_.codes;
  const Node* nodes = out.nodes.data();
  auto visit = [&](uint32_t r) {
    const uint32_t wr = w_[r];
    const double wo = static_cast<double>(wr) * (d_.sw ? d_.sw[r] : 1.0);
    uint32_t k = 0;
    for (;;) {
      out.nsize[k] += wr;
      if (K) {
        acc[static_cast<size_t>(k) * K + static_cast<uint32_t>(d_.ycls[r])] += wo;
      } else {
        acc[2 * static_cast<size_t>(k)] += wo * d_.yreg[r];
        acc[2 * static_cast<size_t>(k) + 1] += wo;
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
  };
  if (P_.honesty && n_est_ > 0) {
    for (uint32_t q = 0; q < n_est_; ++q) visit(est_[q]);
  } else {
    for (uint32_t r = 0; r < d_.n; ++r)
      if (w_[r] > 0) visit(r);
  }
  out.nstat.assign(G, kNaN);
  out.npred.assign(G, kNaN);
  if (P_.probability) out.nprob.assign(G * K, kNaN);
  for (size_t g = 0; g < G; ++g) {
    const double* a = &acc[g * width];
    const bool leaf = nodes[g].left == 0;
    if (!leaf && g < out.decrease.size()) out.nstat[g] = out.decrease[g];
    double om = 0.0;
    if (K) {
      for (uint32_t k = 0; k < K; ++k) om += a[k];
    } else {
      om = a[1];
    }
    if (P_.probability) {
      double* pk = &out.nprob[g * K];
      if (leaf) {
        for (uint32_t k = 0; k < K; ++k) pk[k] = out.lprob[g * K + k];
      } else if (std::fabs(om) > 1e-16) {
        for (uint32_t k = 0; k < K; ++k) pk[k] = a[k] / om;
      }
    }
    if (leaf) {
      out.npred[g] = nodes[g].value;
    } else if (std::fabs(om) > 1e-16) {
      if (K) {
        uint32_t best = 0;
        double bv = -1.0;
        for (uint32_t k = 0; k < K; ++k) {
          const double v = (P_.class_w.empty() ? 1.0 : P_.class_w[k]) * a[k];
          if (v > bv) {
            bv = v;
            best = k;
          }
        }
        out.npred[g] = static_cast<double>(best);
      } else {
        out.npred[g] = a[0] / om;
      }
    }
  }
}

}  // namespace frf

namespace frf {

// SPEC 22.6 / 8: renumber a tree grown breadth first into the canonical order (depth first,
// left subtree first, children allocated as a pair when the parent is reached).  Every
// per-node array that exists at this point follows its node.
void TreeBuilder::renumber_canonical(Tree& out) {
  const size_t G = out.nodes.size();
  if (G <= 3) return;  // root alone, or root + two leaves: already canonical
  std::vector<uint32_t> f2g;  // canonical index -> grown index
  f2g.reserve(G);
  f2g.push_back(0);
  std::vector<Node> nn(1, Node{0, 0, 0.0});
  nn.reserve(G);
  std::vector<uint32_t> st(1, 0);
  while (!st.empty()) {
    const uint32_t f = st.back();
    st.pop_back();
    const Node& g = out.nodes[f2g[f]];
    nn[f] = g;
    if (g.left == 0) continue;
    const uint32_t nf = static_cast<uint32_t>(nn.size());
    nn[f].left = nf;
    f2g.push_back(g.left);
    f2g.push_back(g.left + 1);
    nn.push_back(Node{0, 0, 0.0});
    nn.push_back(Node{0, 0, 0.0});
    st.push_back(nf + 1);
    st.push_back(nf);
  }
  auto perm = [&](auto& v, size_t width) {
    if (v.size() < G * width) return;
    auto old = v;
    for (size_t f = 0; f < G; ++f)
      for (size_t c = 0; c < width; ++c) v[f * width + c] = old[static_cast<size_t>(f2g[f]) * width + c];
  };
  out.nodes.swap(nn);
  perm(out.split_code, 1);
  perm(out.decrease, 1);
  perm(out.lweight, 1);
  if (P_.probability) {
    if (out.lprob.size() < G * K_) out.lprob.resize(G * K_, 0.0);
    perm(out.lprob, K_);
  }
  if (P_.honesty && P_.classification) {
    if (leaf_rng_.size() < G) leaf_rng_.resize(G);
    perm(leaf_rng_, 1);
  }
  if (P_.debug) {
    TreeDebug& d = out.dbg;
    perm(d.depth, 1);
    perm(d.size, 1);
    perm(d.n_rows, 1);
    perm(d.n_ties, 1);
    perm(d.decrease, 1);
    perm(d.decrease_pen, 1);
    perm(d.w_missing, 1);
    perm(d.mtry_len, 1);
    perm(d.mtry_start, 1);
    perm(d.counts, K_);
    perm(d.wsum, 1);
    perm(d.wysum, 1);
    if (!d.et_len.empty()) {
      d.et_len.resize(G, -1);
      d.et_start.resize(G, 0);
      perm(d.et_len, 1);
      perm(d.et_start, 1);
    }
  }
}

}  // namespace frf
