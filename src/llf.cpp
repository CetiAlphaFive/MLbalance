// SPEC 25.2: the local linear prediction over SPEC 19's forest weights (grf 2.6.1's
// LocalLinearPredictionStrategy, predict and compute_variance).  Each test point sums
// over trees, then rows, in increasing order, so the output does not depend on threads.
#include "fpcontract.h"  // first: see the header
#include "llf.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>

namespace frf {

namespace {
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

// SPEC 14.7: grf's ObjectiveBayesDebiaser.
double ll_debias(double vb, double noise, double B) {
  const double e = vb - noise;
  const double s = std::max(vb, noise) * std::sqrt(2.0 / B);
  if (std::fabs(s) <= 1e-10) return 0.0;
  const double q = e / s;
  const double phi = std::exp(-q * q / 2) * 0.398942280401432677939946;
  const double Phi = 0.5 * std::erfc(-q / std::sqrt(2.0));
  return e + s * phi / Phi;
}
}  // namespace

bool ll_predict(const ForestView& F, const LeafSamples& LS, const double* xq, size_t nq,
                bool has_na, bool oob, int threads, PollFn poll, const LLInput& in,
                double* pred, double* var) {
  const uint32_t T = F.T;
  const size_t L = in.lambdas.size();
  const uint32_t q = in.q;
  // SPEC 32.3: the causal design (1, dx, w, dx w) has its effect at index ti = q + 1
  const bool causal = in.w != nullptr;
  const uint32_t d = causal ? 2 * q + 2 : q + 1, ti = causal ? q + 1 : 0;
  const uint32_t skip = causal ? ti : d;
  const size_t n = LS.n_train;
  if (nq == 0) return false;
  // Rows per block, as forest_weights: the leaf cache holds block x T node ids.
  const size_t parts = static_cast<size_t>(std::max(threads, 1)) * 2;
  size_t bs = ((nq + parts - 1) / parts + 63) / 64 * 64;
  bs = std::min<size_t>(std::max<size_t>(bs, 64), 65536);
  bs = std::min<size_t>(bs, std::max<size_t>(64, (size_t{1} << 20) / std::max<uint32_t>(T, 1) / 64 * 64));
  struct Scratch {
    std::vector<uint32_t> leaf, rows, touched, pos, tr;
    std::vector<double> acc, alpha, M0, M, b, x, z, tmp, delta, pr;
  };
  std::atomic<bool> stop{false};
  const size_t avg_nodes = F.total_nodes() / std::max<uint32_t>(T, 1) + 1;
  const double work = leaves_work_ns(nq, T, avg_nodes) * 2.0 + 20.0 * nq * d * d;
  return parallel_items(
      (nq + bs - 1) / bs, threads, stop, poll,
      [&](int) {
        Scratch sc;
        sc.leaf.resize(bs * T);
        sc.rows.resize(bs);
        sc.acc.assign(n, 0.0);
        sc.pos.assign(n, 0);
        sc.M0.resize(static_cast<size_t>(d) * d);
        sc.M.resize(static_cast<size_t>(d) * d);
        sc.b.resize(d);
        sc.x.resize(d);
        sc.z.resize(d);
        sc.tmp.resize(d);
        sc.delta.resize(d);
        sc.tr.resize(d);
        return sc;
      },
      [&](Scratch& sc, uint64_t blk) {
        const size_t r0 = blk * bs, r1 = std::min(nq, r0 + bs), m = r1 - r0;
        uint32_t* lc = sc.leaf.data();
        std::fill(lc, lc + m * T, kNoValue32);
        for (uint32_t t = 0; t < T; ++t) {
          size_t mo = 0;
          for (size_t i = r0; i < r1; ++i)
            if (!oob || LS.is_oob(t, i)) sc.rows[mo++] = static_cast<uint32_t>(i);
          auto row_at = [&sc](size_t k) { return static_cast<size_t>(sc.rows[k]); };
          auto emit = [&](size_t i, uint32_t k) { lc[(i - r0) * T + t] = k; };
          descend_tree(F, t, xq, nq, mo, has_na, row_at, emit);
        }
        double* acc = sc.acc.data();
        for (size_t qq = 0; qq < m; ++qq) {
          const size_t i = r0 + qq;
          const uint32_t* lq = lc + qq * T;
          // SPEC 19.4's weights, with its arithmetic
          uint32_t k = 0;
          sc.touched.clear();
          for (uint32_t t = 0; t < T; ++t) {
            const uint32_t node = lq[t];
            if (node == kNoValue32) continue;
            const LeafSamples::PerTree& pt = LS.tree[t];
            const double S = pt.sum[node];
            if (!(S > 0)) continue;
            ++k;
            for (uint32_t e = pt.start[node]; e < pt.start[node + 1]; ++e) {
              const uint32_t j = pt.row[e];
              if (acc[j] == 0.0) sc.touched.push_back(j);
              acc[j] += static_cast<double>(pt.cnt[e]) / S;
            }
          }
          if (k == 0) {
            for (size_t l = 0; l < L; ++l) pred[i + l * nq] = kNaN;
            if (in.variance) var[i] = kNaN;
            continue;
          }
          std::sort(sc.touched.begin(), sc.touched.end());
          const size_t mm = sc.touched.size();
          sc.alpha.resize(mm);
          for (size_t a = 0; a < mm; ++a) {
            const uint32_t j = sc.touched[a];
            sc.alpha[a] = acc[j] / static_cast<double>(k);
            acc[j] = 0.0;
          }
          // normal equations, summed in increasing j
          double* M0 = sc.M0.data();
          double* b = sc.b.data();
          double* dl = sc.delta.data();
          std::fill(sc.M0.begin(), sc.M0.end(), 0.0);
          std::fill(sc.b.begin(), sc.b.end(), 0.0);
          auto make_delta = [&](uint32_t j) {
            dl[0] = 1.0;
            for (uint32_t c = 0; c < q; ++c)
              dl[c + 1] = in.ctrain[j + static_cast<size_t>(c) * n] - in.ctest[i + static_cast<size_t>(c) * nq];
            if (causal) {
              const double wj = in.w[j];
              dl[ti] = wj;
              for (uint32_t c = 0; c < q; ++c) dl[ti + 1 + c] = dl[c + 1] * wj;
            }
          };
          for (size_t a = 0; a < mm; ++a) {
            const uint32_t j = sc.touched[a];
            const double al = sc.alpha[a];
            make_delta(j);
            for (uint32_t r = 0; r < d; ++r) {
              const double ar = al * dl[r];
              for (uint32_t s = r; s < d; ++s) M0[r * d + s] += ar * dl[s];
              b[r] += ar * in.y[j];
            }
          }
          for (uint32_t r = 0; r < d; ++r)
            for (uint32_t s = 0; s < r; ++s) M0[r * d + s] = M0[s * d + r];
          double* M = sc.M.data();
          double* x = sc.x.data();
          for (size_t l = 0; l < L; ++l) {
            ll_penalize(d, M0, M, in.lambdas[l], in.weight_penalty, skip);
            ldlt_factor(d, M, sc.tr.data(), sc.tmp.data());
            for (uint32_t r = 0; r < d; ++r) x[r] = b[r];
            ldlt_solve(d, M, sc.tr.data(), x);
            pred[i + l * nq] = x[ti];
            if (l == 0 && in.variance) {
              // theta = x (lambda_1); zeta = M^-1 e_ti with the same factorisation
              double* z = sc.z.data();
              std::fill(sc.z.begin(), sc.z.end(), 0.0);
              z[ti] = 1.0;
              ldlt_solve(d, M, sc.tr.data(), z);
              sc.pr.resize(mm);
              for (size_t a = 0; a < mm; ++a) {
                const uint32_t j = sc.touched[a];
                make_delta(j);
                double xz = 0.0, xt = 0.0;
                for (uint32_t r = 0; r < d; ++r) {
                  xz += dl[r] * z[r];
                  xt += dl[r] * x[r];
                }
                sc.pr[a] = xz * (in.y[j] - xt);
                sc.pos[j] = static_cast<uint32_t>(a);
              }
              // grf's little bags over the true CI groups (SPEC 25.2)
              const uint32_t G = in.G;
              double B = 0.0, psi_sq = 0.0, grp_sq = 0.0, avg = 0.0;
              for (uint32_t g = 0; g < T / G; ++g) {
                bool good = true;
                for (uint32_t u = 0; u < G && good; ++u) {
                  const uint32_t t = g * G + u;
                  const uint32_t node = lq[t];
                  if (node == kNoValue32 || !(LS.tree[t].sum[node] > 0)) good = false;
                }
                if (!good) continue;
                B += 1.0;
                double gp = 0.0;
                for (uint32_t u = 0; u < G; ++u) {
                  const uint32_t t = g * G + u;
                  const LeafSamples::PerTree& pt = LS.tree[t];
                  const uint32_t node = lq[t];
                  double ps = 0.0;
                  for (uint32_t e = pt.start[node]; e < pt.start[node + 1]; ++e)
                    ps += static_cast<double>(pt.cnt[e]) * sc.pr[sc.pos[pt.row[e]]];
                  ps /= pt.sum[node];
                  psi_sq += ps * ps;
                  gp += ps;
                }
                gp /= static_cast<double>(G);
                grp_sq += gp * gp;
                avg += gp;
              }
              if (B == 0.0) {
                var[i] = kNaN;
              } else {
                avg /= B;
                const double vb = grp_sq / B - avg * avg;
                const double vt = psi_sq / (B * G) - avg * avg;
                const double noise = (vt - vb) / (static_cast<double>(G) - 1.0);
                var[i] = ll_debias(vb, noise, B);
              }
            }
          }
        }
      },
      work);
}

}  // namespace frf
