// SPEC 19: leaf ids, regenerated per-tree samples and forest weights.  Plain C++ only
// (no R API): everything here runs in worker threads.  The R glue is in leaves.cpp.
//
// Reusable from C++ (the quantile, local-linear and survival forests predict
// through forest_weights): build a ForestView over the R-side forest vectors, a
// SampleSpec plus one TreeOrigin per tree, then build_leaf_samples() and
// forest_weights().
#ifndef FRF_LEAVES_H
#define FRF_LEAVES_H

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

#include "descent.h"
#include "forest.h"
#include "grow.h"
#include "parallel.h"
#include "rng.h"

namespace frf {

// The R-side forest (SPEC 8 / 11.6 / 13 vectors, concatenated over trees).
struct ForestView {
  uint32_t T = 0;
  const int* offsets = nullptr;  // T + 1
  const int* left = nullptr;
  const int* var = nullptr;
  const double* value = nullptr;
  const int* flags = nullptr;      // bit 0 NA right, bit 1 factor split, bit 2 empty leaf
  const uint32_t* fbits = nullptr; // factor bitsets, or nullptr
  const int* fboff = nullptr;      // T + 1
  size_t base(uint32_t t) const { return static_cast<size_t>(offsets[t]); }
  uint32_t n_nodes(uint32_t t) const { return static_cast<uint32_t>(offsets[t + 1] - offsets[t]); }
  bool factor_tree(uint32_t t) const { return fboff != nullptr && fboff[t + 1] > fboff[t]; }
  SoaView tree(uint32_t t) const {
    const size_t b = base(t);
    SoaView v{left + b, var + b, value + b, flags + b};
    if (factor_tree(t)) v.bits = fbits + fboff[t];
    return v;
  }
  // SPEC 13 / 16.3: a leaf without estimation rows (flags bit 2)
  bool empty_leaf(size_t g) const { return (flags[g] & 4) != 0; }
  size_t total_nodes() const { return static_cast<size_t>(offsets[T]); }
};

// Rows row_at(0..m) of x (column-major, leading dimension ld) down tree t; emit(row, local
// node id) once per row, in no particular order.  The variant is picked as predict does:
// bitsets for a tree with a factor split, the NA-aware lanes if x has a missing value.
template <class RowAt, class Emit>
inline void descend_tree(const ForestView& F, uint32_t t, const double* x, size_t ld, size_t m,
                         bool has_na, RowAt row_at, Emit emit) {
  const SoaView tv = F.tree(t);
  if (F.factor_tree(t))
    descend_lockstep<2>(tv, x, ld, m, row_at, emit);
  else if (has_na)
    descend_lockstep<1>(tv, x, ld, m, row_at, emit);
  else
    descend_lockstep(tv, x, ld, m, row_at, emit);
}

// Rough work estimate for parallel_items (ns of one core); outputs never depend on it.
inline double leaves_work_ns(size_t rows, uint32_t trees, size_t nodes_per_tree) {
  return 1.5 * static_cast<double>(rows) * trees *
         std::log2(static_cast<double>(nodes_per_tree) + 2.0);
}

// SPEC 19.3: how the fit drew its per-tree samples.
struct SampleSpec {
  uint32_t n = 0;              // training rows
  bool grf = false;            // CausalSampler path (causal; regression with clusters or G > 1)
  bool replace = true;         // bootstrap path only
  uint32_t n_sample = 0;       // draws (bootstrap path) or units per tree (grf path)
  bool honesty = false;
  double honesty_fraction = 0.5;
  uint32_t G = 1;              // CI group size (grf path)
  const ClusterInfo* cl = nullptr;
  // SPEC 22.3 (bootstrap path): case weights (and their running sums), holdout, and the
  // manual in-bag counts (n x n_inbag column-major, by the tree's index in its fit)
  const double* case_w = nullptr;
  std::vector<double> case_cum;
  uint32_t last_pos = 0;
  bool holdout = false;
  const int* inbag = nullptr;
  uint32_t n_inbag = 0;
  // SPEC 31.1: class-wise draw: 0-based class of every row (n) and the K draw sizes
  const int* cls = nullptr;
  std::vector<uint32_t> cls_ns;
};

// A tree's source: the seed of the fit that grew it and its index there.
struct TreeOrigin {
  uint64_t seed64 = 0;
  uint32_t index = 0;
};

// Regenerates one tree's sample at a time (scratch per worker).  Mirrors
// TreeBuilder::bootstrap / honest_split (grow.cpp) and TreeBuilder::sample_grf
// (grfsample.cpp); tests compare it with the .debug export on every path.
class SampleRegen {
 public:
  explicit SampleRegen(const SampleSpec& s);
  void draw(const TreeOrigin& o);
  // After draw(): w_i (0 = not drawn), the estimation rows (increasing), and the
  // out-of-bag test (w_i = 0, or with clusters: the row's cluster was not drawn).
  const std::vector<uint32_t>& weight() const { return w_; }
  const std::vector<uint32_t>& est() const { return est_; }
  bool oob(size_t i) const {
    if (!s_.grf) return s_.holdout ? s_.case_w[i] == 0 : w_[i] == 0;  // SPEC 22.3
    return udrawn_[s_.cl ? s_.cl->of[i] : i] == 0;
  }

 private:
  void honest_units(uint64_t tk, uint32_t k);
  SampleSpec s_;
  std::vector<uint32_t> w_, est_, rows_, perm_, u_, u2_, drawn_units_;
  std::vector<uint8_t> mark_, udrawn_;
  std::vector<std::pair<double, uint32_t>> keys_;  // SPEC 22.3 scratch
  std::vector<uint32_t> coff_, crows_;            // SPEC 31.1 scratch
  std::unique_ptr<CausalSampler> cs_;
  uint64_t cs_seed_ = 0;
  uint32_t j1_ = 0, j2_ = 0;
};

// Out-of-bag bits of every tree: T x words(n) 64-bit words, bit set = out of bag.
// Returns true when interrupted.
bool regen_oob_words(const SampleSpec& s, const std::vector<TreeOrigin>& orig, int threads,
                     PollFn poll, std::vector<uint64_t>& words);

// Per tree, the estimation rows grouped by leaf (grf's leaf samples): for local node k,
// entries [start[k], start[k + 1]) of row / cnt (rows increasing; cnt = w_j), and
// sum[k] = their total weight.
struct LeafSamples {
  size_t n_train = 0;
  struct PerTree {
    std::vector<uint32_t> start, row, cnt;
    std::vector<double> sum;
  };
  std::vector<PerTree> tree;
  size_t words = 0;             // 64-bit words per tree in oob
  std::vector<uint64_t> oob;    // T x words, bit set = out of bag (if requested)
  bool is_oob(uint32_t t, size_t i) const {
    return ((oob[static_cast<size_t>(t) * words + (i >> 6)] >> (i & 63)) & 1u) != 0;
  }
};

// Builds LeafSamples from the regenerated samples and the training predictors xtrain
// (n x p, column-major, as the fit read them).  Returns 0, 1 (interrupted) or 2 (SPEC
// 19.3's check failed: a leaf's rows disagree with its empty flag).
int build_leaf_samples(const ForestView& F, const SampleSpec& s,
                       const std::vector<TreeOrigin>& orig, const double* xtrain,
                       bool train_na, bool want_oob, int threads, PollFn poll,
                       LeafSamples& out);

// SPEC 19.4: forest weights of the nq rows of xq (column-major, leading dimension nq).
// With oob, xq must be the training predictors and tree t is used for row i only when i
// is out of bag in t (needs LeafSamples::oob).  visit(row, cols, alpha, m) is called
// once per row from worker threads, in no particular row order, with the m columns
// increasing; alpha = (1/k) sum over valid trees of w_j / S, summed in tree order.
// Returns true when interrupted.
template <class Visit>
bool forest_weights(const ForestView& F, const LeafSamples& LS, const double* xq, size_t nq,
                    bool has_na, bool oob, int threads, PollFn poll, Visit&& visit) {
  const uint32_t T = F.T;
  if (nq == 0 || T == 0) return false;
  // Rows per block: the leaf cache holds block x T node ids (at most ~4 MB).
  const size_t parts = static_cast<size_t>(std::max(threads, 1)) * 2;
  size_t bs = ((nq + parts - 1) / parts + 63) / 64 * 64;
  bs = std::min<size_t>(std::max<size_t>(bs, 64), 65536);
  bs = std::min<size_t>(bs, std::max<size_t>(64, (size_t{1} << 20) / std::max<uint32_t>(T, 1) / 64 * 64));
  struct Scratch {
    std::vector<uint32_t> leaf, rows, touched, cols;
    std::vector<double> acc, alpha;
  };
  std::atomic<bool> stop{false};
  const size_t avg_nodes = F.total_nodes() / T + 1;
  return parallel_items(
      (nq + bs - 1) / bs, threads, stop, poll,
      [&](int) {
        Scratch sc;
        sc.leaf.resize(bs * T);
        sc.rows.resize(bs);
        sc.acc.assign(LS.n_train, 0.0);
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
          auto row_at = [&sc](size_t q) { return static_cast<size_t>(sc.rows[q]); };
          auto emit = [&](size_t i, uint32_t k) { lc[(i - r0) * T + t] = k; };
          descend_tree(F, t, xq, nq, mo, has_na, row_at, emit);
        }
        double* acc = sc.acc.data();
        for (size_t q = 0; q < m; ++q) {
          const uint32_t* lq = lc + q * T;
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
          std::sort(sc.touched.begin(), sc.touched.end());
          const size_t mm = sc.touched.size();
          sc.alpha.resize(mm);
          for (size_t a = 0; a < mm; ++a) {
            const uint32_t j = sc.touched[a];
            sc.alpha[a] = acc[j] / static_cast<double>(k);
            acc[j] = 0.0;
          }
          visit(r0 + q, sc.touched.data(), sc.alpha.data(), mm);
        }
      },
      leaves_work_ns(nq, T, avg_nodes) * 2.0);
}

}  // namespace frf

#endif
