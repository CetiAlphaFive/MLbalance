// Growing one tree (SPEC sections 3-6).  A TreeBuilder owns all scratch memory for
// one worker; it is reused across the trees that worker grows.  Output depends only
// on (data, params, tree index), never on which builder grows the tree.
#ifndef FRF_GROW_H
#define FRF_GROW_H

#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

#include "forest.h"
#include "rng.h"

// Cold paths kept out of the numeric search's inlined code.
#if defined(__GNUC__)
#define FRF_NOINLINE __attribute__((noinline))
#else
#define FRF_NOINLINE
#endif

namespace frf {

// SPEC 14.3 / 16.2: grf-style per-tree samples (without replacement; CI groups of G
// adjacent trees share a half-sample).  The draw is over units: the rows, or with
// clusters the cluster indices 0..C-1, whose rows are then drawn by expand().
// Deterministic in (seed, t); one sampler per worker.
class CausalSampler {
 public:
  CausalSampler(uint64_t seed64, uint32_t n, uint32_t n_s, uint32_t G,
                const ClusterInfo* cl = nullptr);
  // Tree t's units, increasing, into u (n or C entries); returns their number.
  uint32_t units(uint32_t t, uint32_t* u);
  // Rows of units u[0, k) (clusters: at most spc drawn per cluster on its own stream),
  // increasing, into rows; returns their number.  Without clusters a copy.
  uint32_t expand(uint32_t t, const uint32_t* u, uint32_t k, uint32_t* rows);
  // Tree t's rows (units() then expand()), increasing; returns their number.
  uint32_t sample(uint32_t t, uint32_t* rows);
  // The half-sample (units) of the group last drawn (G > 1), increasing.
  const std::vector<uint32_t>& half() const { return half_; }
  uint32_t n_units() const { return nu_; }

 private:
  void draw_half(uint64_t g);
  uint64_t seed64_;
  uint32_t nu_, n_s_, G_;  // nu_: rows, or clusters
  const ClusterInfo* cl_;
  uint64_t cached_g_ = ~uint64_t{0};
  std::vector<uint32_t> perm_, half_, ubuf_, cbuf_;
  std::vector<uint8_t> mark_, rmark_;
};

// a * b rounded to double, never fused into a following add (SPEC 14.5 / 14.6: m_ww - m_w^2
// is exactly 0 for one estimation row).
double causal_rmul(double a, double b);

// SPEC 16.4: causal leaf_stats per node (m_y, m_w, m_yw, m_ww, m_1).
constexpr size_t kCausalLS = 5;
// SPEC 23.2: instrumental leaf_stats per node (m_y, m_w, m_z, m_yz, m_wz, m_zz, m_1).
constexpr size_t kIvLS = 7;
// SPEC 27.5: causal survival leaf_stats per node (m_num, m_den, m_1).
constexpr size_t kCsLS = 3;
struct MultiScratch;  // SPEC 23.3 (multi.h)
struct SurvScratch;   // SPEC 26 (surv.h)
struct RuleScratch;   // SPEC 30 (rules.cpp)
// SPEC 30 rule codes (Params::split_rule)
enum : int { kRuleMaxstat = 1, kRuleBeta = 2, kRuleHellinger = 3, kRulePoisson = 4 };

// Counting-vs-sorting crossover of the split search.  Both paths give bitwise-identical
// results; the rule only picks the cheaper one.  For a variable with nc codes in the
// column, in a node of m distinct rows:
//   narrow (count straight from the column, bins by absolute code) iff
//       (nc <= kCountingSmallRange && nc <= small_per_row * m && m < small_max_rows)
//       || nc * w <= wide_per_row * m;
//   otherwise gather the sort keys; with the node's code range r, count iff
//       (r <= kCountingSmallRange && r <= small_per_row * m) || r * w <= wide_per_row * m,
//   and sort otherwise.
// w is 1 for regression and K for classification: the counting sweep updates every class
// of every occupied code (fixed-K, branch-free), the sorted scan one class per row, so
// counting pays only when codes are few per row, the more so the larger K.  The rules
// per task are in CrossoverRule::make (grow.cpp).
// TUNED on arm64 (X925) from tools/dev/xoracle.R, which times every path of every
// variable search (28 shapes, n = 100 .. 100k, K = 0 .. 30); re-check on x86.
// kCountingSmallRange is also a cache-footprint bound (bins of 4096 codes = 64 KB for
// regression) and the bound of the bitmap summary.
constexpr uint32_t kCountingSmallRange = 4096;
static_assert(kCountingSmallRange <= 64 * 64, "bitmap summary: at most 64 words");
struct CrossoverRule {
  uint64_t w;                  // per-code weight: 1, or K (classification)
  uint64_t nar_small_per_row;  // narrow, nc <= kCountingSmallRange: nc <= this * m ...
  uint32_t nar_small_max_rows; // ... and m < this
  uint64_t nar_wide_per_row;   // narrow: nc * w <= this * m
  uint64_t cnt_small_per_row;  // keys path, r <= kCountingSmallRange: r <= this * m
  uint64_t cnt_wide_per_row;   // keys path: r * w <= this * m
  static CrossoverRule make(bool classification, uint32_t K);
  bool narrow(uint64_t nc, uint32_t m) const {
    return (nc <= kCountingSmallRange && nc <= nar_small_per_row * m && m < nar_small_max_rows) ||
           nc * w <= nar_wide_per_row * m;
  }
  bool counting(uint32_t range, uint32_t m) const {
    return (range <= kCountingSmallRange && range <= cnt_small_per_row * m) ||
           range * w <= cnt_wide_per_row * m;
  }
};
// Up to this many codes the counting sweep checks every bin instead of keeping an
// occupancy bitmap (the bitmap's read-modify-write chains when few codes are hit often).
constexpr uint32_t kLinearSweepMaxRange = 256;
// ... and only when the range is at most kLinearSweepRangePerRow times the node's rows:
// a sparse small range takes the bitmap.  TUNED on arm64 (X925): range <= m/4 .. m are
// level, 2m is slower (reg_mixed +2%, tiny +3%); re-check on x86.
constexpr uint32_t kLinearSweepRangePerRow = 1;

// Sorting path: a branch-free rank sort (m^2 compares; replaced insertion sort, whose
// mispredicts cost more) up to kInsertionSortMax rows; below kRadixSortMin rows
// a one-pass bucket sort with an insertion finish (std::sort if a bucket is crowded);
// LSD radix sort (8-bit digits over the code bits only) from kRadixSortMin rows.
// (Measured on arm64; the bucket sort beat std::sort by ~4% geomean.)
// TUNED on arm64 (X925): the rank sort beat insertion sort by 2-8% on regression up to
// 16 rows; extending it to 32 rows was level.  Re-check on x86.
constexpr uint32_t kInsertionSortMax = 16;
constexpr uint32_t kRadixSortMin = 64;
// The radix sort takes one pass over a 9-11-bit range only when 2^bits <= this many bins
// per key; otherwise two passes of about bits / 2 bits (e.g. 64 + 32 bins for a 2000-code
// range at 100 rows, instead of 2048).  TUNED on arm64 (X925); re-check on x86.
constexpr uint32_t kRadixBinsPerKey = 4;
// Bucket sort (one pass into ~m buckets + insertion finish) for m > kInsertionSortMax;
// falls back to std::sort / radix when a bucket holds more than this many keys.
constexpr uint32_t kBucketMaxLoad = 16;

// SPEC 22.3: the case-weighted draw of tree key tk into w (zero on entry, n entries): n_s
// draws by inverse CDF on the running sums cum (replace), or the n_s largest
// Efraimidis-Spirakis keys (no replacement).  keys is scratch.  Shared by TreeBuilder and
// SPEC 19's sample regeneration.
void casew_draw(const double* cw, const double* cum, uint32_t n, uint32_t n_s, bool replace,
                uint32_t last_pos, uint64_t tk, uint32_t* w,
                std::vector<std::pair<double, uint32_t>>& keys);

// SPEC 31.1: the class-wise draw of tree key tk into w (zero on entry, n entries): for each
// class k in level order, ns[k] draws among its rows (increasing row order), with
// replacement or by a partial Fisher-Yates, on the bootstrap stream.  off (K + 1) and rows
// (n) are scratch.  Shared by TreeBuilder and SPEC 19's sample regeneration.
void clsw_draw(const int* ycls, uint32_t n, uint32_t K, const uint32_t* ns, bool replace,
               uint64_t tk, uint32_t* w, std::vector<uint32_t>& off,
               std::vector<uint32_t>& rows);

class TreeBuilder {
 public:
  TreeBuilder(const TrainData& data, const Params& params);
  void grow(uint32_t t, Tree& out);
  // SPEC 14: one causal tree (P.causal; causal.cpp).
  void grow_causal(uint32_t t, Tree& out);
  // SPEC 23.3 / 23.4: one multi-causal or multi-output regression tree (P.multi; multi.cpp).
  void grow_multi(uint32_t t, Tree& out);
  // SPEC 26: one survival tree (P.surv; surv.cpp).
  void grow_surv(uint32_t t, Tree& out);

 private:
  struct StackItem {
    uint32_t node, begin, end, depth;
    uint64_t key;
  };
  // NA handling of a candidate (SPEC 11.3).
  enum : uint32_t {
    kNaDefault = 0,  // no in-bag missing value of the variable in the node: default direction
    kNaLeft = 1,     // threshold (a, b), missing rows LEFT
    kNaRight = 2,    // threshold (a, b), missing rows RIGHT
    kNaOnly = 3,     // every non-missing row LEFT, every missing row RIGHT
    kFactorPrefix = 4,  // factor (SPEC 11.4), ordered search: a = r, the first r categories
                        // of fac_order_[pos] go LEFT
    kFactorMask = 5,    // factor, exhaustive search: a = mask over fac_order_[pos] (by index)
    kEtFactor = 6       // SPEC 17 factor partition: a = offset of its bits in et_fbits_
  };
  struct Candidate {
    uint32_t pos;  // position of the variable in the node's mtry draw
    uint32_t a, b; // consecutive codes present in the node: left iff code <= a
    uint32_t na;   // kNaDefault .. kNaOnly
    double decrease;  // the criterion (SPEC 15.2: penalised when imbalance.penalty > 0)
    double raw;       // SPEC 15.2: the unpenalised decrease (= decrease when lambda = 0)
  };

  void bootstrap(uint64_t tk, Tree& out);
  // SPEC 22 (ropts.cpp).  22.3: w_ from the manual inbag or the case-weighted draw;
  // 22.4: the node's variables (random draw, then the always-split ones), returns their
  // number; 22.6: the node's regularization factors per draw position; the criterion
  // transform (penalty, regularization) of a candidate; 22.7: the node statistics.
  void ropts_init();
  void draw_special(uint64_t tk);
  void holdout_bits(Tree& out) const;
  uint32_t draw_select(Stream& rng);
  void reg_node(uint32_t mtry, uint32_t depth, double parent);
  FRF_NOINLINE double adjust(uint32_t pos, uint32_t a, uint32_t na, double dec) const;
  double reg_apply(uint32_t pos, double dec) const {
    const double f = regf_[pos];
    return f != 1.0 ? f * (dec + regP_) - regP_ : dec;
  }
  void reg_mark(uint32_t var) const {
    if (reg_) P_.reg_used[var] = 1;
  }
  void node_stats_pass(Tree& out);
  // SPEC 22.6: breadth-first growth (ranger's order) and the renumbering to SPEC 8's
  // canonical order afterwards.
  template <class Fn>
  void grow_bfs(Tree& out, Fn&& process_fn);
  void renumber_canonical(Tree& out);
  // SPEC 14.3 / 16.2: the tree's sample from the CausalSampler (causal forests, and
  // regression with clusters or G > 1), with the OOB bits (regression), the honest split
  // over units (rows_[0, s) J1, est_ J2) and w_; returns the rows to grow on.
  uint32_t sample_grf(uint32_t t, uint64_t tk, Tree& out);
  // SPEC 13: split the distinct in-bag rows into J1 (rows_[0, s), ascending) and J2
  // (est_, ascending); returns s.
  uint32_t honest_split(uint64_t tk, uint32_t d, Tree& out);
  // SPEC 13: leaf values from J2, empty leaves, pruning and canonical renumbering.
  void honest_estimate(Tree& out);
  void process(const StackItem& item, Tree& out);
  void make_leaf(uint32_t node, Stream& rng, Tree& out);
  // SPEC 20.1: class-specific min.node.size: some class k has N_k < min_node_class[k]
  bool class_too_small() const {
    for (uint32_t k = 0; k < K_; ++k)
      if (Nk_[k] < P_.min_node_class[k]) return true;
    return false;
  }
  // SPEC 31.2: class-wise min.bucket: some class k has N_k < 2 b_k (no admissible split)
  bool bucket_blocked() const {
    for (uint32_t k = 0; k < K_; ++k)
      if (Nk_[k] < 2 * P_.min_bucket_class[k]) return true;
    return false;
  }
  void gather_payload(uint32_t begin, uint32_t end);
  void consider(uint32_t pos, uint32_t a, uint32_t b, double dec, uint32_t na = kNaDefault);
  // SPEC 15.2 (imbalance.penalty > 0 only): child sizes of the variable being searched,
  // for the penalty in consider(); built before and cleared after each variable.
  FRF_NOINLINE void pen_table(uint32_t var, uint32_t begin, uint32_t end);
  FRF_NOINLINE void pen_clear(uint32_t var);
  FRF_NOINLINE double pen_penalty(uint32_t pos, uint32_t a, uint32_t na) const;
  // SPEC 15.3: the node's number of variables (the first draw on its stream when
  // poisson.mtry), at most p.
  uint32_t node_mtry(Stream& rng) const;

  template <class C>
  void gather_codes32(const C* col, uint32_t begin, uint32_t m, uint32_t& mn, uint32_t& mx);
  template <class C, bool kPacked>
  void gather_codes(const C* col, uint32_t begin, uint32_t m, uint32_t& mn, uint32_t& mx,
                    uint32_t hdb);
  void search_var(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end);
  // Columns with missing values (SPEC 11.3): gather the non-missing rows' keys, set the
  // missing rows apart, then the MIA candidates.
  void search_var_na(uint32_t pos, uint32_t var, uint32_t begin, uint32_t m);
  template <class C, bool kPacked>
  uint32_t gather_codes_na(const C* col, uint32_t begin, uint32_t m, uint32_t na, uint32_t& mn,
                           uint32_t& mx, uint32_t& n_na);
  void na_stats(uint32_t n_na);
  void consider_na_left_cls(uint32_t pos, uint32_t a, uint32_t b, const uint64_t* L, uint32_t K,
                            uint64_t NL, uint64_t sumL2, uint64_t sumR2, double parent);
  void consider_na_left_reg(uint32_t pos, uint32_t a, uint32_t b, uint64_t NL, double SL);
  void consider_na_only(uint32_t pos, uint32_t nc);
  void search_pair(uint32_t pos, bool narrow, uint32_t mn, uint32_t mx);
  // Factor columns (SPEC 11.4): per-category totals in one pass, then the ordered search
  // (regression, K = 2, and K >= 3 with q > 12 after the PCA ordering) or the exhaustive one.
  FRF_NOINLINE void search_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t m);
  void factor_ordered(uint32_t pos, const uint32_t* ord, uint32_t q);
  template <uint32_t KT>
  void factor_exhaustive(uint32_t pos, uint32_t q);
  void factor_exhaustive_mitm(uint32_t pos, uint32_t q);
  void factor_pca_scores(uint32_t q);
  // The chosen factor split: partition by category side, bitset (absent levels to the
  // larger child), NA direction.  Returns the partition point.
  FRF_NOINLINE uint32_t split_factor(const Candidate& ch, uint32_t var, uint32_t begin, uint32_t end,
                        Tree& out, bool& na_right, double& value);
  void relayout_bits(Tree& out);
  // kNA (narrow paths): the column has missing values; their code cur_na_ (= n_codes)
  // gets its own bin, and when the node has missing rows the sweep gives the MIA
  // candidates (SPEC 11.3).
  template <class C, int kMode, bool kNA = false>
  void search_narrow(const C* col, uint32_t pos, uint32_t begin, uint32_t m);
  template <class C, int kMode, uint32_t KT, bool kNA>
  void narrow_cls(const C* col, uint32_t pos, uint32_t begin, uint32_t m);
  template <class C, uint32_t KT, bool kNA>
  void narrow_dense_cls(const C* col, uint32_t pos, uint32_t begin, uint32_t m);
  template <class C, int kMode, bool kNA>
  void narrow_reg(const C* col, uint32_t pos, uint32_t begin, uint32_t m);
  void na_bin_cls(uint32_t* cc);
  template <int kMode>
  void count_keys(uint32_t pos, uint32_t m, uint32_t mn, uint32_t range);
  template <int kMode, uint32_t KT>
  void count_keys_cls(uint32_t pos, uint32_t m, uint32_t mn, uint32_t range);
  template <int kMode, uint32_t KT, bool kNA = false>
  void sweep_cls(uint32_t pos, uint32_t base, uint32_t lo, uint32_t hi, uint64_t summ);
  template <int kMode, bool kNA = false>
  void sweep_reg(uint32_t pos, uint32_t base, uint32_t lo, uint32_t hi, uint64_t summ);
  // kNA: the node has missing rows of this variable, set apart (na_stats): each threshold
  // gives an NA-left then an NA-right candidate (SPEC 11.3).
  template <bool kNA = false>
  void scan_sorted(uint32_t pos, uint32_t m, uint32_t mn, uint32_t range, uint32_t hdb);
  template <uint32_t KT, bool kPacked, bool kNA>
  void scan_sorted_cls(uint32_t pos, const uint64_t* keys, uint32_t m);
  template <bool kNA>
  void scan_sorted_reg(uint32_t pos, const uint64_t* keys, uint32_t m);
  uint64_t* bucket_sort(uint64_t* keys, uint32_t m, uint32_t mn, uint32_t range);
  uint64_t* radix_sort(uint64_t* keys, uint32_t m, uint32_t mn, uint32_t range);
  uint64_t* radix_sort_fused(uint64_t* keys, uint32_t m, uint32_t mn, uint32_t mx, uint32_t hdb);
#ifdef FRF_XORACLE
  void xoracle(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end);
  std::vector<Candidate> xo_c0_, xo_c1_;
#endif
  template <class C>
  uint32_t partition(const C* col, uint32_t split_code, uint32_t begin, uint32_t end);
  template <class C>
  uint32_t partition_na_left(const C* col, uint32_t split_code, uint32_t na, uint32_t begin,
                             uint32_t end);

  // SPEC 17 (extra.cpp): extremely randomized trees.  et_search replaces the node's
  // search loop; numeric candidates are (a = split code, b = index into et_v_, na =
  // kNaDefault / kNaLeft / kNaRight), factor ones kEtFactor.  et_resolve turns the chosen
  // one into a section-5 / 11.4 candidate (factor: kFactorPrefix over a rewritten
  // fac_order_[pos]) with its split value.
  void et_search(uint32_t mtry, uint32_t begin, uint32_t end, Stream& rng, uint32_t node,
                 Tree& out);
  void et_numeric(uint32_t pos, uint32_t var, uint32_t begin, uint32_t m, Stream& rng,
                  TreeDebug* dbg);
  void et_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t m, Stream& rng,
                 TreeDebug* dbg);
  double et_consider(uint32_t pos, uint32_t a, uint32_t b, uint32_t na, double raw, uint64_t NL,
                     uint64_t NR);
  void et_resolve(Candidate& ch, double& sv);
  void et_init();

  // SPEC 14 (causal.cpp): growth on (Y - Y.hat, z = W - W.hat) with grf's relabelling and
  // instrumental splitting rule; a generic search over per-code (n, small-z count, sum rho,
  // sum z, sum z^2).
  void process_causal(const StackItem& item, Tree& out);
  struct CausalRelabel {
    double W, sz, sz2, ybar, zbar, num, den, size_node;
    bool rule3;
    double wbar = 0.0, rbar = 0.0;  // SPEC 23.2: treatment and regularised-instrument means
  };
  CausalRelabel causal_relabel(const uint32_t* rows, uint32_t m) const;
  // SPEC 23.2 (causal.cpp): the instrumental relabelling and leaf statistics.
  CausalRelabel iv_relabel(const uint32_t* rows, uint32_t m) const;
  void iv_set_leaf(uint32_t node, double m, const double* sums, Tree& out);
  // One estimation row's / a leaf's statistics, by forest type (causal, instrumental,
  // multi): lsw_ sums per leaf.
  void stat_accum(uint32_t r, double* s) const;
  void stat_set_leaf(uint32_t node, double m, const double* sums, Tree& out);
  size_t lsw_ = kCausalLS;
  // SPEC 23.3 / 23.4 (multi.cpp): the vector path.
  void multi_init();
  void process_multi(const StackItem& item, Tree& out);
  bool multi_relabel(const uint32_t* rows, uint32_t m);
  void multi_leaf(uint32_t node, uint32_t begin, uint32_t end, Tree& out);
  void multi_accum(uint32_t r, double* s) const;
  void multi_set_leaf(uint32_t node, double m, const double* sums, Tree& out);
  void multi_search_var(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end);
  void multi_search_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end);
  void multi_eval(uint32_t pos, uint32_t a, uint32_t b, uint32_t na, const double* L);
  std::shared_ptr<MultiScratch> ms_;
  // SPEC 26 (surv.cpp): survival trees.
  bool surv_node(const uint32_t* rows, uint32_t m);
  void surv_eval(uint32_t pos, uint32_t a, uint32_t b, uint32_t na, const uint64_t* cL,
                 const uint64_t* dL);
  void surv_search_var(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end);
  void surv_search_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end);
  void surv_search_c(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end);
  void surv_et_var(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end, Stream& rng);
  void surv_et_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end, Stream& rng);
  void process_surv(const StackItem& item, Tree& out);
  void surv_leaves(Tree& out, uint32_t j1_rows);
  std::shared_ptr<SurvScratch> sv_;
  // SPEC 30 (rules.cpp): ranger's maxstat / beta / hellinger / poisson split rules.
  void process_rule(const StackItem& item, Tree& out);
  void rule_group(uint32_t var, uint32_t begin, uint32_t end);
  void rule_search_var(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end);
  void rule_search_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end);
  void maxstat_search(uint32_t mtry, uint32_t begin, uint32_t end, bool surv);
  void rule_leaf(uint32_t node, Stream& rng, Tree& out);
  std::shared_ptr<RuleScratch> rs_;
  void causal_leaf(uint32_t node, uint32_t begin, uint32_t end, Tree& out);
  void causal_search_var(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end);
  void causal_search_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end);
  void causal_eval(uint32_t pos, uint32_t a, uint32_t b, uint32_t na, uint32_t nL, uint32_t cL,
                   uint32_t pL, double WL, double SL, double ZL, double Z2L);
  void causal_set_leaf(uint32_t node, double m, const double* sums, Tree& out);
  // SPEC 27 (csurv.cpp): causal survival relabelling, leaves and the stabilised search
  // (the causal one plus per-code failure counts).
  CausalRelabel cs_relabel(const uint32_t* rows, uint32_t m) const;
  void cs_set_leaf(uint32_t node, double m, const double* sums, Tree& out);
  void cs_search_var(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end);
  void cs_search_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end);
  void cs_eval(uint32_t pos, uint32_t a, uint32_t b, uint32_t na, uint32_t nL, uint32_t cL,
               uint32_t pL, uint32_t fL, double WL, double SL, double ZL, double Z2L);

  // SPEC 16.3 (wreg.cpp): weighted regression growth, a generic search over per-code
  // (count, positive-weight rows, sum w omega (y - mu), sum w omega).
  void process_wreg(const StackItem& item, Tree& out);
  void wreg_leaf(uint32_t node, uint32_t begin, uint32_t end, Tree& out);
  void wreg_set_leaf(uint32_t node, double m, double om, double sy, Tree& out);
  void wreg_search_var(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end);
  void wreg_search_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end);
  void wreg_eval(uint32_t pos, uint32_t a, uint32_t b, uint32_t na, uint64_t NL, uint32_t pL,
                 double WL, double SL);
  void consider_raw(uint32_t pos, uint32_t a, uint32_t b, double dec, double raw, uint32_t na);

  // SPEC 22.5 (wcls.cpp): weighted Gini growth, a generic search over per-code (count,
  // K weighted class sums).
  void process_wcls(const StackItem& item, Tree& out);
  void wcls_payload(uint32_t begin, uint32_t end);
  void wcls_leaf(uint32_t node, Stream& rng, Tree& out);
  void wcls_set_leaf(uint32_t node, double m, const double* W, Stream* rng, Tree& out);
  void wcls_search_var(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end);
  void wcls_search_factor(uint32_t pos, uint32_t var, uint32_t begin, uint32_t end);
  void wcls_eval(uint32_t pos, uint32_t a, uint32_t b, uint32_t na, uint64_t NL, const double* WL);

  const TrainData& d_;
  const Params& P_;
  uint32_t K_;
  // SPEC 22 flags (constant per builder)
  bool vsel_ = false;              // 22.4: draw_select
  bool reg_ = false;               // 22.6
  bool adj_ = false;               // consider() transforms the decrease (pen_ or reg_)
  bool keep_dec_ = false;          // out.decrease kept (impurity importance or node.stats)
  uint32_t cur_t_ = 0;             // the tree being grown
  std::vector<double> regf_;       // 22.6: per draw position, f^e or 1 (used / f = 1)
  double regP_ = 0.0;              // the node's parent term
  std::vector<uint32_t> elig_;     // 22.4: the eligible variables (not always-split), increasing
  std::vector<uint8_t> isA_, vtaken_;  // per variable: always-split; drawn (weighted draw)
  std::vector<uint32_t> npos_;     // per split-select vector: eligible positive weights
  std::vector<std::pair<double, uint32_t>> eskeys_;  // 22.3: Efraimidis-Spirakis keys
  uint32_t last_pos_ = 0;          // 22.3: the last row with a positive case weight
  std::vector<uint32_t> clsw_off_, clsw_rows_;  // 31.1: clsw_draw scratch
  // 22.5 per-node scratch
  std::vector<double> gwo_;        // per local row: w omega
  std::vector<double> gW_;         // node's weighted class sums (K)
  std::vector<double> gbW_;        // per code x class (bins, zero between calls)
  std::vector<double> gqW_;        // per present code x class
  std::vector<double> gL_;         // left sums (K)
  std::vector<double> gnaW_;       // missing rows' sums (K)
  std::vector<double> gL2_;        // scratch sums (K)
  std::vector<double> gc_;         // class weights (K; 1 without)
  double gP_ = 0.0;                // the node's parent term sum_k c_k W_k^2 / N
  CrossoverRule xo_;         // counting-vs-sorting rule for this task
  const uint8_t* has_na_;    // per column: has missing values (d_.codes->has_na)
  std::vector<uint8_t> colkind_;  // per column: bit 0 missing values, bit 1 factor

  // Per-tree scratch.
  std::vector<uint32_t> w_;        // in-bag weight per row (n)
  std::vector<uint32_t> rows_;     // in-bag rows, partitioned so nodes are contiguous
  std::vector<uint32_t> tmp_;      // partition buffer / sampling permutation (n)
  std::vector<StackItem> stack_;
  // SPEC 13 (honesty only).
  std::vector<uint32_t> est_;      // J2 rows, ascending
  uint32_t n_est_ = 0;             // |J2|
  std::vector<uint8_t> hmark_;     // per row: in J1 (zero between trees)
  std::vector<Stream> leaf_rng_;   // classification: each grown leaf's stream at make_leaf

  // Per-node scratch.
  std::vector<uint32_t> pw_;       // weights of the node's rows, in row order
  std::vector<uint32_t> pcls_;     // classes (classification)
  std::vector<uint32_t> ppk_;      // packed w << 8 | class (classification)
  bool packed_ = false;            // ppk_ is usable (K <= 256, w < 2^24)
  std::vector<double> pwy_;        // w * (y - mu) (regression)
  std::vector<uint64_t> Nk_;       // node class counts
  uint64_t N_ = 0;                 // node size (sum of w)
  uint64_t sumN2_ = 0;             // sum_k N_k^2
  double mu_ = 0.0, Stot_ = 0.0, SS_ = 0.0, ymin_ = 0.0, ymax_ = 0.0;
  double tol_ = 0.0, best_ = 0.0;
  std::vector<uint32_t> perm_;     // identity permutation of 0..p-1 (restored after use)
  std::vector<uint32_t> swaps_;
  std::vector<uint32_t> vars_;     // this node's mtry draw
  std::vector<Candidate> cands_;   // candidates within tol of the running maximum
  // Default NA direction of the last split (SPEC 11.3: the larger child, LEFT on equal
  // sizes), settled when its left child, always the next node processed, has its size.
  uint32_t fix_node_ = kNoValue32; // the parent whose bit 30 is pending
  uint64_t fix_N_ = 0;             // the parent's size

  // Per-variable scratch.
  std::vector<uint64_t> keys_;     // code << 32 | low (local index or packed payload)
  std::vector<uint32_t> ncodes_;   // codes in row order (columns with <= 256 codes)
  std::vector<uint64_t> keys2_;    // radix / bucket sort buffer
  std::vector<uint32_t> bucket_cnt_;  // bucket sort counts (up to 2n + 2)
  std::vector<uint32_t> radix_cnt_;   // radix histograms (up to 3 passes x 2049)
  std::vector<uint64_t> bin_w_;    // per code: weight
  std::vector<uint64_t> occ_;      // occupied-code bitmap (zero between calls)
  std::vector<double> bin_s_;      // per code: sum of payload (regression)
  std::vector<uint32_t> bin_cnt_;  // per code x class: weight (classification)
  std::vector<uint64_t> Lk_;       // left class counts

  // Missing rows of the variable being searched (SPEC 11.3), set apart by gather_codes_na.
  uint32_t cur_na_ = 0;            // the NA code (n_codes) of the column being searched
  std::vector<uint32_t> na_idx_;   // their local indices
  uint64_t naW_ = 0;               // W_NA = their weight
  double naS_ = 0.0;               // sum of their payload w (y - mu) (regression)
  // Factor search scratch (SPEC 11.4): present categories of the variable being searched,
  // ascending by index, with their totals; per mtry position, the category order its
  // candidates refer to (score order, or index order for the exhaustive search).
  std::vector<uint32_t> fcat_;     // present categories (first-touch list, then sorted)
  std::vector<uint64_t> fw_;       // weight per present category
  std::vector<double> fs_;         // sum of w (y - mu) per category (regression)
  std::vector<uint64_t> fcnt_;     // q x fK_ class counts (classification)
  // fcnt_'s classes: K = 2, all classes; K >= 3, only the node's present classes (N_k > 0),
  // ascending, with their N_k (an absent class adds exact zeros to every factor sum).
  uint32_t fK_ = 0;
  std::vector<uint32_t> kp_;       // present classes of the node (K >= 3)
  std::vector<uint64_t> fbm_;      // bitmap over codes (sorting the present categories)
  std::vector<uint64_t> Nkp_;      // their N_k
  std::vector<double> fscore_;     // score per category (ordered search)
  std::vector<uint32_t> ford_;     // category positions in score order
  struct FacKey {
    double s;     // score
    uint32_t c;   // category (code)
    uint32_t i;   // position in the present categories
  };
  std::vector<FacKey> fkey_;
  std::vector<double> pca_p_, pca_S_, pca_v_, pca_u_;
  std::vector<std::vector<uint32_t>> fac_order_;
  std::vector<uint8_t> side_;      // per code: goes LEFT (chosen factor split; present codes)
  std::vector<uint64_t> naA_;      // their class counts A_k (classification)
  // SPEC 15: the node's min.bucket (max(min.bucket, ceil(alpha N))); penalty tables
  uint64_t mb_ = 1;
  bool pen_ = false;               // imbalance.penalty > 0 (and not causal)
  std::vector<uint64_t> pcode_, pcum_;  // present non-missing codes, cumulative weight
  uint64_t pnaW_ = 0;              // weight of the missing rows
  std::vector<uint64_t> pfw_;      // factor: weight per code (zero between variables)
  std::vector<std::pair<uint32_t, uint32_t>> pkey_;
  // SPEC 14 (causal) scratch.
  std::unique_ptr<CausalSampler> csamp_;
  std::vector<uint32_t> ubuf_;     // SPEC 16.2: the tree's units (rows or clusters)
  std::vector<uint8_t> umark_;     // per unit, zero between uses
  // per local row of the node: omega z, omega rho, omega z^2, omega (SPEC 16.4)
  std::vector<double> cz_, crho_, cz2_, cw_;
  std::vector<uint8_t> csm_, cpos_;  // per local row: z < z-bar; omega > 0
  // the node's totals
  uint32_t cn_ = 0, cc_ = 0, cP_ = 0;  // rows, small-z rows, rows with omega > 0
  double cS_ = 0.0, cZ_ = 0.0, cZ2_ = 0.0, cW_ = 0.0, cmin_child_ = 0.0;
  uint32_t ckmin_ = 1;             // unstabilised: max(ceil(alpha n), 1)
  double wW_ = 0.0;                // SPEC 16.3: the node's Omega
  uint32_t wP_ = 0;                // its rows with w omega > 0
  // per code (bins, zero between calls) and the present codes in ascending order
  std::vector<uint32_t> cbn_, cbc_, cbp_;
  std::vector<double> cbS_, cbZ_, cbZ2_, cbW_;
  std::vector<uint32_t> qcode_, qn_, qc_, qp_;
  std::vector<double> qS_, qZ_, qZ2_, qW_;
  // SPEC 27: per local row the event flag; per code / present code the failure counts;
  // the node's failures
  std::vector<uint8_t> cfail_;
  std::vector<uint32_t> cbf_, qf_;
  uint32_t cF_ = 0;
  uint64_t naA2_ = 0, naDot_ = 0;  // sum_k A_k^2, sum_k N_k A_k
  // SPEC 17 (extra.cpp) scratch, allocated on first use.
  bool et_ready_ = false;
  std::vector<double> et_v_;       // the node's numeric candidate values (b indexes it)
  std::vector<double> et_u_;       // a variable's draws
  std::vector<uint32_t> et_sc_;    // their split codes
  std::vector<double> et_val_;     // their values after the binned snap
  std::vector<uint64_t> et_bw_;    // per bucket (r + 1): weight
  std::vector<double> et_bs_;      // per bucket: sum of w (y - mu) (regression)
  std::vector<uint64_t> et_bk_;    // per bucket x class: weight (classification)
  std::vector<uint64_t> et_L_;     // left class counts
  std::vector<uint8_t> et_mark_;   // factor: per code, present (zero between variables)
  std::vector<uint64_t> et_fw_;    // factor: per code, weight
  std::vector<double> et_fs_;      // factor: per code, sum of w (y - mu)
  std::vector<uint64_t> et_fk_;    // factor: per code x class, weight
  std::vector<uint32_t> et_cat_;   // the node's present categories, per position
  std::vector<uint32_t> et_cat_start_, et_cat_len_;  // per mtry position
  std::vector<uint8_t> et_fbits_;  // the node's factor candidates' bits
  std::vector<uint8_t> et_binned_; // per column: some code has lo != hi (binned)
};

}  // namespace frf

#endif
