// Tree storage (SPEC section 8) and training parameters.  Plain C++ only: nothing in
// this header (or in grow.cpp / oob.cpp) touches the R API, so it can run in workers.
#ifndef FRF_FOREST_H
#define FRF_FOREST_H

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "codes.h"

namespace frf {

// 16-byte node record.  left == 0 means terminal (the root is never a child);
// right child = left + 1.  value = split_value (internal) or leaf value
// (0-based class index for classification, mean for regression).
struct Node {
  uint32_t left;
  uint32_t var_flags;  // bits 0-29: variable; bit 30: NA goes right (SPEC 11.6);
                       // bit 31: factor split (value = bitset word offset)
  double value;
};
static_assert(sizeof(Node) == 16, "Node must be 16 bytes");

constexpr uint32_t kVarMask = (1u << 30) - 1u;
constexpr uint32_t kNaRightBit = 1u << 30;  // internal node: a missing x goes RIGHT
constexpr uint32_t kFactorBit = 1u << 31;   // internal node: factor split (SPEC 11.6)
constexpr uint32_t kNoValue32 = 0xFFFFFFFFu;

// Per-node extra information, collected only for the debug export.
struct TreeDebug {
  std::vector<uint32_t> depth, size, n_rows, n_ties;  // n_ties = 0 for terminal
  std::vector<double> decrease;                       // meaningful for internal only
  std::vector<double> decrease_pen;                   // SPEC 15.2: penalised decrease
  std::vector<uint32_t> w_missing;                    // internal: sum w with the var missing
  std::vector<int32_t> mtry_len;                      // -1: no draw (rules 1-3)
  std::vector<uint32_t> mtry_start;                   // into mtry_flat
  std::vector<uint32_t> mtry_flat;                    // 0-based variables, draw order
  std::vector<uint32_t> counts;                       // nodes x K, row-major per node
  std::vector<uint32_t> est_size;                     // SPEC 13: J2 weight per node (honest)
  // SPEC 14.9 (causal): per grown node z-bar, tau_P, den, size_node and the stop code
  // (0 split, 1 size, 2 depth, 3 relabel, 4 no admissible candidate, 5 decrease <= 0).
  std::vector<double> c_zbar, c_tau, c_den, c_size;
  std::vector<int32_t> c_stop;  // int32: GCC 16 -O3 warns falsely on growing a byte vector
  // SPEC 17.3 (extratrees): per grown node, its candidates (et_len -1: never searched);
  // per candidate, the variable, raw draw, value, NA side (-1 none, 1 left, 0 right),
  // decreases (NaN: inadmissible) and the factor bits (et_bstart, q bits; numeric: none).
  std::vector<int32_t> et_len;
  std::vector<uint32_t> et_start;
  std::vector<uint32_t> et_var, et_bstart, et_blen;
  std::vector<double> et_draw, et_value, et_dec, et_dec_pen;
  std::vector<int8_t> et_na;
  std::vector<uint8_t> et_bits;
  // SPEC 16.8: per grown node the weight sum (Omega) and, for weighted regression, the
  // weighted sum of y (sum w omega y); filled for causal trees and weighted regression.
  std::vector<double> wsum, wysum;

  void resize_causal(size_t nodes) {
    c_zbar.resize(nodes, 0.0);
    c_tau.resize(nodes, 0.0);
    c_den.resize(nodes, 0.0);
    c_size.resize(nodes, 0.0);
    c_stop.resize(nodes, 0);
    wsum.resize(nodes, 0.0);
  }
  void resize_weighted(size_t nodes) {
    wsum.resize(nodes, 0.0);
    wysum.resize(nodes, 0.0);
  }

  void resize(size_t nodes, size_t K) {
    depth.resize(nodes, 0);
    size.resize(nodes, 0);
    n_rows.resize(nodes, 0);
    n_ties.resize(nodes, 0);
    decrease.resize(nodes, 0.0);
    decrease_pen.resize(nodes, 0.0);
    w_missing.resize(nodes, 0);
    mtry_len.resize(nodes, -1);
    mtry_start.resize(nodes, 0);
    counts.resize(nodes * K, 0);
  }
};

struct Tree {
  std::vector<Node> nodes;
  std::vector<uint32_t> split_code;  // per node; kNoValue32 for terminal and factor nodes
  // Factor bitsets (SPEC 11.6): ceil(k_j / 32) words per factor node, in node order; a
  // factor node's value is the offset of its first word.  Bit c set = level c goes LEFT.
  std::vector<uint32_t> bits;
  std::vector<uint64_t> oob_bits;    // bit i set iff row i is OOB in this tree
  std::vector<uint32_t> inbag;       // w_i, kept only if keep_inbag or debug
  std::vector<double> decrease;      // per node (SPEC 5 decrease; 0 at leaves), kept only
                                     // for impurity importance (SPEC 12)
  TreeDebug dbg;                     // filled only if debug
  // SPEC 13 debug export (honest trees, debug only): J1 / J2 rows (0-based, ascending),
  // the tree as grown before pruning, and each final node's index in it.
  struct Honest {
    std::vector<uint32_t> split, est;
    std::vector<Node> nodes;
    std::vector<uint32_t> split_code, bits;
    TreeDebug dbg;
    std::vector<uint32_t> final_to_grown;
  };
  Honest hon;
  // SPEC 14.5 / 16.4 (causal): per node (m_y, m_w, m_yw, m_ww, m_1), NaN at internal and
  // empty leaves (m_1 finite, the rest NaN, at a leaf whose weight sum is <= 1e-16).
  std::vector<double> lstats;
  // SPEC 16.3 (weighted regression): per node m_1 (leaf_weight), NaN at internal and empty
  // leaves.
  std::vector<double> lweight;
  // SPEC 20 (probability = TRUE): per node K class proportions, node-major; 0 at internal
  // nodes, NaN at empty honest leaves.
  std::vector<double> lprob;
  // SPEC 22.7 (node.stats): per node size, decrease (NaN at leaves), prediction and, for
  // probability forests, K class proportions (node-major).
  std::vector<uint32_t> nsize;
  std::vector<double> nstat, npred, nprob;
  // SPEC 26.5 (survival, ranger): per node its number of CHF jumps; the jumps' time indices
  // and hazards, leaves in node order.
  std::vector<uint32_t> chf_len, chf_time;
  std::vector<double> chf_haz;
  // SPEC 16.2 / 16.8 (clusters, debug): the tree's clusters (half-sample's for G > 1),
  // and with honesty the J1 / J2 clusters; 0-based, increasing.
  std::vector<uint32_t> clus, half_clus, hon_split_clus, hon_est_clus;
  std::vector<uint32_t> half;        // SPEC 14.9 debug: the group's half-sample (G > 1)
};

// Split-search path selection (test hook; 0 = automatic hybrid).
enum class SplitPath : int { Auto = 0, Counting = 1, Sorting = 2 };

struct Params {
  bool classification = true;
  uint32_t K = 0;              // number of classes (classification)
  uint32_t mtry = 1;
  uint64_t min_node_size = 1;
  // SPEC 20.1: class-specific min.node.size (K entries; empty = the scalar rule).  When
  // set, min_node_size is 0 and rule 1 is "some class k has N_k < min_node_class[k]".
  std::vector<uint64_t> min_node_class;
  bool probability = false;    // SPEC 20: leaves keep their class proportions (lprob)
  uint64_t min_bucket = 1;
  // SPEC 31.2: class-wise min.bucket (K entries; empty = the scalar rule); forces wgini
  std::vector<uint64_t> min_bucket_class;
  uint32_t max_depth = 0;      // 0 = unlimited
  bool replace = true;
  uint32_t n_sample = 0;       // draws per tree
  uint32_t num_trees = 1;
  uint64_t seed64 = 0;
  bool keep_inbag = false;
  bool debug = false;
  bool oob = true;
  int importance = 0;          // SPEC 12: 0 none, 1 impurity, 2 permutation
  bool honesty = false;        // SPEC 13
  double honesty_fraction = 0.5;
  bool honesty_prune = true;
  SplitPath split_path = SplitPath::Auto;
  bool extratrees = false;          // SPEC 17: splitrule = "extratrees" (extra.cpp)
  uint32_t num_random_splits = 1;   // SPEC 17: r
  // SPEC 14 (causal forests; regression-shaped, classification = false)
  // SPEC 15 (frf()) and SPEC 14 (causal; its own admissibility rule)
  double alpha = 0.0;          // frf: per-node min.bucket max(min.bucket, ceil(alpha N))
  double imbalance = 0.0;      // imbalance.penalty
  bool poisson_mtry = false;   // per node m = max(1, min(Poisson(mtry), p))
  bool causal = false;
  bool stabilize = true;       // stabilize.splits
  uint32_t ci_group = 1;       // G
  // SPEC 16
  bool weighted = false;       // sample weights given (TrainData::sw); regression: the
                               // generic weighted search
  bool clustered = false;      // clusters given (TrainData::clus)
  bool grf_sample = false;     // regression: sample with the CausalSampler (clusters or G > 1)
  // SPEC 23
  bool iv = false;             // instrumental forest on the causal path (TrainData::wtr, rfw)
  bool multi = false;          // the vector path (multi.cpp; TrainData::mspec)
  bool surv = false;           // SPEC 26: survival trees (surv.cpp; TrainData::sspec)
  bool csurv = false;          // SPEC 27: causal survival trees on the causal path (csurv.cpp)
  // SPEC 30 (rules.cpp): ranger's maxstat / beta / hellinger / poisson rules (0 = none)
  int split_rule = 0;
  double ms_alpha = 0.5, minprop = 0.1, poisson_tau = 1.0;
  // SPEC 11.6 memory guard: every factor bitset appended during growth adds its words to
  // *bitset_words (shared by the forest's trees, never decremented); growth fails once the
  // total exceeds max_bitset_words.  The total is fixed by the data and seed, so whether it
  // fails does not depend on the thread count.  nullptr = no guard.
  std::atomic<uint64_t>* bitset_words = nullptr;
  uint64_t max_bitset_words = 0;
  // SPEC 22 (all off by default; each selects its own branch, the default path is unchanged)
  const double* case_w = nullptr;   // 22.3: case weights (n), draw probabilities
  const double* case_cum = nullptr; // their running sums in row order (n)
  bool holdout = false;             // 22.3: OOB rows = rows with case weight 0
  const int* inbag = nullptr;       // 22.3: manual in-bag counts, n x T column-major
  const uint32_t* cls_ns = nullptr; // 31.1: class-wise draw sizes n_k (K; level order)
  std::vector<double> class_w;      // 22.5: class weights (K; empty = none)
  bool wgini = false;               // 22.5: the weighted Gini path (class or sample weights)
  const double* ssw = nullptr;      // 22.4: split select weights, p x n_ssw column-major
  uint32_t n_ssw = 0;               //       1, or one vector per tree
  std::vector<uint32_t> always;     // 22.4: always-split variables, increasing
  bool vsel = false;                // 22.4: either of the two above
  std::vector<double> reg_f;        // 22.6: regularization factors (p; empty = off)
  bool reg_depth = false;           //       f^(depth + 1)
  uint8_t* reg_used = nullptr;      //       the forest-wide used set (p), sequential growth
  bool node_stats = false;          // 22.7
  bool pure_split = false;          // 22.8: probability_frf splits pure nodes (grf)
};

// SPEC 16.2: clusters as row lists, 0..C-1 increasing; rows of each cluster increasing.
struct ClusterInfo {
  uint32_t C = 0;
  uint32_t spc = 0;                 // samples per cluster
  std::vector<uint32_t> off;        // C + 1 offsets into rows
  std::vector<uint32_t> rows;       // n rows grouped by cluster
  std::vector<uint32_t> of;         // n: each row's cluster
};

// The guard's error (constant text: which tree trips it depends on the schedule).
constexpr const char* kBitsetLimitMsg =
    "frf: the factor split bitsets (ceiling(levels / 32) 4-byte words per factor node) "
    "exceed getOption(\"frf.max.bitset.bytes\"); raise that option, or use "
    "respect.unordered.factors = \"ignore\" or fewer levels";

struct MultiSpec;  // SPEC 23 (multi.h)
struct SurvSpec;   // SPEC 26 (surv.h)

// Training data as plain buffers (converted from R on the main thread).
struct TrainData {
  const CodeMatrix* codes = nullptr;
  size_t n = 0, p = 0;
  const int* ycls = nullptr;     // 0-based class, classification
  const double* yreg = nullptr;  // regression; SPEC 14: the centred outcome Y - Y.hat
  const double* zins = nullptr;  // SPEC 14: the instrument z = W - W.hat
  const double* sw = nullptr;    // SPEC 16: sample weights omega (nullptr: all 1); SPEC 22.5
                                 // also for classification
  const ClusterInfo* clus = nullptr;  // SPEC 16.2 (nullptr: no clusters)
  // SPEC 23.2 (instrumental): zins is the raw centred instrument, wtr the centred
  // treatment, rfw the reduced-form weight.
  const double* wtr = nullptr;
  double rfw = 0.0;
  const MultiSpec* mspec = nullptr;  // SPEC 23.3 / 23.4 (multi.h)
  const SurvSpec* sspec = nullptr;   // SPEC 26 (surv.h)
  // SPEC 27 (causal survival): yreg = psi numerator, wtr = psi denominator, zins = W - W.hat,
  // cs_fail = the event indicator D (0 / 1).
  const double* cs_fail = nullptr;
};

// Leaf lookup on codes (training rows; uses split_code).  The NA code (n_codes) is above
// every split_code, so a missing value goes right unless the node sends NA left.
inline uint32_t leaf_by_codes(const Tree& tree, const CodeMatrix& cm, size_t i) {
  const Node* nodes = tree.nodes.data();
  uint32_t k = 0;
  while (nodes[k].left != 0) {
    const uint32_t v = nodes[k].var_flags & kVarMask;
    const uint32_t c = cm.code(v, i);
    const bool miss = c == cm.n_codes[v];
    bool left;
    if (miss) {
      left = (nodes[k].var_flags & kNaRightBit) == 0;
    } else if (nodes[k].var_flags & kFactorBit) {
      const uint32_t* b = tree.bits.data() + static_cast<size_t>(nodes[k].value);
      left = ((b[c >> 5] >> (c & 31)) & 1u) != 0;
    } else {
      left = c <= tree.split_code[k];
    }
    k = left ? nodes[k].left : nodes[k].left + 1;
  }
  return k;
}

}  // namespace frf

#endif
