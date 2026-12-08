// SPEC 14: the causal forests' R entry points (cpp_causal_train, cpp_causal_predict) and
// the internal forests' seeds (cpp_seed_hex).  Not a stand-alone header: frf.cpp includes
// it where this code used to be, unless FRF_NO_CAUSAL is defined, so it sees frf.cpp's
// includes and helpers.  A build without the causal forests deletes it together with
// causal.cpp and csurv.cpp (tools/dev/nocausal_manifest.txt).

namespace {

// Debug export of one causal tree (SPEC 14.9): SPEC 9 / 11.7 / 13 plus the causal
// per-node columns, group, sample_rows, half_rows and leaf_stats.
SEXP causal_debug_tree(const Tree& tr, const Params& P, size_t n,
                       const std::vector<uint32_t>& nwords, uint32_t t) {
  cpp11::writable::integers inbag(static_cast<R_xlen_t>(n));
  std::vector<uint32_t> srows;
  for (size_t i = 0; i < n; ++i) {
    inbag[static_cast<R_xlen_t>(i)] = static_cast<int>(tr.inbag[i]);
    if (tr.inbag[i]) srows.push_back(static_cast<uint32_t>(i));
  }
  NodeFrame fr = node_frame(tr.nodes, tr.split_code, tr.bits, tr.dbg, P, nwords, P.honesty, true);
  const R_xlen_t nn = static_cast<R_xlen_t>(tr.nodes.size());
  constexpr R_xlen_t W = static_cast<R_xlen_t>(kCausalLS);
  cpp11::writable::doubles ls(nn * W);
  for (R_xlen_t k = 0; k < nn; ++k)
    for (R_xlen_t c = 0; c < W; ++c) ls[k + nn * c] = tr.lstats[W * k + c];
  ls.attr("dim") = cpp11::writable::integers({static_cast<int>(nn), static_cast<int>(W)});
  ls.attr("dimnames") = cpp11::writable::list(
      {R_NilValue, cpp11::writable::strings({"m_y", "m_w", "m_yw", "m_ww", "m_1"})});
  cpp11::writable::integers grp({static_cast<int>(t / P.ci_group) + 1});  // 1-based
  cpp11::sexp srows_keep = rows_1based(srows);
  cpp11::sexp half_keep = P.ci_group > 1 ? static_cast<SEXP>(rows_1based(tr.half)) : R_NilValue;
  std::vector<SEXP> vals{inbag, fr.nodes, fr.mtry_vars, fr.counts, fr.factor_left, grp,
                         srows_keep, half_keep, ls};
  std::vector<const char*> nms{"inbag", "nodes", "mtry_vars", "leaf_counts", "factor_left",
                               "group", "sample_rows", "half_rows", "leaf_stats"};
  std::vector<cpp11::sexp> keeps;
  append_clusters(tr, P, vals, nms, keeps);
  cpp11::sexp hs, he, ftg;
  NodeFrame gr;
  if (P.honesty) {
    const Tree::Honest& h = tr.hon;
    hs = rows_1based(h.split);
    he = rows_1based(h.est);
    gr = node_frame(h.nodes, h.split_code, h.bits, h.dbg, P, nwords, false, true);
    cpp11::writable::integers f(static_cast<R_xlen_t>(h.final_to_grown.size()));
    for (size_t q = 0; q < h.final_to_grown.size(); ++q)
      f[static_cast<R_xlen_t>(q)] = static_cast<int>(h.final_to_grown[q]);
    ftg = f;
    for (SEXP v : {static_cast<SEXP>(hs), static_cast<SEXP>(he), static_cast<SEXP>(gr.nodes),
                   static_cast<SEXP>(gr.mtry_vars), static_cast<SEXP>(gr.factor_left),
                   static_cast<SEXP>(ftg)})
      vals.push_back(v);
    for (const char* m : {"honest_split", "honest_est", "grown_nodes", "grown_mtry_vars",
                          "grown_factor_left", "final_to_grown"})
      nms.push_back(m);
  }
  return named_list(vals, nms);
}



}  // namespace

[[cpp11::register]]
cpp11::list cpp_causal_train(SEXP x, SEXP yt, SEXP zt, int mtry, double min_node_size,
                             int max_depth, int n_sample, int num_trees, int ci_group,
                             SEXP seed, bool debug, int max_bins, int num_threads, SEXP fac_k,
                             bool honesty, double honesty_fraction, bool honesty_prune,
                             double alpha, double imbalance, bool stabilize,
                             bool poisson_mtry, SEXP sample_weights, SEXP clusters, int spc) {
  const size_t n = static_cast<size_t>(Rf_nrows(x)), p = static_cast<size_t>(Rf_ncols(x));
  const int threads = clamp_threads(num_threads);
  CodeMatrix cm;
  if (!build_codes(REAL(x), n, p, static_cast<uint32_t>(max_bins), threads, r_interrupt_pending,
                   cm, Rf_xlength(fac_k) ? INTEGER(fac_k) : nullptr))
    stop_interrupted();
  TrainData data;
  data.codes = &cm;
  data.n = n;
  data.p = p;
  data.yreg = REAL(yt);
  data.zins = REAL(zt);
  data.sw = weights_of(sample_weights, n);
  ClusterInfo ci;
  if (build_clusters(clusters, n, spc, ci)) data.clus = &ci;
  Params P;
  P.classification = false;
  P.K = 0;
  P.causal = true;
  P.weighted = data.sw != nullptr;
  P.clustered = data.clus != nullptr;
  P.mtry = static_cast<uint32_t>(mtry);
  P.min_node_size = static_cast<uint64_t>(min_node_size);
  P.min_bucket = 1;
  P.max_depth = max_depth > 0 ? static_cast<uint32_t>(max_depth) : 0;
  P.replace = false;
  P.n_sample = static_cast<uint32_t>(n_sample);
  P.num_trees = static_cast<uint32_t>(num_trees);
  P.seed64 = seed_of(seed);
  P.debug = debug;
  P.oob = false;
  P.honesty = honesty;
  P.honesty_fraction = honesty_fraction;
  P.honesty_prune = honesty_prune;
  P.alpha = alpha;
  P.imbalance = imbalance;
  P.stabilize = stabilize;
  P.poisson_mtry = poisson_mtry;
  P.ci_group = static_cast<uint32_t>(ci_group);
  const uint32_t G = P.ci_group;
  std::atomic<uint64_t> bitset_words{0};
  P.bitset_words = &bitset_words;
  P.max_bitset_words = max_bitset_words();

  // Growth: one item per CI group (its G adjacent trees share the half-sample), tree t
  // written only into slot t.
  std::vector<Tree> trees(P.num_trees);
  std::atomic<bool> stop{false};
  if (parallel_items(
          P.num_trees / G, threads, stop, r_interrupt_pending,
          [&](int) { return std::unique_ptr<TreeBuilder>(new TreeBuilder(data, P)); },
          [&](std::unique_ptr<TreeBuilder>& b, uint64_t g) {
            for (uint32_t j = 0; j < G; ++j) {
              const uint32_t t = static_cast<uint32_t>(g) * G + j;
              b->grow_causal(t, trees[t]);
            }
          },
          4.0 * grow_work_ns(P, n)))
    stop_interrupted();

  std::vector<size_t> toff(P.num_trees + 1, 0);
  for (uint32_t t = 0; t < P.num_trees; ++t) toff[t + 1] = toff[t] + trees[t].nodes.size();
  const size_t total = toff[P.num_trees];
  if (total > static_cast<size_t>(INT_MAX) / kCausalLS) cpp11::stop("frf: forest too large");
  cpp11::writable::integers offsets(static_cast<R_xlen_t>(P.num_trees) + 1);
  cpp11::writable::integers left(static_cast<R_xlen_t>(total)), var(static_cast<R_xlen_t>(total)),
      scode(static_cast<R_xlen_t>(total)), flags(static_cast<R_xlen_t>(total));
  cpp11::writable::doubles value(static_cast<R_xlen_t>(total)),
      lstats(static_cast<R_xlen_t>(kCausalLS * total));
  int* op = INTEGER(offsets);
  int* lp = INTEGER(left);
  int* vp = INTEGER(var);
  int* sp = INTEGER(scode);
  int* fp = INTEGER(flags);
  double* valp = REAL(value);
  double* lsp = REAL(lstats);
  for (uint32_t t = 0; t <= P.num_trees; ++t) op[t] = static_cast<int>(toff[t]);
  for (uint32_t t = 0; t < P.num_trees; ++t) {
    const Tree& tr = trees[t];
    const size_t o = toff[t];
    for (size_t k = 0; k < tr.nodes.size(); ++k) {
      const uint32_t vf = tr.nodes[k].var_flags;
      const bool leaf = tr.nodes[k].left == 0;
      lp[o + k] = static_cast<int>(tr.nodes[k].left);
      vp[o + k] = static_cast<int>(vf & kVarMask);
      // SPEC 13 bit 2 = empty leaf: no estimation row (m_1 NaN), not a NaN value
      fp[o + k] = leaf ? (std::isnan(tr.lstats[kCausalLS * k + 4]) ? 4 : 0)
                       : static_cast<int>(((vf >> 30) & 1u) | (((vf >> 31) & 1u) << 1));
      valp[o + k] = tr.nodes[k].value;
      sp[o + k] = tr.split_code[k] == kNoValue32 ? NA_INTEGER : static_cast<int>(tr.split_code[k]);
      for (size_t c = 0; c < kCausalLS; ++c) lsp[kCausalLS * (o + k) + c] = tr.lstats[kCausalLS * k + c];
    }
  }
  std::vector<size_t> boff(P.num_trees + 1, 0);
  for (uint32_t t = 0; t < P.num_trees; ++t) boff[t + 1] = boff[t] + trees[t].bits.size();
  if (boff[P.num_trees] > static_cast<size_t>(INT_MAX)) cpp11::stop("frf: forest too large");
  cpp11::writable::integers bits(static_cast<R_xlen_t>(boff[P.num_trees]));
  cpp11::writable::integers bit_offsets(static_cast<R_xlen_t>(P.num_trees) + 1);
  {
    int* bo = INTEGER(bit_offsets);
    int* bp = INTEGER(bits);
    for (uint32_t t = 0; t <= P.num_trees; ++t) bo[t] = static_cast<int>(boff[t]);
    for (uint32_t t = 0; t < P.num_trees; ++t)
      if (!trees[t].bits.empty())
        std::memcpy(bp + boff[t], trees[t].bits.data(), trees[t].bits.size() * sizeof(uint32_t));
  }
  cpp11::writable::list forest = named_list(
      {offsets, left, var, value, scode, flags, bits, bit_offsets, lstats},
      {"tree_offsets", "left", "var", "value", "split_code", "flags", "bits", "bit_offsets",
       "leaf_stats"});
  SEXP dbg = R_NilValue;
  cpp11::sexp dbg_keep;
  if (debug) {
    cpp11::writable::list dl(static_cast<R_xlen_t>(P.num_trees));
    std::vector<uint32_t> nwords(p);
    for (size_t j = 0; j < p; ++j) nwords[j] = (cm.n_codes[j] + 31) / 32;
    for (uint32_t t = 0; t < P.num_trees; ++t)
      dl[static_cast<R_xlen_t>(t)] = causal_debug_tree(trees[t], P, n, nwords, t);
    dbg_keep = dl;
    dbg = dbg_keep;
  }
  return named_list({forest, dbg}, {"forest", "debug"});
}

// SPEC 14.6 / 14.7: tau-hat (and the variance) per row of x, over all trees (newdata) or,
// with oob, over the trees whose sample (regenerated from the seed, SPEC 14.3) misses the
// row.  Each row sums over trees in tree order: bit-identical for any thread count.
[[cpp11::register]]
cpp11::list cpp_causal_predict(SEXP x, cpp11::list forest, int num_trees, int ci_group, bool oob,
                               SEXP seed, int n_sample, bool variance, int num_threads,
                               bool has_na, SEXP clusters, int spc, SEXP yt, SEXP zt) {
  const size_t n = static_cast<size_t>(Rf_nrows(x));
  const double* xp = REAL(x);
  const int* offsets = INTEGER(forest["tree_offsets"]);
  const int* left = INTEGER(forest["left"]);
  const int* var = INTEGER(forest["var"]);
  const double* value = REAL(forest["value"]);
  const int* flags = INTEGER(forest["flags"]);
  const double* ls = REAL(forest["leaf_stats"]);
  const uint32_t* fbits = nullptr;
  const int* fboff = nullptr;
  {
    SEXP b = forest["bits"];
    SEXP bo = forest["bit_offsets"];
    if (Rf_xlength(b) > 0) {
      fbits = reinterpret_cast<const uint32_t*>(INTEGER(b));
      fboff = INTEGER(bo);
    }
  }
  const uint32_t T = static_cast<uint32_t>(num_trees);
  const uint32_t G = static_cast<uint32_t>(ci_group);
  if (G < 1 || T % G != 0 || (variance && G < 2)) cpp11::stop("frf: bad CI group size");
  ClusterInfo ci;
  const ClusterInfo* clp = build_clusters(clusters, n, spc, ci) ? &ci : nullptr;
  // SPEC 16.6: the debiased error (OOB only), from the centred outcome and treatment
  const bool derr = oob && !Rf_isNull(yt);
  const double* yv = derr ? REAL(yt) : nullptr;
  const double* zv = derr ? REAL(zt) : nullptr;
  constexpr size_t LW = kCausalLS;
  const int threads = clamp_threads(num_threads);
  std::atomic<bool> stop{false};

  // OOB: each tree's sample bits, regenerated per CI group.
  const size_t nw = (n + 63) / 64;
  std::vector<uint64_t> inbits(oob ? nw * T : 0, 0);
  if (oob && TYPEOF(seed) == INTSXP) {
    // SPEC 19.3: merged or deforested forests pass each tree's OOB bits (32-bit words,
    // bit set = out of bag) in place of the seed
    const size_t n32 = (n + 31) / 32;
    if (static_cast<size_t>(Rf_xlength(seed)) != n32 * T) cpp11::stop("frf: bad OOB words");
    const uint32_t* ow = reinterpret_cast<const uint32_t*>(INTEGER(seed));
    for (uint32_t t = 0; t < T; ++t)
      for (size_t i = 0; i < n; ++i)
        if (!((ow[t * n32 + (i >> 5)] >> (i & 31)) & 1u))
          inbits[t * nw + (i >> 6)] |= uint64_t{1} << (i & 63);
  } else if (oob) {
    const uint64_t seed64 = seed_of(seed);
    struct S {
      std::unique_ptr<CausalSampler> s;
      std::vector<uint32_t> rows;
    };
    if (parallel_items(
            T / G, threads, stop, r_interrupt_pending,
            [&](int) {
              S st;
              st.s.reset(new CausalSampler(seed64, static_cast<uint32_t>(n),
                                           static_cast<uint32_t>(n_sample), G, clp));
              st.rows.resize(n);
              return st;
            },
            [&](S& st, uint64_t g) {
              for (uint32_t j = 0; j < G; ++j) {
                const uint32_t t = static_cast<uint32_t>(g) * G + j;
                // SPEC 16.2: a row is in-bag iff its unit (row or cluster) is drawn
                const uint32_t m = st.s->units(t, st.rows.data());
                uint64_t* wb = &inbits[static_cast<size_t>(t) * nw];
                if (clp == nullptr) {
                  for (uint32_t q = 0; q < m; ++q) wb[st.rows[q] >> 6] |= uint64_t{1} << (st.rows[q] & 63);
                } else {
                  for (uint32_t q = 0; q < m; ++q) {
                    const uint32_t c = st.rows[q];
                    for (uint32_t a = clp->off[c]; a < clp->off[c + 1]; ++a) {
                      const uint32_t r = clp->rows[a];
                      wb[r >> 6] |= uint64_t{1} << (r & 63);
                    }
                  }
                }
              }
            },
            3.0 * static_cast<double>(n) * T))
      stop_interrupted();
  }

  std::vector<double> pred(n), vest(variance ? n : 0), derv(derr ? n : 0), exv(derr ? n : 0);
  // Rows per block: the leaf cache holds block x T node indices (at most ~4 MB).
  size_t bs = row_block_size(n, threads);
  bs = std::min<size_t>(bs, std::max<size_t>(64, (size_t{1} << 20) / std::max<uint32_t>(T, 1) / 64 * 64));
  const double kNaN = std::numeric_limits<double>::quiet_NaN();
  struct Scratch {
    std::vector<uint32_t> leaf;  // block row x T: global node index, or none
    std::vector<uint32_t> rows;
  };
  if (parallel_items(
          (n + bs - 1) / bs, threads, stop, r_interrupt_pending,
          [&](int) {
            Scratch sc;
            sc.leaf.resize(bs * T);
            sc.rows.resize(bs);
            return sc;
          },
          [&](Scratch& sc, uint64_t blk) {
            const size_t r0 = blk * bs, r1 = std::min(n, r0 + bs), m = r1 - r0;
            uint32_t* lc = sc.leaf.data();
            std::fill(lc, lc + m * T, kNoValue32);
            for (uint32_t t = 0; t < T; ++t) {
              size_t mo = 0;
              if (oob) {
                const uint64_t* wb = &inbits[static_cast<size_t>(t) * nw];
                for (size_t i = r0; i < r1; ++i)
                  if (!((wb[i >> 6] >> (i & 63)) & 1u)) sc.rows[mo++] = static_cast<uint32_t>(i);
              } else {
                for (size_t i = r0; i < r1; ++i) sc.rows[mo++] = static_cast<uint32_t>(i);
              }
              const int base = offsets[t];
              SoaView tv{left + base, var + base, value + base, flags + base};
              auto row_at = [&sc](size_t q) { return static_cast<size_t>(sc.rows[q]); };
              auto emit = [&](size_t i, uint32_t k) {
                const size_t g = static_cast<size_t>(base) + k;
                // empty (NaN) and zero-weight (|m_1| <= 1e-16, SPEC 16.10) leaves give none
                if (std::fabs(ls[LW * g + 4]) > 1e-16) lc[(i - r0) * T + t] = static_cast<uint32_t>(g);
              };
              if (fboff != nullptr && fboff[t + 1] > fboff[t]) {
                tv.bits = fbits + fboff[t];
                descend_lockstep<2>(tv, xp, n, mo, row_at, emit);
              } else if (has_na) {
                descend_lockstep<1>(tv, xp, n, mo, row_at, emit);
              } else {
                descend_lockstep(tv, xp, n, mo, row_at, emit);
              }
            }
            for (size_t q = 0; q < m; ++q) {
              const uint32_t* lq = lc + q * T;
              double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0, s4 = 0.0;
              uint32_t k = 0;
              for (uint32_t t = 0; t < T; ++t) {
                if (lq[t] == kNoValue32) continue;
                const double* l = ls + LW * static_cast<size_t>(lq[t]);
                s0 += l[0];
                s1 += l[1];
                s2 += l[2];
                s3 += l[3];
                s4 += l[4];
                ++k;
              }
              double tau = kNaN, ve = kNaN, de = kNaN, ex = kNaN;
              if (k > 0) {
                // SPEC 16.4: each average is the sum, then the division (a_1 = 1 exactly
                // without weights, so every product with it is exact)
                const double kd = k;
                const double ay = s0 / kd, aw = s1 / kd, ayw = s2 / kd, aww = s3 / kd, a1 = s4 / kd;
                const double first = causal_rmul(aww, a1) - causal_rmul(aw, aw);
                if (first != 0) tau = (causal_rmul(ayw, a1) - causal_rmul(ay, aw)) / first;
                if (variance && first != 0) {
                  const double main = (ay - aw * tau) / a1;
                  double sr2 = 0.0, sg2 = 0.0;
                  uint32_t B = 0;
                  for (uint32_t g0 = 0; g0 + G <= T; g0 += G) {
                    bool good = true;
                    for (uint32_t j = 0; j < G; ++j) good = good && lq[g0 + j] != kNoValue32;
                    if (!good) continue;
                    double rbar = 0.0;
                    for (uint32_t j = 0; j < G; ++j) {
                      const double* l = ls + LW * static_cast<size_t>(lq[g0 + j]);
                      const double psi1 = l[2] - l[3] * tau - l[1] * main;
                      const double psi2 = l[0] - l[1] * tau - l[4] * main;
                      const double r = (a1 * psi1 - aw * psi2) / first;
                      sr2 += r * r;
                      rbar += r;
                    }
                    rbar /= G;
                    sg2 += rbar * rbar;
                    ++B;
                  }
                  if (B > 0) {
                    const double vb = sg2 / B, vt = sr2 / (static_cast<double>(B) * G);
                    ve = causal_debias(vb, (vt - vb) / (G - 1), B);
                  }
                }
                if (derr && k > 5) {
                  // SPEC 16.6: grf's InstrumentalPredictionStrategy::compute_error
                  const size_t i = r0 + q;
                  const double res = yv[i] - (zv[i] - aw / a1) * tau - ay / a1;
                  const double km1 = kd - 1;
                  double bias = 0.0;
                  for (uint32_t t = 0; t < T; ++t) {
                    if (lq[t] == kNoValue32) continue;
                    const double* l = ls + LW * static_cast<size_t>(lq[t]);
                    const double wl = (kd * a1 - l[4]) / km1;
                    const double yl = (kd * ay - l[0]) / km1;
                    const double zl = (kd * aw - l[1]) / km1;
                    const double yzl = (kd * ayw - l[2]) / km1;
                    const double zzl = (kd * aww - l[3]) / km1;
                    const double tl = (yzl * wl - yl * zl) / (zzl * wl - zl * zl);
                    const double rl = yv[i] - (zv[i] - zl / wl) * tl - yl / wl;
                    bias += (rl - res) * (rl - res);
                  }
                  bias *= km1 / kd;
                  de = res * res - bias;
                  ex = bias;  // SPEC 32.18: grf's excess.error
                }
              }
              if (derr) {
                derv[r0 + q] = de;
                exv[r0 + q] = ex;
              }
              pred[r0 + q] = tau;
              if (variance) vest[r0 + q] = ve;
            }
          },
          descent_work_ns(n, T, T ? static_cast<size_t>(offsets[T]) / T : 1)))
    stop_interrupted();
  cpp11::writable::doubles pr(static_cast<R_xlen_t>(n));
  for (size_t i = 0; i < n; ++i) pr[static_cast<R_xlen_t>(i)] = std::isnan(pred[i]) ? NA_REAL : pred[i];
  SEXP vv = R_NilValue;
  cpp11::sexp vkeep;
  if (variance) {
    cpp11::writable::doubles v(static_cast<R_xlen_t>(n));
    for (size_t i = 0; i < n; ++i) v[static_cast<R_xlen_t>(i)] = std::isnan(vest[i]) ? NA_REAL : vest[i];
    vkeep = v;
    vv = vkeep;
  }
  SEXP dv = R_NilValue;
  cpp11::sexp dkeep;
  if (derr) {
    cpp11::writable::doubles v(static_cast<R_xlen_t>(n));
    for (size_t i = 0; i < n; ++i) v[static_cast<R_xlen_t>(i)] = std::isnan(derv[i]) ? NA_REAL : derv[i];
    dkeep = v;
    dv = dkeep;
  }
  SEXP ev = R_NilValue;  // SPEC 32.18
  cpp11::sexp ekeep;
  if (derr) {
    cpp11::writable::doubles v(static_cast<R_xlen_t>(n));
    for (size_t i = 0; i < n; ++i) v[static_cast<R_xlen_t>(i)] = std::isnan(exv[i]) ? NA_REAL : exv[i];
    ekeep = v;
    ev = ekeep;
  }
  return named_list({pr, vv, dv, ev}, {"predictions", "variance", "debiased.error", "excess.error"});
}

// SPEC 14.11: the internal forests' 64-bit seeds mix64(seed64 ^ TAG) as "0x" + 16 hex
// digits (tag 1 = Y.hat, 2 = W.hat, 3 = debiasing), for frf(seed = ).
[[cpp11::register]]
std::string cpp_seed_hex(SEXP seed, int tag) {
  // SPEC 23: 4 = Z.hat, 5 = the compliance forest
  // SPEC 27.3: 6 = S, 7 = C, 8 = SY (causal survival nuisance forests)
  const uint64_t tags[8] = {TAG_NUIS_Y, TAG_NUIS_W, TAG_DEBIAS, TAG_NUIS_Z, TAG_COMPLIANCE,
                            TAG_NUIS_S, TAG_NUIS_C, TAG_NUIS_SY};
  if (tag < 1 || tag > 8) cpp11::stop("frf: bad seed tag");
  const uint64_t v = mix64(seed_of(seed) ^ tags[tag - 1]);
  char buf[19];
  std::snprintf(buf, sizeof buf, "0x%016llx", static_cast<unsigned long long>(v));
  return std::string(buf);
}
