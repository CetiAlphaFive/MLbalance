// Development profiling (off by default).  Build with -DFRF_PROF, e.g.
//   FRF_PROF=-DFRF_PROF R CMD INSTALL --library=<scratch lib> .
// (src/Makevars passes $(FRF_PROF) to the preprocessor; it is empty normally.)
// Two tools, both compiled out by default:
//   - prof:: counters (growth): process-global relaxed atomics, read and reset by
//     cpp_prof_dump();
//   - Prof phase timers (fit / predict): each call prints one line of phase times
//     (seconds) to stderr.  Main thread only (REprintf).
#ifndef FRF_PROF_H
#define FRF_PROF_H

#ifdef FRF_PROF
#include <R_ext/Print.h>

#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>

namespace frf {
namespace prof {

enum Slot : int {
  T_CODES, T_BOOT, T_PAYLOAD, T_MTRY, T_GATHER, T_COUNTING, T_SORT_INS, T_SORT_STD,
  T_SORT_RADIX, T_SCAN_SORTED, T_SPLITVAL, T_PARTITION, T_LEAF, T_OOB, T_GROW_TOTAL,
  N_NODES, N_LEAVES, N_SEARCH, N_CONST, N_COUNTING, N_INS, N_STD, N_RADIX,
  RV_ALL, RV_COUNTING, RV_SORTED, SV_GAP_LOG2, SV_ADJ,
  // factor search (SPEC 11.4)
  T_FAC_GATHER, T_FAC_PREP, T_FAC_EXH, T_FAC_PCA, T_FAC_ORD, T_FAC_SPLIT, N_FAC_SEARCH,
  N_FAC_Q1, N_FAC_Q2, N_FAC_EXH, N_FAC_MASKS, N_FAC_PCA, N_FAC_ORD, RV_FAC, N_PCA_IT, N_PCA_P2, N_MASK_KPRES, T_FAC_SORT, N_SLOTS
};
constexpr int kBuckets = 24;  // node rows by floor(log2(m))
inline std::atomic<uint64_t> slot[N_SLOTS];
inline std::atomic<uint64_t> hist_nodes[kBuckets];
inline std::atomic<uint64_t> hist_search_ns[kBuckets];
inline std::atomic<uint64_t> hist_rowvar[kBuckets];
inline std::atomic<uint64_t> hist_payload_ns[kBuckets];    // payload ticks by node size
inline std::atomic<uint64_t> hist_payload_rows[kBuckets];  // payload rows by node size
inline std::atomic<uint64_t> hist_fac_ns[kBuckets];        // factor search ticks by node size
inline std::atomic<uint64_t> hist_fac_n[kBuckets];         // factor searches by node size
inline std::atomic<uint64_t> hist_exhq_ns[kBuckets];       // exhaustive ticks by q
inline std::atomic<uint64_t> hist_exhq_n[kBuckets];        // exhaustive searches by q
inline std::atomic<uint64_t> hist_pcaq_ns[kBuckets];       // PCA + ordered ticks by log2 q
inline std::atomic<uint64_t> hist_pcaq_n[kBuckets];        // PCA searches by log2 q

// Raw ticks: the aarch64 virtual counter (cheap) or steady_clock ns elsewhere.
// ticks_per_ns() converts; cpp_prof_dump reports seconds.
inline uint64_t now_ns() {
#if defined(__aarch64__)
  uint64_t v;
  __asm__ volatile("mrs %0, cntvct_el0" : "=r"(v));
  return v;
#else
  return static_cast<uint64_t>(std::chrono::duration_cast<std::chrono::nanoseconds>(
      std::chrono::steady_clock::now().time_since_epoch()).count());
#endif
}
inline double ticks_per_ns() {
#if defined(__aarch64__)
  uint64_t f;
  __asm__ volatile("mrs %0, cntfrq_el0" : "=r"(f));
  return static_cast<double>(f) / 1e9;
#else
  return 1.0;
#endif
}
inline int bucket(uint64_t m) {
  int b = 0;
  while (m > 1 && b < kBuckets - 1) { m >>= 1; ++b; }
  return b;
}
// A plain load + store, not fetch_add: an atomic read-modify-write costs tens of ns on
// the X925 and inflated small-node phases (the profile is read at 1 thread; with several
// workers some increments can be lost, which is fine for a dev profile).
inline void add(int s, uint64_t v) {
  slot[s].store(slot[s].load(std::memory_order_relaxed) + v, std::memory_order_relaxed);
}
inline void hadd(std::atomic<uint64_t>* h, int b, uint64_t v) {
  h[b].store(h[b].load(std::memory_order_relaxed) + v, std::memory_order_relaxed);
}

struct Timer {
  int s;
  uint64_t t0;
  explicit Timer(int s_) : s(s_), t0(now_ns()) {}
  ~Timer() { add(s, now_ns() - t0); }
};

}  // namespace prof
}  // namespace frf

#define PROF_CAT2(a, b) a##b
#define PROF_CAT(a, b) PROF_CAT2(a, b)
#define PROF_SCOPE(s) ::frf::prof::Timer PROF_CAT(prof_t_, __LINE__)(::frf::prof::s)
#define PROF_ADD(s, v) ::frf::prof::add(::frf::prof::s, static_cast<uint64_t>(v))
#define PROF_ONLY(x) x
#elif defined(FRF_PROF_PHASE)
// Phase timers only (FRF_PROF=-DFRF_PROF_PHASE): the per-call phase line, with growth
// compiled as in the default build.
#include <R_ext/Print.h>

#include <chrono>
#include <cstdio>
#define PROF_SCOPE(s)
#define PROF_ADD(s, v)
#define PROF_ONLY(x)
#endif

#if defined(FRF_PROF) || defined(FRF_PROF_PHASE)
namespace frf {
class Prof {
 public:
  explicit Prof(const char* call) : call_(call), t0_(clock::now()), last_(t0_) {}
  void mark(const char* phase) {
    const clock::time_point now = clock::now();
    if (len_ < static_cast<int>(sizeof buf_) - 64)
      len_ += std::snprintf(buf_ + len_, sizeof buf_ - len_, " %s=%.6f", phase,
                            std::chrono::duration<double>(now - last_).count());
    last_ = now;
  }
  void done() {
    REprintf("PROF %s%s total=%.6f\n", call_, buf_,
             std::chrono::duration<double>(clock::now() - t0_).count());
  }

 private:
  using clock = std::chrono::steady_clock;
  const char* call_;
  clock::time_point t0_, last_;
  char buf_[512] = {0};
  int len_ = 0;
};
}  // namespace frf
#define FRF_PROF_INIT(c) frf::Prof frf_prof_(c)
#define FRF_PROF_MARK(p) frf_prof_.mark(p)
#define FRF_PROF_DONE() frf_prof_.done()
#else
#define PROF_SCOPE(s)
#define PROF_ADD(s, v)
#define PROF_ONLY(x)
#define FRF_PROF_INIT(c) ((void)0)
#define FRF_PROF_MARK(p) ((void)0)
#define FRF_PROF_DONE() ((void)0)
#endif

#endif
