#include "fpcontract.h"  // first: see the header
#include "codes.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <type_traits>

namespace frf {

namespace {

// Order-preserving map from a finite double to uint64 (as unsigned integers, keys sort
// like the values).  -0 is mapped like +0, so equal values have equal keys.
inline uint64_t order_key(double v) {
  if (v == 0.0) v = 0.0;
  uint64_t b;
  std::memcpy(&b, &v, sizeof b);
  return (b >> 63) != 0 ? ~b : (b | (uint64_t{1} << 63));
}

// Worker scratch for one column: keys and rows of the non-missing values, sorted
// together by key; the missing rows apart.
struct SortScratch {
  std::vector<uint64_t> k, k2;
  std::vector<uint32_t> r, r2, r3;
  std::vector<uint32_t> hist;
  std::vector<uint32_t> na;  // rows with a missing value, ascending
};

// Sorts the column's (key, row) pairs by key: LSD radix (11-bit digits, digits that
// are equal for all keys skipped) above kRadixMin rows, std::sort below.  The row
// order within equal keys does not matter to the caller.
constexpr size_t kRadixMin = 256;
constexpr int kDigitBits = 11, kPasses = 6;  // 6 x 11 >= 64
constexpr size_t kBuckets = size_t{1} << kDigitBits;

void sort_column(const double* xj, size_t n_all, SortScratch& s) {
  s.k.resize(n_all);
  s.r.resize(n_all);
  s.na.clear();
  size_t n = 0;  // non-missing values
  for (size_t i = 0; i < n_all; ++i) {
    const double v = xj[i];
    if (v != v) {  // NaN (R's NA_real_ is a NaN): missing
      s.na.push_back(static_cast<uint32_t>(i));
      continue;
    }
    s.k[n] = order_key(v);
    s.r[n] = static_cast<uint32_t>(i);
    ++n;
  }
  s.k.resize(n);
  s.r.resize(n);
  if (n < kRadixMin && s.na.empty()) {
    // small, complete: positions are rows; sort them by key (ties by row), then permute
    // the keys
    std::sort(s.r.begin(), s.r.end(), [&](uint32_t a, uint32_t b) {
      return s.k[a] < s.k[b] || (s.k[a] == s.k[b] && a < b);
    });
    s.k2.resize(n);
    for (size_t q = 0; q < n; ++q) s.k2[q] = s.k[s.r[q]];
    s.k.swap(s.k2);
    return;
  }
  if (n < kRadixMin) {
    // small, with missing values: sort positions by key (ties by position, i.e. by row: rows ascend), then
    // permute the keys and rows
    std::vector<uint32_t>& idx = s.r2;
    idx.resize(n);
    for (size_t q = 0; q < n; ++q) idx[q] = static_cast<uint32_t>(q);
    std::sort(idx.begin(), idx.end(), [&](uint32_t a, uint32_t b) {
      return s.k[a] < s.k[b] || (s.k[a] == s.k[b] && a < b);
    });
    s.k2.resize(n);
    s.r3.resize(n);
    for (size_t q = 0; q < n; ++q) {
      s.k2[q] = s.k[idx[q]];
      s.r3[q] = s.r[idx[q]];
    }
    s.k.swap(s.k2);
    s.r.swap(s.r3);
    return;
  }
  s.k2.resize(n);
  s.r2.resize(n);
  s.hist.assign(kBuckets * kPasses, 0);
  uint32_t* h = s.hist.data();
  for (size_t i = 0; i < n; ++i) {
    const uint64_t key = s.k[i];
    for (int d = 0; d < kPasses; ++d) ++h[d * kBuckets + ((key >> (d * kDigitBits)) & (kBuckets - 1))];
  }
  for (int d = 0; d < kPasses; ++d) {
    uint32_t* hd = h + d * kBuckets;
    const size_t first = (s.k[0] >> (d * kDigitBits)) & (kBuckets - 1);
    if (hd[first] == n) continue;  // every key has this digit: the pass is the identity
    uint32_t sum = 0;
    for (size_t b = 0; b < kBuckets; ++b) {
      const uint32_t c = hd[b];
      hd[b] = sum;
      sum += c;
    }
    const uint64_t* kin = s.k.data();
    const uint32_t* rin = s.r.data();
    uint64_t* kout = s.k2.data();
    uint32_t* rout = s.r2.data();
    for (size_t i = 0; i < n; ++i) {
      const uint64_t key = kin[i];
      const uint32_t pos = hd[(key >> (d * kDigitBits)) & (kBuckets - 1)]++;
      kout[pos] = key;
      rout[pos] = rin[i];
    }
    s.k.swap(s.k2);
    s.r.swap(s.r2);
  }
}

// Per-column result of phase A: the code of every row, held in a width that fits any
// column of n rows (codes < n), until phase B narrows it into the matrix.
struct ColumnPlan {
  std::vector<uint16_t> c16;  // n < 65536
  std::vector<uint32_t> c32;  // otherwise
};

template <class T>
void assign_observed(const double* xj, size_t n, uint32_t max_bins, const SortScratch& s,
                     std::vector<T>& codes, std::vector<double>& lo, std::vector<double>& hi) {
  lo.clear();
  hi.clear();
  const uint64_t* k = s.k.data();
  const uint32_t* r = s.r.data();
  // Distinct values: runs of equal keys.  Count them first (binned mode needs U).
  size_t U = n ? 1 : 0;
  for (size_t q = 1; q < n; ++q) U += k[q] != k[q - 1];
  const bool binned = max_bins != 0 && U > max_bins;
  if (!binned) {
    lo.reserve(U);
    uint32_t code = 0;
    for (size_t q = 0; q < n; ++q) {
      if (q > 0 && k[q] != k[q - 1]) ++code;
      if (lo.size() == code) lo.push_back(xj[r[q]]);
      codes[r[q]] = static_cast<T>(code);
    }
    hi = lo;
    return;
  }
  // Binned (SPEC 2): raw bin of distinct value u = ceil(C(u) * B / n) - 1 with C(u) the
  // number of values <= u, in 64-bit unsigned integers; surviving bins renumbered from 0.
  const uint64_t B = max_bins, nn = n;
  uint64_t prev_raw = ~uint64_t{0};
  uint32_t bin = 0;
  size_t q = 0;
  while (q < n) {
    size_t e = q + 1;
    while (e < n && k[e] == k[q]) ++e;
    const double u = xj[r[q]];
    const uint64_t raw = (static_cast<uint64_t>(e) * B + nn - 1) / nn - 1;
    if (q == 0) {
      lo.push_back(u);
      hi.push_back(u);
    } else if (raw != prev_raw) {
      ++bin;
      lo.push_back(u);
      hi.push_back(u);
    } else {
      hi.back() = u;
    }
    prev_raw = raw;
    for (size_t t = q; t < e; ++t) codes[r[t]] = static_cast<T>(bin);
    q = e;
  }
}

// Codes of the n_obs non-missing values (s.k / s.r, sorted), then the NA code (the
// number of codes) for the missing rows.  Binned mode counts n_obs (SPEC 11.2).
template <class T>
void assign_codes(const double* xj, size_t n_all, uint32_t max_bins, const SortScratch& s,
                  std::vector<T>& codes, std::vector<double>& lo, std::vector<double>& hi) {
  codes.resize(n_all);
  assign_observed(xj, s.k.size(), max_bins, s, codes, lo, hi);
  const T na = static_cast<T>(hi.size());
  for (uint32_t i : s.na) codes[i] = na;
}

template <class C, class T>
void narrow(const std::vector<T>& src, C* out) {
  for (size_t i = 0; i < src.size(); ++i) out[i] = static_cast<C>(src[i]);
}

}  // namespace

bool build_codes(const double* x, size_t n, size_t p, uint32_t max_bins, int n_threads,
                 PollFn poll, CodeMatrix& cm, const int* fac_k) {
  cm = CodeMatrix();
  cm.n = n;
  cm.p = p;
  cm.width.resize(p);
  cm.offset.resize(p);
  cm.n_codes.resize(p);
  cm.has_na.assign(p, 0);
  cm.is_factor.assign(p, 0);
  if (fac_k != nullptr)
    for (size_t j = 0; j < p; ++j) {
      cm.is_factor[j] = fac_k[j] >= 0;
      cm.any_factor = cm.any_factor || fac_k[j] >= 0;
    }
  cm.lo.resize(p);
  cm.hi.resize(p);
  std::vector<ColumnPlan> plans(p);
  std::atomic<bool> stop{false};
  const bool wide = n >= 65536;
  // Rough work estimates (ns) for plan_workers: radix sort + one walk; then a copy.
  const double work_a = 30.0 * static_cast<double>(n) * static_cast<double>(p),
               work_b = 1.0 * static_cast<double>(n) * static_cast<double>(p);

  // Phase A: sort each column once; codes (exact or binned) and code edges.
  bool interrupted = parallel_items(
      p, n_threads, stop, poll, [](int) { return SortScratch(); },
      [&](SortScratch& s, uint64_t j) {
        const double* xj = x + j * n;
        if (cm.is_factor[j]) {  // SPEC 11.2: level index, no sort; codes written in phase B
          bool na = false;
          for (size_t i = 0; i < n; ++i) na = na || xj[i] != xj[i];
          cm.has_na[j] = na;
          return;
        }
        sort_column(xj, n, s);
        cm.has_na[j] = !s.na.empty();
        if (wide)
          assign_codes(xj, n, max_bins, s, plans[j].c32, cm.lo[j], cm.hi[j]);
        else
          assign_codes(xj, n, max_bins, s, plans[j].c16, cm.lo[j], cm.hi[j]);
      },
      work_a);
  if (interrupted) return false;

  // Widths and buffer layout (main thread).
  size_t c8 = 0, c16 = 0, c32 = 0;
  for (size_t j = 0; j < p; ++j) {
    const uint32_t nc = cm.is_factor[j] ? static_cast<uint32_t>(fac_k[j])
                                        : static_cast<uint32_t>(cm.hi[j].size());
    cm.n_codes[j] = nc;
    cm.any_na = cm.any_na || cm.has_na[j] != 0;
    cm.max_codes = std::max(cm.max_codes, nc);
    const uint8_t w = code_width(nc);
    cm.width[j] = w;
    size_t& c = w == 1 ? c8 : (w == 2 ? c16 : c32);
    cm.offset[j] = c * n;
    ++c;
  }
  cm.buf8.resize(c8 * n);
  cm.buf16.resize(c16 * n);
  cm.buf32.resize(c32 * n);

  // Phase B: narrow each column's codes into its slice.
  interrupted = parallel_items(
      p, n_threads, stop, poll, [](int) { return 0; },
      [&](int&, uint64_t j) {
        if (cm.is_factor[j]) {
          const double* xj = x + j * n;
          const uint32_t k = cm.n_codes[j];
          const auto fill = [&](auto* out) {
            using C = std::remove_pointer_t<decltype(out)>;
            for (size_t i = 0; i < n; ++i)
              out[i] = static_cast<C>(xj[i] != xj[i] ? k : static_cast<uint32_t>(xj[i]));
          };
          switch (cm.width[j]) {
            case 1: fill(cm.buf8.data() + cm.offset[j]); break;
            case 2: fill(cm.buf16.data() + cm.offset[j]); break;
            default: fill(cm.buf32.data() + cm.offset[j]); break;
          }
          return;
        }
        ColumnPlan& pl = plans[j];
        switch (cm.width[j]) {
          case 1:
            if (wide) narrow(pl.c32, cm.buf8.data() + cm.offset[j]);
            else narrow(pl.c16, cm.buf8.data() + cm.offset[j]);
            break;
          case 2:
            if (wide) narrow(pl.c32, cm.buf16.data() + cm.offset[j]);
            else narrow(pl.c16, cm.buf16.data() + cm.offset[j]);
            break;
          default:
            narrow(pl.c32, cm.buf32.data() + cm.offset[j]);
            break;
        }
        pl = ColumnPlan();  // free early
      },
      work_b);
  return !interrupted;
}

}  // namespace frf
