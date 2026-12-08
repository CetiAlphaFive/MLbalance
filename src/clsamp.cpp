// SPEC 31.1: ranger's class-wise sampling (bootstrapClassWise,
// bootstrapWithoutReplacementClassWise).  Reached only through Params::cls_ns or
// SampleSpec::cls_ns, so the default path never runs this code.
#include "fpcontract.h"  // first: see the header
#include "grow.h"

#include <algorithm>
#include <vector>

namespace frf {

void clsw_draw(const int* ycls, uint32_t n, uint32_t K, const uint32_t* ns, bool replace,
               uint64_t tk, uint32_t* w, std::vector<uint32_t>& off,
               std::vector<uint32_t>& rows) {
  // rows of each class in increasing row order (counting sort)
  off.assign(static_cast<size_t>(K) + 1, 0);
  for (uint32_t i = 0; i < n; ++i) ++off[static_cast<uint32_t>(ycls[i]) + 1];
  for (uint32_t k = 0; k < K; ++k) off[k + 1] += off[k];
  rows.resize(n);
  for (uint32_t i = 0; i < n; ++i) rows[off[static_cast<uint32_t>(ycls[i])]++] = i;
  for (uint32_t k = K; k-- > 0;) off[k + 1] = off[k];
  off[0] = 0;
  Stream s(boot_key(tk));
  for (uint32_t k = 0; k < K; ++k) {
    uint32_t* r = rows.data() + off[k];
    const uint32_t Nk = off[k + 1] - off[k], nk = ns[k];
    if (nk == 0 || Nk == 0) continue;  // R refuses nk > 0 with Nk = 0
    if (replace) {
      for (uint32_t q = 0; q < nk; ++q) ++w[r[s.bounded(Nk)]];
    } else {
      const uint32_t m = std::min(nk, Nk);
      for (uint32_t q = 0; q < m; ++q) {
        const uint32_t j = q + s.bounded(Nk - q);
        std::swap(r[q], r[j]);
        w[r[q]] = 1;
      }
    }
  }
}

}  // namespace frf
