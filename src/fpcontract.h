// No floating-point contraction (a*b + c fused into one FMA instruction). GCC fuses by
// default on arm64 and with -march flags that enable FMA; clang fuses within
// expressions. Fusing changes the last bits of split scores and leaf values, so builds
// would differ by platform. A -ffp-contract=off flag in Makevars is non-portable for R
// CMD check, so each translation unit includes this header first, before any other.
#ifndef FRF_FPCONTRACT_H
#define FRF_FPCONTRACT_H
#if defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif
#endif
