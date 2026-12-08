# The frf forest engine in MLbalance

`balance()` estimates treatment effects with a causal forest. The causal forest and its
average treatment effect come from the [frf](https://github.com/CetiAlphaFive/frf)
package, and MLbalance carries its own copy of them: roadrunner, which supplies every
other fitter, holds no causal code.

A causal forest grown here is identical, bit for bit, to the one `frf::causal_frf()` grows
from the same arguments at the commit in `UPSTREAM`.

## Layout

| Where | What |
|---|---|
| `src/*.cpp`, `src/*.h` | frf's engine sources (`[shared]` and `[causal]` in frf's `tools/dev/nocausal_manifest.txt`), byte-identical |
| `src/vendor/` | the cpp11 headers, unchanged |
| `src/cpp11.cpp` | frf's registration glue with the package name changed (`_frf_cpp_*` to `_MLbalance_cpp_*`) |
| `R/frf_engine.R` | generated: the frf R functions the causal forest needs, inside one private environment, `.frf` |
| `R/causal.R` | hand-written: `.causal_forest()`, `.average_treatment_effect()` and the `print` and `predict` methods for class `causal_frf` |
| `dev/frf-engine/UPSTREAM` | the frf commit the copy was taken from |

The engine is built with C++17. It is written against cpp11, whose headers are needed at
compile time only: the cpp11 0.5.5 headers frf builds against are copied unchanged into
`src/vendor/`, with cpp11's MIT licence, so cpp11 is not a dependency (and devtools does
not try to regenerate the glue). To refresh them, copy `inst/include/cpp11.hpp` and
`inst/include/cpp11/` of that cpp11 version into `src/vendor/`. Each
engine source includes `fpcontract.h` first, which turns off fused multiply-add for that
file; results depend on it. The code stays in `namespace frf`.

## The R side

`sync.R` starts from `causal_frf`, `average_treatment_effect`, `predict.causal_frf` and
`print.causal_frf`, follows every frf function they name (and every S3 method of a generic
they name), and writes those functions verbatim into `R/frf_engine.R`. Two things differ
from frf's text:

- the native symbols are `_MLbalance_cpp_*` instead of `_frf_cpp_*`;
- three helpers that reach optional packages are replaced by functions that stop:
  `grf_forward` (grf forests), `densify` (sparse matrices, Matrix) and `ruf_surv`
  (survival forests, survival). `balance()` reaches none of them.

The functions live in the environment `.frf`, not at the top level of the namespace. This
matters: frf's `predict.frf`, `print.frf` and the other methods for class `frf` must not be
visible to the rest of MLbalance, because roadrunner's forests have the same class and
S3 dispatch looks in the caller's environment before the method registry. With the copy
inside `.frf`, a `predict()` on a roadrunner forest in `fastcpt()` reaches roadrunner's
method. Only the two methods for class `causal_frf`, which roadrunner does not have, are
registered.

## Re-syncing

From the package root:

```sh
Rscript dev/frf-engine/sync.R <path to an frf git checkout> <commit>
```

The script exports the commit with `git archive`, replaces the C++ sources, rewrites
`src/cpp11.cpp` and `R/frf_engine.R`, and records the commit in `UPSTREAM`. Then run
`devtools::document()`, rebuild, and run the tests. Use the same frf commit as roadrunner
(`dev/frf/UPSTREAM` in roadrunner).

Never edit the copied sources or `R/frf_engine.R` here. A fix to the engine goes into frf
first and comes back with a re-sync.
