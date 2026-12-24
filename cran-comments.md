## CRAN Update Submission: frailtyHL 2.4 (updating CRAN 2.3)

This submission updates `frailtyHL` from CRAN version `2.3` to `2.4`:

* **Maintainer change:** Maintainership is transferring from
  `Maengseok Noh <msnoh@pknu.ac.kr>` to `Tuan Anh Vu <guidetuanhp@gmail.com>`.
  The previous maintainer (`msnoh@pknu.ac.kr`) is aware of this transfer and will
  confirm the handover by email as required by CRAN policy.
* **Native C++17 / RcppEigen / OpenMP backend:** Replaces the pure-R iterative
  loops with 12 registered C++17 `.Call` routines (`LinkingTo: RcppEigen`,
  `Depends: R (>= 4.3.0)`, optional OpenMP with deterministic fallback and no
  compiler diagnostic pragmas or forbidden C/C++ entry points).
* **New features:** Stratified Cox frailty models (`strata()` across Normal,
  Gamma, and AR(1) with Breslow baseline hazards), direct Fine-Gray subhazard
  cause selection (`failcode` / integer `subHazard`), multilevel AFT `HL(1,1)`
  (`mord = 1`), nested `(1 | g1/g2)` random effects, opt-in exact implicit
  profile/PREML derivatives (via `options(frailtyHL.exact.deriv = TRUE)`,
  defaulting to `FALSE` for backward compatibility with published monograph
  estimates), and complete S3 `print` / `summary` / `print.summary` methods
  across all five model classes.
* **Bug fixes & validation:** Fixes the `2.3` `jmfit3` indexing bug, `varfixed = TRUE`
  numeric `RandCoef` handling, `AR1` `v_h` ordering on unsorted counting-process
  data, `p_value` tail cancellation in `mlmfit`/`jmfit`, `Hinv_u` in Gamma
  frailty, `hlike.frailty` LRT scaling and SPD projection, and adds strict
  input/design-rank validation across all estimators.
* **License update:** Updated `License` from `Unlimited` (in CRAN `2.3`) to
  standard OSI-approved `GPL (>= 2)`.

## Test environments

* Local Windows 10 x86_64 (build 19045), R 4.5.0 (2025-04-11 ucrt), Rtools45 GCC 14.3.0, TeX Live 2026 (`R CMD check --as-cran` on `frailtyHL_2.4.tar.gz`)

## R CMD check results

0 errors | 0 warnings | 1 note:

* `checking CRAN incoming feasibility ... NOTE`:
  1. Maintainer change from `Maengseok Noh <msnoh@pknu.ac.kr>` to
     `Tuan Anh Vu <guidetuanhp@gmail.com>` (expected; previous maintainer will
     confirm via email).
  2. `No Authors@R field in DESCRIPTION.` (`Author:` and `Maintainer:` are
     specified directly to preserve the CRAN `2.3` reference manual format).

All remaining checks pass `OK`, including:

* `checking pragmas in C/C++ headers and code ... OK` (`tools:::.check_pragmas`: 0)
* `checking compiled code ... OK`
* `checking examples ... OK`
* `checking tests ... [40s] OK` (11/11 test scripts pass; OpenMP tests capped at <= 2 threads under default CRAN checks)
* `checking PDF version of manual ... OK`
* `checking HTML version of manual ... OK`

## Reverse dependencies

`extrafrail` (on CRAN, `Suggests: frailtyHL`): public function signatures and
default monograph point estimates (`options(frailtyHL.exact.deriv = FALSE)` by
default) remain backward compatible with `frailtyHL 2.3`.
