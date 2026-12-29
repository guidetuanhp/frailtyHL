## CRAN Update Submission: frailtyHL 2.4 (updating CRAN 2.3)

This submission updates `frailtyHL` from CRAN version `2.3` to `2.4`:

* **Maintainer change:** Maintainership is transferring from
  `Maengseok Noh <msnoh@pknu.ac.kr>` to `Tuan Anh Vu <guidetuanhp@gmail.com>`.
  The previous maintainer (`msnoh@pknu.ac.kr`) is aware of this transfer and will
  confirm the handover by email as required by CRAN policy.
* **Native C++17 / RcppEigen / OpenMP backend:** Replaces the pure-R iterative
  loops with 14 registered C++17 `.Call` routines (including `fhl_fit_jm_aft`
  and `fhl_fit_jm_aft_vs`; `LinkingTo: RcppEigen`, `Depends: R (>= 4.3.0)`,
  optional OpenMP with deterministic fallback and no compiler diagnostic pragmas
  or forbidden C/C++ entry points).
* **New features:** Bivariate log-normal AFT joint survival models (`jmfit()`
  with `RespDist = "AFT"` + `"AFT"`), penalized variable selection for joint AFT
  models (`jmfit.vs()` supporting LASSO, SCAD, and HL penalties), stratified Cox
  frailty models (`strata()` across Normal, Gamma, and AR(1) with Breslow
  baseline hazards), direct Fine-Gray subhazard cause selection (`failcode` /
  integer `subHazard`), multilevel AFT `HL(1,1)` (`mord = 1`), nested
  `(1 | g1/g2)` random effects, opt-in exact implicit profile/PREML derivatives
  (via `options(frailtyHL.exact.deriv = TRUE)`, defaulting to `FALSE` for
  backward compatibility with published monograph estimates), and complete S3
  `print` / `summary` / `print.summary` methods across all six model classes.
* **Bug fixes & validation:** Fixes the `2.3` `jmfit3` indexing bug, `varfixed = TRUE`
  numeric `RandCoef` handling, `AR1` `v_h` ordering on unsorted counting-process
  data, `p_value` tail cancellation in `mlmfit`/`jmfit`, `Hinv_u` in Gamma
  frailty, `hlike.frailty` LRT scaling and SPD projection, and adds strict
  input/design-rank validation across all estimators.
* **License update:** Updated `License` from `Unlimited` (in CRAN `2.3`) to
  standard OSI-approved `GPL (>= 2)`.

## Test environments

* Local Windows x86_64 (`x86_64-w64-mingw32`), R 4.6.1 (2026-06-24 ucrt), GCC 14.3.0, MiKTeX 25.12 (`R CMD check --as-cran` on `frailtyHL_2.4.tar.gz` with `OMP_THREAD_LIMIT=2`)

## R CMD check results

0 errors | 0 warnings | 3 notes:

* `checking CRAN incoming feasibility ... NOTE`:
  Maintainer change from `Maengseok Noh <msnoh@pknu.ac.kr>` to
  `Tuan Anh Vu <guidetuanhp@gmail.com>` (expected; previous maintainer will
  confirm via email). `DESCRIPTION` uses `Authors@R`.
* `checking top-level files ... NOTE`:
  `Files 'README.md' or 'NEWS.md' cannot be checked without 'pandoc' being installed.`
  (local Windows test machine does not have `pandoc` installed).
* `checking HTML version of manual ... NOTE`:
  `Skipping checking math rendering: package 'V8' unavailable`
  (local Windows test machine does not have `V8` installed).

All remaining checks pass `OK`, including:

* `checking pragmas in C/C++ headers and code ... OK` (`tools:::.check_pragmas`: 0)
* `checking compiled code ... OK` (0 compiler warnings from `frailtyHL` sources/headers)
* `checking examples ... OK` (`frailtyHL-package` 0.02s, `frailtyHL` 0.12s, `jmfit` 0.03s, `jmfit.vs` 0.06s)
* `checking tests ... [33s] OK` (13/13 test scripts pass; OpenMP capped at <= 2 threads via `OMP_THREAD_LIMIT=2`)
* `checking PDF version of manual ... OK` (19-page manual built cleanly via `R CMD Rd2pdf --batch --no-preview`)

## Reverse dependencies

`extrafrail` (on CRAN, `Suggests: frailtyHL`): public function signatures and
default monograph point estimates (`options(frailtyHL.exact.deriv = FALSE)` by
default) remain backward compatible with `frailtyHL 2.3`.
