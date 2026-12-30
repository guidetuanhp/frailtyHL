# frailtyHL 2.4

## Major Architecture and Performance Upgrades (updating CRAN 2.3)

* **Native C++17 / RcppEigen / OpenMP backend:**
  - Replaced pure-R iterative solvers with a unified C++17 (`Depends: R (>= 4.3.0)`,
    `LinkingTo: RcppEigen`) native backend over 15 registered `.Call` entrypoints
    (`R_useDynamicSymbols(dll, FALSE)`), with optional OpenMP strip-parallelism
    and safe single-threaded fallback (defaulting to deterministic thread-count
    invariant results).
  - Implemented compressed `O(n + m)` survival risk-set sweeps, sparse CSR/CSC
    `[X, Z]` Gram and direct-trace operators, strict SPD Cholesky and Schur
    complement solvers, cancellation-free small-variance expansions for Gamma
    and AR(1) Laplace objectives, and 60-stage continued-fraction Mills-ratio
    evaluation for right-censored AFT models.

## New Features and API Improvements

* **Stratified Cox frailty models (`strata()`):** Added full `survival::coxph`-style
  `strata()` baseline hazard support in `frailtyHL()` across `"Normal"`,
  `"Gamma"`, and `"AR1"` frailty distributions, together with stratum-specific
  Breslow baseline hazards (`fit$baseline`).
* **Direct subhazard cause selection (`failcode` / `subHazard`):** Added
  `failcode = 1` (and integer `subHazard` selection, e.g., `subHazard = TRUE,
  failcode = 2` or `subHazard = 2`) to `hlike.frailty()` so Fine-Gray
  subdistribution hazard frailty models can be fitted directly for any event
  cause `k in 1..m` without manual status recoding.
* **Bivariate AFT joint survival models (`jmfit`, `RespDist = "AFT"` + `"AFT"`):**
  Added bivariate log-normal accelerated failure time (AFT) joint models with a
  shared Gaussian cluster random effect (`fhl_fit_jm_aft`, Hao et al., 2024),
  returning fixed effects (`F.Est`), dispersion estimates (`D.Est`), cluster
  random effects and standard errors (`V.Est`, `V.SE`), implied latent
  log-event-time correlation (`correlation`), h-likelihood/AIC (`h.like`,
  `aic`), and KKT/boundary optimization diagnostics.
* **Penalized variable selection for joint AFT models (`jmfit.vs`):** Added
  `jmfit.vs()` (`fhl_fit_jm_aft_vs`, Hao & Ha, 2026) implementing `"LASSO"`,
  `"SCAD"`, and `"HL"` variable selection for bivariate AFT joint models with
  h-likelihood BIC tuning, sandwich covariance (`cov.beta`), optional predictor
  standardization with original-scale back-transformation (`standardize = TRUE`),
  configurable intercept penalization (`penalize.intercept`), and automatic
  LASSO warm-starting for nonconvex penalties (`init = "auto"`).
* **Penalized variable selection for univariate and multilevel AFT models (`mlmfit.vs`):**
  Added `mlmfit.vs()` (`fhl_fit_aft_vs`, Park & Ha, 2019) implementing `"LASSO"`,
  `"SCAD"`, and `"HL"` variable selection for 1-RE and 2-RE (nested and crossed)
  log-normal AFT random-effect models with h-likelihood BIC tuning, sandwich
  covariance (`cov.beta`), optional predictor standardization (`standardize`),
  and configurable intercept penalization (`penalize.intercept`).
* **S3 `print` and `summary` methods:** Registered complete, quiet-by-default
  `print.*`, `summary.*`, and `print.summary.*` S3 methods for all seven model
  classes (`frailtyHL`, `hlike`, `mlmfit`, `mlmfit.vs`, `jmfit`, `jmfit.vs`, `frailty.vs`).
  Legacy step-by-step console output during fitting can still be enabled via
  `options(frailtyHL.verbose = TRUE)`.
* **Nested random-effect terms:** Accepted nested `(1 | g1/g2)` slash terms
  across `frailtyHL()`, `mlmfit()`, and `jmfit()`.
* **Opt-in exact derivatives and Fine-Gray tie handling:**
  - Added `options(frailtyHL.exact.deriv = TRUE)` support in `frailtyHL()`,
    `hlike.frailty()`, and `jmfit()` (default `FALSE` preserves published Ha,
    Jeong & Lee 2017 monograph point estimates; `TRUE` enables exact implicit
    profile/PREML dispersion derivatives).
  - Added `ipcw.left = FALSE` to `hlike.frailty()` (`FALSE` preserves
    right-continuous `G(t)` IPCW weights; `TRUE` selects left-continuous
    `G(t-)` for exact tie parity with `cmprsk::crr`).
* **Multilevel AFT `HL(1,1)` (`mord = 1`):** Added first-order Laplace
  `HL(1,1)` estimation with a two-level Schur solver in `mlmfit()`.

## Validation, Correctness, and Bug Fixes

* **Cox frailty (`frailtyHL`):** Fixed `varfixed = TRUE` dispersion table to
  stay numeric `double` with `NA` standard errors (no longer coerced to
  character `"NULL"`); fixed `Gamma` `Hinv_u` and `mord = 0, dord = 2`
  `pAIC`/`rAIC`; fixed `AR1` `v_h` ordering and observation labels on unsorted
  left-truncated data and Cox-limit `rho = 0`; implemented exact tensor Wick
  fourth-order Laplace correction for `AR1` `dord = 2`; fixed `summary.frailtyHL()`
  confidence-interval column headers for arbitrary `conf.int`; rejected
  non-binary `Z` in `Gamma` `dord = 0 | 2` and non-finite values in `strata()`.
* **Competing risks (`hlike.frailty`, `CmpRsk`):** Fixed `theta.pvalue` LRT
  scaling with Breslow null Laplace correction and native `fhl_fit_subhazard_null`;
  added Riemannian Fisher-metric Levenberg-Marquardt with SPD projection;
  enforced sequential `1..m` cause codes in `CmpRsk()`; accepted
  `survival::cluster()` and `NA` rows via `na.omit`; improved `order = 2`
  `uniroot` tolerance and exported `s_bv`, `Fh`, and `rAIC.sbv`; validated
  `inits` structure and guarded against singular null Cox Hessians.
* **Multilevel AFT (`mlmfit`):** Fixed early stopping in 2-RE `mlmfit` (CGD
  multilevel model now converges to the exact joint fixed point); fixed
  `p_value` tail precision (`lower.tail = FALSE`); enforced strict
  `RespDist = "AFT"` validation.
* **Joint models (`jmfit`):** Fixed the `v2.3` `jmfit3` parameter-indexing bug
  in three-submodel competing-risks joint models (where `S2` coefficients were
  corrupted when `p1 != p2`); enforced `RespDist = "FM"` on Cox survival
  submodels; fixed `jmfit_FM` post-loop synchronization and exported `h.like`
  and `aic`; fixed `p_value` tail precision.
* **Variable selection (`frailty.vs`):** Fixed HL penalty `wl_diag` at
  `beta_j = 0` and `tau = 2`; synchronized `(beta, v, alpha)` convergence and
  post-fit sandwich covariance; added 2-RE SPD backtracking and labeled
  correlated 2-RE dispersion output; corrected `man/frailty.vs.Rd` `tun1`/`tun2`
  documentation.
* **Model framing & rank checks:** Added centered/scaled rank-deficiency checks
  across all estimators; fixed `HGLMFactorList()` empty-bar guard and excluded
  random-effect grouping variables from `.` fixed-effect formula expansion.
* **License & documentation:** Updated `License` from `Unlimited` to
  `GPL (>= 2)`, updated all `man/*.Rd` documentation, and added
  `inst/architecture.md` and `inst/ERRATA.md`.
