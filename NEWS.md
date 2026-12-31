# frailtyHL 2.4

## Architecture and backend changes (updating CRAN 2.3)

* Replaced pure-R iterative solvers with a C++17 (`Depends: R (>= 4.3.0)`,
  `LinkingTo: RcppEigen`) native backend across 13 registered `.Call`
  entrypoints (`R_useDynamicSymbols(dll, FALSE)`), with optional OpenMP
  strip-parallelism and a single-threaded fallback that keeps results invariant
  to thread count.
* Implemented compressed `O(n + m)` survival risk-set sweeps, sparse CSR/CSC
  `[X, Z]` Gram and direct-trace operators, strict SPD Cholesky and Schur
  complement solvers, cancellation-free small-variance expansions for Gamma
  and AR(1) Laplace objectives, and 60-stage continued-fraction Mills-ratio
  evaluation for right-censored AFT models.

## New features and API changes

* Added `survival::coxph`-style `strata()` baseline hazard support in
  `frailtyHL()` across `"Normal"`, `"Gamma"`, and `"AR1"` frailty
  distributions, along with stratum-specific Breslow baseline hazards
  (`fit$baseline`).
* Added `failcode = 1` (and integer `subHazard` selection, such as
  `subHazard = TRUE, failcode = 2` or `subHazard = 2`) to `hlike.frailty()` so
  Fine-Gray subdistribution hazard frailty models can be fitted directly for
  any event cause `k in 1..m` without manual status recoding.
* Added bivariate log-normal accelerated failure time (AFT) joint models with
  a shared Gaussian cluster random effect (`jmfit()` with
  `RespDist = "AFT"` + `"AFT"`, calling `fhl_fit_jm_aft`, Hao et al., 2024).
  The fit object returns fixed effects (`F.Est`), dispersion estimates
  (`D.Est`), cluster random effects and standard errors (`V.Est`, `V.SE`), the
  implied correlation between latent log event times (`correlation`),
  h-likelihood and AIC values (`h.like`, `aic`), and KKT/boundary optimization
  diagnostics.
* Registered quiet-by-default `print.*`, `summary.*`, and `print.summary.*` S3
  methods for all five model classes (`frailtyHL`, `hlike`, `mlmfit`, `jmfit`,
  `frailty.vs`). Step-by-step console output during fitting can still be
  enabled via `options(frailtyHL.verbose = TRUE)`.
* Accepted nested `(1 | g1/g2)` slash terms in `frailtyHL()`, `mlmfit()`, and
  `jmfit()`.
* Added `options(frailtyHL.exact.deriv = TRUE)` support in `frailtyHL()`,
  `hlike.frailty()`, and `jmfit()`. The default `FALSE` preserves published
  Ha, Jeong & Lee (2017) monograph point estimates; setting `TRUE` enables
  exact implicit profile/PREML dispersion derivatives.
* Added `options(frailtyHL.ipcw.left = TRUE)` support in `hlike.frailty()`. The
  default `FALSE` preserves right-continuous `G(t)` IPCW weights, while `TRUE`
  selects left-continuous `G(t-)` for tie parity with `cmprsk::crr`.
* Added first-order Laplace `HL(1,1)` (`mord = 1`) estimation with a two-level
  Schur solver in `mlmfit()`.

## Bug fixes and validation

* `frailtyHL()`: fixed `varfixed = TRUE` dispersion tables to stay numeric
  `double` with `NA` standard errors instead of being coerced to character
  `"NULL"`; fixed `Gamma` `Hinv_u` and `mord = 0, dord = 2` `pAIC`/`rAIC`;
  fixed `AR1` `v_h` ordering and observation labels on unsorted left-truncated
  data and the Cox-limit `rho = 0`; implemented the exact tensor Wick
  fourth-order Laplace correction for `AR1` `dord = 2`; fixed
  `summary.frailtyHL()` confidence-interval column headers for arbitrary
  `conf.int`; rejected non-binary `Z` in `Gamma` `dord = 0 | 2` and non-finite
  values in `strata()`.
* `hlike.frailty()` and `CmpRsk()`: fixed `theta.pvalue` LRT scaling with the
  Breslow null Laplace correction and native `fhl_fit_subhazard_null`; added
  Riemannian Fisher-metric Levenberg-Marquardt updates with SPD projection;
  enforced sequential `1..m` cause codes in `CmpRsk()`; accepted
  `survival::cluster()` and `NA` rows via `na.omit`; tightened `order = 2`
  `uniroot` tolerance and exported `s_bv`, `Fh`, and `rAIC.sbv`; validated
  `inits` structure and guarded against singular null Cox Hessians.
* `mlmfit()`: fixed early stopping in 2-RE models so the CGD multilevel model
  converges to the joint fixed point; fixed `p_value` tail precision
  (`lower.tail = FALSE`); enforced `RespDist = "AFT"` validation.
* `jmfit()`: fixed the `v2.3` `jmfit3` parameter-indexing bug in three-submodel
  competing-risks joint models (where `S2` coefficients were overwritten when
  `p1 != p2`); enforced `RespDist = "FM"` on Cox survival submodels; fixed
  `jmfit_FM` post-loop synchronization and exported `h.like` and `aic`; fixed
  `p_value` tail precision.
* `frailty.vs()`: fixed HL penalty `wl_diag` at `beta_j = 0` and `tau = 2`;
  synchronized `(beta, v, alpha)` convergence and post-fit sandwich covariance;
  added 2-RE SPD backtracking and labeled correlated 2-RE dispersion output;
  corrected `man/frailty.vs.Rd` `tun1`/`tun2` documentation.
* Model framing and rank checks: added centered and scaled rank-deficiency
  checks across all estimators; fixed the `HGLMFactorList()` empty-bar guard
  and excluded random-effect grouping variables from `.` fixed-effect formula
  expansion.
* License and documentation: changed `License` from `Unlimited` to
  `GPL (>= 2)`, updated all `man/*.Rd` help pages, and added
  `inst/architecture.md` and `inst/ERRATA.md`.
