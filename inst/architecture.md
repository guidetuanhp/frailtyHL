# frailtyHL architecture and mathematical specification

Each estimator in `frailtyHL` validates inputs and builds model frames once in
R before calling a C++17 `.Call` entrypoint backed by `RcppEigen` and optional
OpenMP parallelism.

## Statistical quantities

For observation `i`, the survival data are `(T_i, delta_i, x_i, g_i)` (or
`(L_i, T_i, delta_i, x_i, g_i)` for left-truncated data), with `delta_i = 1` for
an observed event and `delta_i = 0` for right censoring.

Let `eta_i = x_i' beta + z_i' v`, `w_i = exp(eta_i)`, and let `t_k` denote
distinct observed nonzero event times with `d_k` events at `t_k`. Define:

    R_k = sum_{i: L_i < t_k <= T_i} w_i,
    Delta Lambda_0(t_k) = d_k / R_k,
    ell_profile = sum_i delta_i eta_i - sum_k d_k log(R_k).

For Gamma frailty (`u_j = exp(v_j)`), log-normal frailty (`v_j ~ N(0, alpha)`),
AR(1) frailty (`v | rho ~ N(0, alpha * A_rho)`), competing risks
(`hlike.frailty`), multilevel AFT (`mlmfit` with `HL(0,1)` and `HL(1,1)`), joint
models (`jmfit`, including bivariate AFT joint models), and penalized Cox
variable selection (`frailty.vs`), R prepares the sparse random-effect design
and compressed risk-set descriptors before dispatching to the native C++ solver.

## Linear algebra specification

Symmetric `(beta, v)` h-likelihood Hessians `H`, random-effect blocks `H_zz`,
Schur complements `S`, penalized `(beta, v)` systems, and unclipped
`logdet_spd` evaluations enforce strict positive definiteness via Eigen `LLT`
and blocked Cholesky or Schur solvers in `fhl_linalg.cpp` and `fhl_pcg.h`.

Eigen LU (`PartialPivLU`) and SVD (`JacobiSVD`) routines are used only where
the target operator is non-symmetric or indefinite: bounded SVD when explicit
singular-value bounds are requested in `AR1`, general LU for the asymmetric
fixed-effect and dispersion system in Gamma `dord = 0`, general LU for the
negative-definite `3x3` dispersion Hessian in correlated 2-RE variable
selection (guarded by a Cholesky SPD check on `S0`), post-fit `u`-scale `Hu`
in Gamma frailty, and multi-RE post-fit dispersion observed information at
zero-variance boundaries.

## Native modules (`src/`, 13 registered `.Call` entrypoints)

| Module | Responsibility and exported `.Call` routines |
|---|---|
| `fhl_init.cpp` / `fhl_native_api_cpp.h` | Registers the 13 `.Call` entrypoints with `R_useDynamicSymbols(dll, FALSE)` |
| `fhl_core_cpp.h` / `fhl_eigen.h` / `fhl_omp_compat.h` | R C API headers, `RcppEigen` configuration (`EIGEN_DONT_PARALLELIZE`), and portable OpenMP compatibility macros/stubs |
| `fhl_linalg_cpp.h` / `fhl_linalg.cpp` / `fhl_pcg.h` | Compressed `O(n+m)` risk-set operators, strip-parallel sparse `[X, Z]` CSR/CSC Gram and direct trace kernels, strict SPD Cholesky, PCG, and Schur-complement solvers |
| `fhl_cox_gamma.cpp` | Gamma Cox frailty (1-RE, Multi-RE, LTRC, stratified, `p >= 0`): `fhl_fit_cox_gamma` |
| `fhl_cox_normal.cpp` | Log-normal Cox frailty (1-RE, Multi-RE, LTRC, stratified, `p >= 0`): `fhl_fit_cox_normal` |
| `fhl_cox_ar1.cpp` | AR(1) Cox frailty with `O(n)` tridiagonal precision (including stratified baseline hazards): `fhl_fit_cox_ar1` |
| `fhl_competing_risks.cpp` | Competing risks (`CmpRsk` / `hlike.frailty`): `fhl_fit_competing_risks`, `fhl_fit_subhazard_null` |
| `fhl_aft_common.h` | Shared AFT math primitives in `namespace fhl::aft` (`mills_jet`, `log_surv_norm`, QR preconditioning, finite checks) |
| `fhl_aft.cpp` | Multilevel AFT mixed models (`mlmfit`, `HL(0,1)` and `HL(1,1)`): `fhl_fit_aft_1re`, `fhl_fit_aft_2re` |
| `fhl_jm_aft.cpp` | Bivariate AFT joint models (`jmfit_AFT`): `fhl_fit_jm_aft` |
| `fhl_joint_model.cpp` | Joint longitudinal-survival and bivariate frailty (`jmfit`): `fhl_fit_jm_cox1`, `fhl_fit_jm_cox2`, `fhl_fit_jm_frailty` |
| `fhl_var_select.cpp` | Penalized Cox variable selection (`frailty.vs`, native grid search): `fhl_fit_vs_1re`, `fhl_fit_vs_2re` |

## R modules (`R/`, 11 files)

* `R/frailtyHL.R`: public `frailtyHL()`, `print.frailtyHL()`, `summary.frailtyHL()`, `print.summary.frailtyHL()`, `fhl_validate_frailtyhl_args()`, `fhl_prepare_cox_data()`, `fhl_format_cox_result()`, `.onUnload`.
* `R/frailtyHL_frames.R`: `FrailtyFrames()`, `fhl_build_risk_set()`, `fhl_make_data()`, `design_frailtyHL()`, `HGLMFrames()`, `HGLMFactorList()`, `design_hglm()`, and mixed-model random-effect formula parsers.
* `R/cox_gamma.R`, `R/cox_normal.R`, `R/cox_ar1.R`: native runners for Gamma, Normal, and AR(1) Cox frailty models.
* `R/competing_risks.R`: `CmpRsk()`, `hlike.frailty()`, `print.hlike()`, `summary.hlike()`, `print.summary.hlike()`.
* `R/aft_mixed.R`: `mlmfit()`, `mlmfit1()`, `mlmfit2()`, `fhl_mlm_prepare()`, and S3 `print`/`summary` methods.
* `R/joint_model.R`: `jointmodeling()`, `jmfit()`, `jmfit2()`, `jmfit3()`, `jmfit_FM()`, `jmfit_AFT()`, and S3 `print`/`summary` methods.
* `R/var_select.R`, `R/var_select_1re.R`, `R/var_select_2re.R`: `frailty.vs()`, `frailty1.vs()`, `frailty2.vs()`, validators, and S3 `print`/`summary` methods.
