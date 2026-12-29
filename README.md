# frailtyHL

<!-- badges: start -->
[![R-CMD-check](https://github.com/guidetuanhp/frailtyHL/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/guidetuanhp/frailtyHL/actions/workflows/R-CMD-check.yaml)
[![CRAN status](https://www.r-pkg.org/badges/version/frailtyHL)](https://CRAN.R-project.org/package=frailtyHL)
[![License: GPL (>= 2)](https://img.shields.io/badge/License-GPL%20(%3E%3D%202)-blue.svg)](https://www.gnu.org/licenses/old-licenses/gpl-2.0.en.html)
<!-- badges: end -->

Implements h-likelihood estimation procedures for general random-effects (frailty)
survival models, including competing-risk models, joint models, and accelerated
failure time (AFT) models, with a unified C++17/OpenMP numerical backend:

- **Cox Frailty Models (`frailtyHL`)**:
  - Gamma frailty (single & multiple random effects, right-censored, left-truncated & stratified): `fhl_fit_cox_gamma`
  - Log-normal frailty (single & multiple random effects, right-censored, left-truncated & stratified): `fhl_fit_cox_normal`
  - AR(1) frailty (tridiagonal precision, including stratified baseline hazards): `fhl_fit_cox_ar1`
- **Competing Risks (`CmpRsk`, `hlike.frailty`)**: `fhl_fit_competing_risks`
- **Multilevel AFT Mixed Models (`mlmfit`, `HL(0,1)` & `HL(1,1)`)**: `fhl_fit_aft_1re`, `fhl_fit_aft_2re`
- **Joint Longitudinal-Survival & Bivariate Frailty/AFT Models (`jointmodeling`, `jmfit`)**: `fhl_fit_jm_cox1`, `fhl_fit_jm_cox2`, `fhl_fit_jm_frailty`, `fhl_fit_jm_aft`
- **Penalized Variable Selection (`frailty.vs`, `jmfit.vs` -- LASSO, SCAD, HL)**: `fhl_fit_vs_1re`, `fhl_fit_vs_2re`, `fhl_fit_jm_aft_vs`

See [`inst/architecture.md`](inst/architecture.md) for mathematical formulations,
linear-algebra invariants, and native module organization.

## Installation

Install the released version from CRAN:

```r
install.packages("frailtyHL")
```

## Quick Start

```r
library(frailtyHL)
data(kidney, package = "frailtyHL")

fit <- frailtyHL(
  Surv(time, status) ~ sex + age + (1 | id),
  data = kidney,
  RandDist = "Normal",
  mord = 0,
  dord = 1
)
summary(fit)
```

### Stratified Cox Frailty Models (`strata()`)

Stratified baseline hazards $\lambda_{0j}(t)$ follow the standard `survival::coxph`
`strata()` formula syntax across `"Normal"`, `"Gamma"`, and `"AR1"` frailty models.
For recurrent-event data (such as `kidney`, with 1st and 2nd infections per patient `id`),
create an explicit event-order factor first. Default `Maxiter` and `convergence`
tolerances can be tightened (e.g., `Maxiter = 500, convergence = 1e-8`) if stricter
precision is needed:

```r
library(frailtyHL)
data(kidney, package = "frailtyHL")

dat <- kidney
dat$event <- factor(ave(seq_len(nrow(dat)), dat$id, FUN = seq_along))

# 1. Standard (unstratified) log-normal shared frailty, HL(0,1)
fit_ln <- frailtyHL(
  Surv(time, status) ~ age + sex + (1 | id),
  data = dat, RandDist = "Normal", mord = 0, dord = 1
)
summary(fit_ln)

# 2. Stratified log-normal frailty (stratum-specific baseline hazards, common beta)
fit_common_01 <- frailtyHL(
  Surv(time, status) ~ age + sex + strata(event) + (1 | id),
  data = dat, RandDist = "Normal", mord = 0, dord = 1
)
summary(fit_common_01)
head(fit_common_01$baseline)

fit_common_11 <- frailtyHL(
  Surv(time, status) ~ age + sex + strata(event) + (1 | id),
  data = dat, RandDist = "Normal", mord = 1, dord = 1
)
summary(fit_common_11)

# 3. Stratified log-normal frailty (stratum-specific baseline hazards and beta_j)
# Note: `event` must be a factor (or use `(age + sex):strata(event)`).
fit_specific_01 <- frailtyHL(
  Surv(time, status) ~ age:event + sex:event + strata(event) + (1 | id),
  data = dat, RandDist = "Normal", mord = 0, dord = 1
)
s_spec <- summary(fit_specific_01)
s_spec
s_spec$conf.int
head(s_spec$frailty)
head(fit_specific_01$baseline)

# 4. Stratified Gamma frailty (stratum-specific baseline hazards and beta_j)
fit_specific_gamma <- frailtyHL(
  Surv(time, status) ~ age:event + sex:event + strata(event) + (1 | id),
  data = dat, RandDist = "Gamma", mord = 0, dord = 1
)
summary(fit_specific_gamma)
```

For datasets with sparse higher-order recurrences (e.g., `cgd`), cap the event-order
stratum explicitly before fitting:
`dat$event <- factor(pmin(ave(seq_len(nrow(dat)), dat$id, FUN = seq_along), 2L), labels = c("1", "2+"))`.

### Subhazard Competing-Risks Frailty Models (`failcode = 1` / `failcode = 2`)

For Fine-Gray subdistribution hazard frailty models (`subHazard = TRUE`), specify
`failcode = 1` (default) for Type 1 or `failcode = 2` (or `subHazard = 2`) for
Type 2 directly without manual status recoding:

```r
data(test, package = "frailtyHL")
q <- length(unique(test$id))
inits_sh <- list(beta = c(0, 0), theta = 0.05, v = rep(0, q))

# Subhazard Frailty (Type 1)
SHFM1 <- hlike.frailty(
  CmpRsk(time, status) ~ x1 + x2 + cluster(id),
  data = test, inits = inits_sh,
  order = 1, frailty.cov = "none", subHazard = TRUE, failcode = 1, MAX.ITER = 300
)

# Subhazard Frailty (Type 2 -- outputs Type = 2 directly)
SHFM2 <- hlike.frailty(
  CmpRsk(time, status) ~ x1 + x2 + cluster(id),
  data = test, inits = inits_sh,
  order = 1, frailty.cov = "none", subHazard = TRUE, failcode = 2, MAX.ITER = 500
)
```

### Joint AFT Survival Models (`jmfit`, `RespDist = "AFT"` + `"AFT"`)

Bivariate log-normal accelerated failure time (AFT) joint models with a shared
Gaussian cluster random effect follow Hao, Ha, Jeong, & Lee (2024, *Journal of
Statistical Computation and Simulation*, 94(10), 2114–2142). On the built-in
multi-center `bladder` competing-risks dataset, excluding the 4 records with
`surtime == 0` leaves `n = 392` patients across 21 centers for recurrence
(`status == 1`) and death before recurrence (`status == 2`):

```r
library(frailtyHL)
data(bladder, package = "frailtyHL")

bl <- subset(bladder, surtime > 0)

jm1 <- jointmodeling(
  Model = "mean", RespDist = "AFT", Link = "log",
  LinPred = Surv(surtime, status == 1) ~ CHEMO + AGE + SEX +
    factor(PRIORREC) + factor(NOTUM) + TUM3CM + TLOCC + CIS +
    factor(GLOCAL) + (1 | center),
  RandDist = "gaussian"
)
jm2 <- jointmodeling(
  Model = "mean", RespDist = "AFT", Link = "log",
  LinPred = Surv(surtime, status == 2) ~ CHEMO + AGE + SEX +
    factor(PRIORREC) + factor(NOTUM) + TUM3CM + TLOCC + CIS +
    factor(GLOCAL) + (1 | center),
  RandDist = "gaussian"
)

fit_aft <- jmfit(jm1, bl, jm2 = jm2, data2 = bl)
summary(fit_aft)

# Fixed effects, dispersion parameters (phi1, phi2, alpha, gamma), and latent correlation
fit_aft$F.Est
fit_aft$D.Est
fit_aft$correlation

# Cluster random-effect estimates and standard errors
head(cbind(V.Est = fit_aft$V.Est, V.SE = fit_aft$V.SE))

# Hierarchical likelihood components (h1, h, p.bvh) and information criteria (cAIC, rAIC)
fit_aft$h.like
fit_aft$aic
```

### Penalized Variable Selection for Joint AFT Models (`jmfit.vs`)

Penalized h-likelihood variable selection for bivariate AFT joint models
supports `"LASSO"`, `"SCAD"` (concavity `a = 3.7`), and `"HL"` (shape `b = 30`)
with h-likelihood BIC tuning (Hao & Ha, 2026, *Pharmaceutical Statistics*, 25,
e70084):

- **HL tuning direction:** Unlike LASSO and SCAD, HL penalization grows
  stronger as `lambda -> 0+`. Supply strictly positive grids (e.g.,
  `seq(0.002, 0.10, by = 0.002)`); `lambda = 0` is an unpenalized boundary.
- **Intercepts & standardization:** `penalize.intercept = FALSE` (default)
  leaves submodel intercepts unpenalized (set `TRUE` to replicate Table 2 of
  Hao & Ha, 2026). Setting `standardize = TRUE` standardizes non-intercept
  predictors during penalization and back-transforms coefficients and sandwich
  standard errors to the original scale.
- **Initialization:** `init = "auto"` (default) initializes LASSO at the
  unpenalized joint AFT fit and warm-starts nonconvex SCAD/HL from the
  BIC-optimal LASSO solution.

```r
# Reuses `bl`, `jm1`, and `jm2` from the Joint AFT example above
fit_lasso <- jmfit.vs(
  jm1, bl, jm2 = jm2, data2 = bl,
  penalty = "LASSO", lambda = seq(0, 0.03, by = 0.002)
)
fit_scad <- jmfit.vs(
  jm1, bl, jm2 = jm2, data2 = bl,
  penalty = "SCAD", lambda = seq(0, 0.10, by = 0.005),
  a = 3.7, init = "auto"
)
fit_hl <- jmfit.vs(
  jm1, bl, jm2 = jm2, data2 = bl,
  penalty = "HL", lambda = seq(0.002, 0.10, by = 0.002),
  b = 30, init = "auto"
)

summary(fit_hl)
fit_hl$selected
c(lambda.opt = fit_hl$lambda.opt, BIC = fit_hl$BIC,
  df.eff = fit_hl$df.eff, correlation = fit_hl$correlation)

# Standardized penalization with estimates and SEs returned on the original scale
fit_lasso_std <- jmfit.vs(
  jm1, bl, jm2 = jm2, data2 = bl,
  penalty = "LASSO", lambda = seq(0, 0.05, by = 0.005),
  penalize.intercept = FALSE, standardize = TRUE
)
fit_lasso_std$F.Est
```
