# frailtyHL

<!-- badges: start -->
[![R-CMD-check](https://github.com/guidetuanhp/frailtyHL/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/guidetuanhp/frailtyHL/actions/workflows/R-CMD-check.yaml)
[![CRAN status](https://img.shields.io/cran/v/frailtyHL)](https://CRAN.R-project.org/package=frailtyHL)
[![License: GPL (>= 2)](https://img.shields.io/badge/License-GPL%20%28%3E%3D%202%29-blue.svg)](https://www.gnu.org/licenses/old-licenses/gpl-2.0.en.html)
<!-- badges: end -->

`frailtyHL` fits random-effects (frailty) survival models by hierarchical
likelihood (h-likelihood), including competing-risk models, multilevel
accelerated failure time (AFT) models, joint longitudinal-survival and
bivariate survival models, and penalized variable selection for Cox frailty
models. All iterative solvers run in a C++17/OpenMP backend:

- `frailtyHL()`: Cox frailty models with Gamma (`fhl_fit_cox_gamma`),
  log-normal (`fhl_fit_cox_normal`), or AR(1) (`fhl_fit_cox_ar1`) random
  effects, supporting single and multiple random effects, right censoring,
  left truncation, and stratified baseline hazards.
- `CmpRsk()`, `hlike.frailty()`: competing-risks cause-specific and
  subdistribution hazard frailty models (`fhl_fit_competing_risks`,
  `fhl_fit_subhazard_null`).
- `mlmfit()`: multilevel AFT mixed models under `HL(0,1)` and `HL(1,1)`
  (`fhl_fit_aft_1re`, `fhl_fit_aft_2re`).
- `jointmodeling()`, `jmfit()`: joint longitudinal-survival models and
  bivariate Cox frailty or log-normal AFT survival models (`fhl_fit_jm_cox1`,
  `fhl_fit_jm_cox2`, `fhl_fit_jm_frailty`, `fhl_fit_jm_aft`).
- `frailty.vs()`: penalized variable selection (LASSO, SCAD, HL) for Cox
  frailty models (`fhl_fit_vs_1re`, `fhl_fit_vs_2re`).

See [`inst/architecture.md`](inst/architecture.md) for mathematical formulations,
linear-algebra details, and native module layout.

## Installation

Install the released version from CRAN:

```r
install.packages("frailtyHL")
```

## Quick start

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

### Stratified Cox frailty models (`strata()`)

Stratified baseline hazards $\lambda_{0j}(t)$ follow the `survival::coxph`
`strata()` formula syntax across `"Normal"`, `"Gamma"`, and `"AR1"` frailty
models. For recurrent-event data (such as `kidney`, with 1st and 2nd infections
per patient `id`), create an event-order factor first. Tighten `Maxiter` and
`convergence` (for example, `Maxiter = 500, convergence = 1e-8`) when stricter
numerical precision is needed:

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

For datasets with sparse higher-order recurrences (such as `cgd`), cap the
event-order stratum before fitting:
`dat$event <- factor(pmin(ave(seq_len(nrow(dat)), dat$id, FUN = seq_along), 2L), labels = c("1", "2+"))`.

### Subhazard competing-risks frailty models (`failcode = 1` / `failcode = 2`)

For Fine-Gray subdistribution hazard frailty models (`subHazard = TRUE`), pass
`failcode = 1` (default) for Type 1 or `failcode = 2` (or `subHazard = 2`) for
Type 2 directly without manual status recoding:

```r
data(test, package = "frailtyHL")
q <- length(unique(test$id))
inits_sh <- list(beta = c(0, 0), theta = 0.05, v = rep(0, q))

# Subhazard frailty (Type 1)
SHFM1 <- hlike.frailty(
  CmpRsk(time, status) ~ x1 + x2 + cluster(id),
  data = test, inits = inits_sh,
  order = 1, frailty.cov = "none", subHazard = TRUE, failcode = 1, MAX.ITER = 300
)

# Subhazard frailty (Type 2, outputs Type = 2 directly)
SHFM2 <- hlike.frailty(
  CmpRsk(time, status) ~ x1 + x2 + cluster(id),
  data = test, inits = inits_sh,
  order = 1, frailty.cov = "none", subHazard = TRUE, failcode = 2, MAX.ITER = 500
)
```

### Joint AFT survival models (`jmfit`, `RespDist = "AFT"` + `"AFT"`)

Bivariate log-normal accelerated failure time (AFT) joint models with a shared
Gaussian cluster random effect follow Hao, Ha, Jeong, & Lee (2024, *Journal of
Statistical Computation and Simulation*, 94(10), 2114-2142). On the built-in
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
