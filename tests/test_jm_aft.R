# Tests for Joint AFT + AFT (jmfit_AFT / fhl_fit_jm_aft)
library(frailtyHL)
library(survival)

assert_err <- function(expr, pattern = NULL) {
  ok <- tryCatch({
    suppressWarnings(invisible(capture.output(force(expr))))
    FALSE
  }, error = function(e) {
    if (!is.null(pattern) && !grepl(pattern, conditionMessage(e))) {
      stop(sprintf("Expected error matching '%s', got: %s", pattern, conditionMessage(e)))
    }
    TRUE
  })
  if (!isTRUE(ok)) {
    stop(sprintf("Expected error%s was not raised",
                 if (is.null(pattern)) "" else sprintf(" matching '%s'", pattern)))
  }
}

# Independent R evaluator of exact h1, h, H, H*, p_tau(h), cAIC for general bivariate AFT
eval_jm_aft_exact_r <- function(y1, X1, d1, g1, y2, X2, d2, g2, q, tau, theta) {
  p1 <- ncol(X1)
  p2 <- ncol(X2)
  p <- p1 + p2
  b1 <- tau[seq_len(p1)]
  b2 <- tau[p1 + seq_len(p2)]
  v  <- tau[p + seq_len(q)]
  phi1 <- theta[1L]; phi2 <- theta[2L]; alpha <- theta[3L]; gamma <- theta[4L]

  mills <- function(m) {
    ls <- pnorm(m, lower.tail = FALSE, log.p = TRUE)
    lam <- exp(dnorm(m, log = TRUE) - ls)
    list(logS = ls, lam = lam, xi = lam * (lam - m))
  }

  mu1 <- drop(X1 %*% b1) + v[g1]
  mu2 <- drop(X2 %*% b2) + gamma * v[g2]
  m1 <- (y1 - mu1) / sqrt(phi1)
  m2 <- (y2 - mu2) / sqrt(phi2)

  mj1 <- mills(m1)
  mj2 <- mills(m2)
  l1 <- ifelse(d1 == 1, -0.5 * (log(2 * pi * phi1) + m1^2), mj1$logS)
  l2 <- ifelse(d2 == 1, -0.5 * (log(2 * pi * phi2) + m2^2), mj2$logS)
  h1 <- sum(l1) + sum(l2)
  lv <- -0.5 * sum(log(2 * pi * alpha) + v^2 / alpha)
  h <- h1 + lv

  W1 <- ifelse(d1 == 1, 1.0, mj1$xi) / phi1
  W2 <- ifelse(d2 == 1, 1.0, mj2$xi) / phi2

  Z1 <- cbind(X1, matrix(0, nrow(X1), p2), model.matrix(~ factor(g1, levels = seq_len(q)) - 1))
  Z2 <- cbind(matrix(0, nrow(X2), p1), X2, gamma * model.matrix(~ factor(g2, levels = seq_len(q)) - 1))
  Hstar <- crossprod(Z1, Z1 * W1) + crossprod(Z2, Z2 * W2)
  H <- Hstar
  idx_v <- p + seq_len(q)
  diag(H)[idx_v] <- diag(H)[idx_v] + 1 / alpha
  R <- chol(H)
  logdetH <- 2 * sum(log(diag(R)))
  p_bvh <- h - 0.5 * (logdetH - (p + q) * log(2 * pi))
  Hinv <- chol2inv(R)
  dfc <- sum(diag(Hinv %*% Hstar))
  list(
    h1 = h1, h = h, p_bvh = p_bvh,
    se_b = sqrt(diag(Hinv)[seq_len(p)]),
    se_v = sqrt(diag(Hinv)[idx_v]),
    dfc = dfc,
    cAIC = -2 * h1 + 2 * dfc,
    rAIC = -2 * p_bvh + 8.0
  )
}

# Profile p_tau(h)(eta) via inner Newton in R for FD gradient stationarity verification
eval_profile_r <- function(y1, X1, d1, g1, y2, X2, d2, g2, q, eta, tau_init) {
  p1 <- ncol(X1); p2 <- ncol(X2); p <- p1 + p2
  theta <- c(exp(eta[1L]), exp(eta[2L]), exp(eta[3L]), eta[4L])
  phi1 <- theta[1L]; phi2 <- theta[2L]; alpha <- theta[3L]; gamma <- theta[4L]
  Z1 <- cbind(X1, matrix(0, nrow(X1), p2), model.matrix(~ factor(g1, levels = seq_len(q)) - 1))
  Z2 <- cbind(matrix(0, nrow(X2), p1), X2, gamma * model.matrix(~ factor(g2, levels = seq_len(q)) - 1))
  tau <- as.numeric(tau_init)
  idx_v <- p + seq_len(q)
  for (it in seq_len(50L)) {
    b1 <- tau[seq_len(p1)]; b2 <- tau[p1 + seq_len(p2)]; v <- tau[idx_v]
    m1 <- (y1 - drop(X1 %*% b1) - v[g1]) / sqrt(phi1)
    m2 <- (y2 - drop(X2 %*% b2) - gamma * v[g2]) / sqrt(phi2)
    lam1 <- exp(dnorm(m1, log = TRUE) - pnorm(m1, lower.tail = FALSE, log.p = TRUE))
    lam2 <- exp(dnorm(m2, log = TRUE) - pnorm(m2, lower.tail = FALSE, log.p = TRUE))
    a1 <- ifelse(d1 == 1, m1, lam1) / sqrt(phi1)
    a2 <- ifelse(d2 == 1, m2, lam2) / sqrt(phi2)
    W1 <- ifelse(d1 == 1, 1.0, lam1 * (lam1 - m1)) / phi1
    W2 <- ifelse(d2 == 1, 1.0, lam2 * (lam2 - m2)) / phi2
    g <- drop(crossprod(Z1, a1) + crossprod(Z2, a2))
    g[idx_v] <- g[idx_v] - v / alpha
    if (max(abs(g)) < 1e-12) break
    H <- crossprod(Z1, Z1 * W1) + crossprod(Z2, Z2 * W2)
    diag(H)[idx_v] <- diag(H)[idx_v] + 1 / alpha
    tau <- tau + solve(H, g)
  }
  eval_jm_aft_exact_r(y1, X1, d1, g1, y2, X2, d2, g2, q, tau, theta)$p_bvh
}

fd_grad_profile_r <- function(y1, X1, d1, g1, y2, X2, d2, g2, q, fit, eps = 1e-5) {
  theta <- as.numeric(fit$D.Est[1L, ])
  eta <- c(log(theta[1L]), log(theta[2L]), log(theta[3L]), theta[4L])
  tau <- c(as.numeric(fit$F.Est[, "Estimate"]), as.numeric(fit$V.Est))
  gr <- numeric(4L)
  for (j in 1:4) {
    ep <- eta; ep[j] <- ep[j] + eps
    em <- eta; em[j] <- em[j] - eps
    fp <- eval_profile_r(y1, X1, d1, g1, y2, X2, d2, g2, q, ep, tau)
    fm <- eval_profile_r(y1, X1, d1, g1, y2, X2, d2, g2, q, em, tau)
    gr[j] <- (fp - fm) / (2 * eps)
  }
  gr
}

data(bladder, package = "frailtyHL")
bladder1 <- subset(bladder, surtime > 0)
bladder1$ev1 <- as.integer(bladder1$status == 1L)
bladder1$ev2 <- as.integer(bladder1$status == 2L)

# 1. Bladder 2-covariate competing-risks AFT: modern & legacy calling conventions,
#    quiet default output, exact likelihood/SE/cAIC/rAIC/correlation, and FD stationarity
jm1_2c <- jointmodeling(
  Model = "mean", RespDist = "AFT", Link = "log",
  LinPred = Surv(surtime, ev1) ~ CHEMO + AGE + (1 | center), RandDist = "gaussian"
)
jm2_2c <- jointmodeling(
  Model = "mean", RespDist = "AFT", Link = "log",
  LinPred = Surv(surtime, ev2) ~ CHEMO + AGE + (1 | center), RandDist = "gaussian"
)

old_verb <- getOption("frailtyHL.verbose")
options(frailtyHL.verbose = FALSE)

out_quiet <- capture.output(fit2_mod <- jmfit(jm1_2c, bladder1, jm2 = jm2_2c, data2 = bladder1))
out_leg   <- capture.output(fit2_leg <- jmfit(jm1_2c, jm2_2c, bladder1, bladder1))
stopifnot(
  length(out_quiet) == 0L,
  length(out_leg) == 0L,
  inherits(fit2_mod, "jmfit"),
  isTRUE(fit2_mod$converged),
  identical(fit2_mod$F.Est, fit2_leg$F.Est),
  identical(fit2_mod$D.Est, fit2_leg$D.Est),
  identical(fit2_mod$V.Est, fit2_leg$V.Est),
  identical(fit2_mod$V.SE, fit2_leg$V.SE),
  identical(fit2_mod$correlation, fit2_leg$correlation),
  identical(fit2_mod$h.like, fit2_leg$h.like),
  identical(fit2_mod$aic, fit2_leg$aic)
)

X_2c <- model.matrix(~ CHEMO + AGE, data = bladder1)
g_bl <- as.integer(factor(bladder1$center))
ex_2c <- eval_jm_aft_exact_r(
  log(bladder1$surtime), X_2c, bladder1$ev1, g_bl,
  log(bladder1$surtime), X_2c, bladder1$ev2, g_bl,
  q = max(g_bl),
  tau = c(fit2_mod$F.Est[, "Estimate"], fit2_mod$V.Est),
  theta = as.numeric(fit2_mod$D.Est[1L, ])
)
gr_2c <- fd_grad_profile_r(
  log(bladder1$surtime), X_2c, bladder1$ev1, g_bl,
  log(bladder1$surtime), X_2c, bladder1$ev2, g_bl,
  q = max(g_bl), fit = fit2_mod
)
d2 <- fit2_mod$D.Est[1L, ]
rho_2c <- d2["gamma_h"] * d2["alpha_h"] /
  sqrt((d2["alpha_h"] + d2["phi1_h"]) * (d2["gamma_h"]^2 * d2["alpha_h"] + d2["phi2_h"]))

stopifnot(
  max(abs(fit2_mod$F.Est[, "Std. Error"] - ex_2c$se_b)) < 1e-10,
  max(abs(fit2_mod$V.SE - ex_2c$se_v)) < 1e-10,
  abs(fit2_mod$h.like[1L, "h1"] - ex_2c$h1) < 1e-10,
  abs(fit2_mod$h.like[1L, "h"] - ex_2c$h) < 1e-10,
  abs(fit2_mod$h.like[1L, "p.bvh"] - ex_2c$p_bvh) < 1e-10,
  abs(fit2_mod$aic[1L, "cAIC"] - ex_2c$cAIC) < 1e-10,
  abs(fit2_mod$aic[1L, "rAIC"] - ex_2c$rAIC) < 1e-10,
  abs(fit2_mod$correlation - unname(rho_2c)) < 1e-12,
  max(abs(gr_2c)) < 1e-5,
  identical(names(fit2_mod$V.Est), levels(factor(bladder1$center))),
  identical(names(fit2_mod$V.SE), levels(factor(bladder1$center)))
)

# Print and summary methods
p_out <- capture.output(print(fit2_mod))
sm2 <- summary(fit2_mod)
s_out <- capture.output(print(sm2))
stopifnot(
  any(grepl("Correlation between latent log event times", p_out, fixed = TRUE)),
  any(grepl("Correlation between latent log event times", s_out, fixed = TRUE)),
  !any(grepl("Active bounds: none", p_out, fixed = TRUE)),
  !any(grepl("Diagnostics:", p_out, fixed = TRUE)),
  inherits(sm2, "summary.jmfit"),
  !is.null(sm2$correlation),
  !is.null(sm2$V.SE),
  identical(length(sm2$submodels), 2L)
)

# 2. Bladder 12-covariate full model
data_b <- bladder1
data_b$PRIORREC1 <- as.integer(data_b$PRIORREC == 1L)
data_b$PRIORREC2 <- as.integer(data_b$PRIORREC == 2L)
data_b$NOTUM1 <- as.integer(data_b$NOTUM == 1L)
data_b$NOTUM2 <- as.integer(data_b$NOTUM == 2L)
data_b$GLOCAL1 <- as.integer(data_b$GLOCAL == 1L)
data_b$GLOCAL2 <- as.integer(data_b$GLOCAL == 2L)

f1_12 <- Surv(surtime, ev1) ~ CHEMO + AGE + SEX + PRIORREC1 + PRIORREC2 +
  NOTUM1 + NOTUM2 + TUM3CM + TLOCC + CIS + GLOCAL1 + GLOCAL2 + (1 | center)
f2_12 <- Surv(surtime, ev2) ~ CHEMO + AGE + SEX + PRIORREC1 + PRIORREC2 +
  NOTUM1 + NOTUM2 + TUM3CM + TLOCC + CIS + GLOCAL1 + GLOCAL2 + (1 | center)
jm1_12 <- jointmodeling("mean", "AFT", "log", f1_12, "gaussian")
jm2_12 <- jointmodeling("mean", "AFT", "log", f2_12, "gaussian")
fit12 <- jmfit(jm1_12, data_b, jm2 = jm2_12, data2 = data_b)

X_12 <- model.matrix(
  ~ CHEMO + AGE + SEX + PRIORREC1 + PRIORREC2 +
    NOTUM1 + NOTUM2 + TUM3CM + TLOCC + CIS + GLOCAL1 + GLOCAL2,
  data = data_b
)
ex_12 <- eval_jm_aft_exact_r(
  log(data_b$surtime), X_12, data_b$ev1, g_bl,
  log(data_b$surtime), X_12, data_b$ev2, g_bl,
  q = max(g_bl),
  tau = c(fit12$F.Est[, "Estimate"], fit12$V.Est),
  theta = as.numeric(fit12$D.Est[1L, ])
)
gr_12 <- fd_grad_profile_r(
  log(data_b$surtime), X_12, data_b$ev1, g_bl,
  log(data_b$surtime), X_12, data_b$ev2, g_bl,
  q = max(g_bl), fit = fit12
)
stopifnot(
  isTRUE(fit12$converged),
  nrow(fit12$F.Est) == 26L,
  max(abs(fit12$F.Est[, "Std. Error"] - ex_12$se_b)) < 1e-10,
  max(abs(fit12$V.SE - ex_12$se_v)) < 1e-10,
  abs(fit12$h.like[1L, "p.bvh"] - ex_12$p_bvh) < 1e-10,
  abs(fit12$aic[1L, "cAIC"] - ex_12$cAIC) < 1e-10,
  max(abs(gr_12)) < 1e-5
)

# 3. General bivariate AFT: t1 != t2, X1 != X2, n1 != n2, permuted cluster order, QR preconditioning
set.seed(202604L)
q_gen <- 25L
cl_labels <- paste0("C", sprintf("%02d", seq_len(q_gen)))
v_true <- rnorm(q_gen, 0, sqrt(0.35))
g1_idx <- sample(seq_len(q_gen), 180L, replace = TRUE)
g2_idx <- sample(seq_len(q_gen), 220L, replace = TRUE)
# Guarantee every cluster appears at least once in both
g1_idx[seq_len(q_gen)] <- seq_len(q_gen)
g2_idx[seq_len(q_gen)] <- seq_len(q_gen)

x1a <- rnorm(length(g1_idx))
x1b <- rbinom(length(g1_idx), 1L, 0.5)
y1_lat <- 2.0 + 0.6 * x1a - 0.4 * x1b + v_true[g1_idx] + rnorm(length(g1_idx), 0, sqrt(0.8))
c1_lat <- rnorm(length(g1_idx), 2.8, 1.0)
df_g1 <- data.frame(
  cid = factor(cl_labels[g1_idx], levels = cl_labels),
  t1 = exp(pmin(y1_lat, c1_lat)),
  d1 = as.integer(y1_lat <= c1_lat),
  x1a = x1a, x1b = x1b
)

x2a <- rnorm(length(g2_idx))
y2_lat <- 1.5 - 0.5 * x2a - 1.1 * v_true[g2_idx] + rnorm(length(g2_idx), 0, sqrt(0.6))
c2_lat <- rnorm(length(g2_idx), 2.3, 1.0)
df_g2 <- data.frame(
  cid = factor(cl_labels[g2_idx], levels = cl_labels),
  t2 = exp(pmin(y2_lat, c2_lat)),
  d2 = as.integer(y2_lat <= c2_lat),
  x2a = x2a
)

# Permute row order and factor level order in df_g2
df_g2_perm <- df_g2[sample(nrow(df_g2)), ]
df_g2_perm$cid <- factor(as.character(df_g2_perm$cid), levels = rev(cl_labels))

jmg1 <- jointmodeling("mean", "AFT", "log", Surv(t1, d1) ~ x1a + x1b + (1 | cid), "gaussian")
jmg2 <- jointmodeling("mean", "AFT", "log", Surv(t2, d2) ~ x2a + (1 | cid), "gaussian")
fit_g1 <- jmfit(jmg1, df_g1, jm2 = jmg2, data2 = df_g2)
fit_g2 <- jmfit(jmg1, df_g1, jm2 = jmg2, data2 = df_g2_perm)

stopifnot(
  isTRUE(fit_g1$converged),
  isTRUE(fit_g2$converged),
  fit_g1$D.Est[1L, "gamma_h"] < 0,
  fit_g1$correlation < 0,
  max(abs(fit_g1$F.Est - fit_g2$F.Est)) < 1e-10,
  max(abs(fit_g1$D.Est - fit_g2$D.Est)) < 1e-10,
  max(abs(fit_g1$V.Est - fit_g2$V.Est[names(fit_g1$V.Est)])) < 1e-10,
  max(abs(fit_g1$V.SE - fit_g2$V.SE[names(fit_g1$V.SE)])) < 1e-10,
  abs(fit_g1$h.like[1L, "p.bvh"] - fit_g2$h.like[1L, "p.bvh"]) < 1e-10
)

# QR preconditioning / large-offset covariate invariance
df_g1_big <- transform(df_g1, x1a = 1e4 + x1a)
fit_g1_big <- jmfit(jmg1, df_g1_big, jm2 = jmg2, data2 = df_g2)
stopifnot(
  isTRUE(fit_g1_big$converged),
  abs(fit_g1_big$F.Est["x1a", "Estimate"] - fit_g1$F.Est["x1a", "Estimate"]) < 1e-7,
  abs(fit_g1_big$F.Est["x1a", "Std. Error"] - fit_g1$F.Est["x1a", "Std. Error"]) < 1e-7,
  max(abs(fit_g1_big$D.Est - fit_g1$D.Est)) < 1e-7,
  abs(fit_g1_big$h.like[1L, "p.bvh"] - fit_g1$h.like[1L, "p.bvh"]) < 1e-7
)

# 4. Maxiter = 1 emits warning and sets converged = FALSE
w_m1 <- character(0)
withCallingHandlers(
  fit_m1 <- jmfit(jm1_2c, bladder1, jm2 = jm2_2c, data2 = bladder1, Maxiter = 1),
  warning = function(w) { w_m1 <<- c(w_m1, conditionMessage(w)); invokeRestart("muffleWarning") }
)
stopifnot(
  identical(fit_m1$converged, FALSE),
  identical(fit_m1$iter, 1L),
  any(grepl("did not converge", w_m1, fixed = TRUE))
)

# 5. Edge cases & rejection contracts
# 5a. time <= 0 (raw bladder has 4 surtime == 0)
bl_raw <- transform(bladder, ev1 = as.integer(status == 1L), ev2 = as.integer(status == 2L))
assert_err(jmfit(jm1_2c, bl_raw, jm2 = jm2_2c, data2 = bl_raw), "strictly positive")

# 5b. Mixed FM + AFT and AFT + FM rejected cleanly (modern and legacy)
jm_fm1 <- jointmodeling("mean", "FM", "log", Surv(surtime, ev1) ~ CHEMO + AGE + (1 | center), "gaussian")
jm_fm2 <- jointmodeling("mean", "FM", "log", Surv(surtime, ev2) ~ CHEMO + AGE + (1 | center), "gaussian")
assert_err(jmfit(jm_fm1, bladder1, jm2 = jm2_2c, data2 = bladder1), "RespDist")
assert_err(jmfit(jm1_2c, bladder1, jm2 = jm_fm2, data2 = bladder1), "RespDist")
assert_err(jmfit(jm_fm1, jm2_2c, bladder1, bladder1), "RespDist")
assert_err(jmfit(jm1_2c, jm_fm2, bladder1, bladder1), "RespDist")

# 5c. Random slopes and 2+ random effects
jm_slope1 <- jointmodeling("mean", "AFT", "log", Surv(surtime, ev1) ~ CHEMO + (1 + AGE | center), "gaussian")
jm_slope2 <- jointmodeling("mean", "AFT", "log", Surv(surtime, ev1) ~ CHEMO + (AGE | center), "gaussian")
jm_2re    <- jointmodeling("mean", "AFT", "log", Surv(surtime, ev1) ~ CHEMO + (1 | center) + (1 | SEX), "gaussian")
assert_err(jmfit(jm_slope1, bladder1, jm2 = jm2_2c, data2 = bladder1), "Random slopes")
assert_err(jmfit(jm_slope2, bladder1, jm2 = jm2_2c, data2 = bladder1), "Random slopes")
assert_err(jmfit(jm_2re, bladder1, jm2 = jm2_2c, data2 = bladder1), "exactly one random-effect")

# 5d. Counting-process Surv(tstart, tstop, status)
bl_cp <- transform(bladder1, tstart = 0, tstop = surtime)
jm_cp <- jointmodeling("mean", "AFT", "log", Surv(tstart, tstop, ev1) ~ CHEMO + (1 | center), "gaussian")
assert_err(jmfit(jm_cp, bl_cp, jm2 = jm2_2c, data2 = bladder1), "right censoring|right-censored")

# 5e. strata(), cluster(), offset(), Offset arg
jm_str <- jointmodeling("mean", "AFT", "log", Surv(surtime, ev1) ~ CHEMO + strata(SEX) + (1 | center), "gaussian")
jm_cls <- jointmodeling("mean", "AFT", "log", Surv(surtime, ev1) ~ CHEMO + cluster(SEX) + (1 | center), "gaussian")
jm_off <- jointmodeling("mean", "AFT", "log", Surv(surtime, ev1) ~ CHEMO + offset(AGE) + (1 | center), "gaussian")
jm_off2 <- jointmodeling("mean", "AFT", "log", Surv(surtime, ev1) ~ CHEMO + (1 | center), "gaussian", Offset = rep(0, nrow(bladder1)))
assert_err(jmfit(jm_str, bladder1, jm2 = jm2_2c, data2 = bladder1), "strata")
assert_err(jmfit(jm_cls, bladder1, jm2 = jm2_2c, data2 = bladder1), "cluster")
assert_err(jmfit(jm_off, bladder1, jm2 = jm2_2c, data2 = bladder1), "offset")
assert_err(jmfit(jm_off2, bladder1, jm2 = jm2_2c, data2 = bladder1), "Offset")

# 5f. NaN / Inf in covariates or time
bl_inf <- bladder1; bl_inf$AGE[1L] <- Inf
bl_nan <- bladder1; bl_nan$CHEMO[1L] <- NaN
assert_err(jmfit(jm1_2c, bl_inf, jm2 = jm2_2c, data2 = bladder1), "finite|Inf|NaN")
assert_err(jmfit(jm1_2c, bladder1, jm2 = jm2_2c, data2 = bl_nan), "finite|Inf|NaN")

# 5g. Rank-deficient X1 / X2 and p = 0
bl_col <- transform(bladder1, CHEMO2 = 2 * CHEMO)
jm_col1 <- jointmodeling("mean", "AFT", "log", Surv(surtime, ev1) ~ CHEMO + CHEMO2 + (1 | center), "gaussian")
jm_col2 <- jointmodeling("mean", "AFT", "log", Surv(surtime, ev2) ~ CHEMO + CHEMO2 + (1 | center), "gaussian")
jm_p0   <- jointmodeling("mean", "AFT", "log", Surv(surtime, ev1) ~ 0 + (1 | center), "gaussian")
assert_err(jmfit(jm_col1, bl_col, jm2 = jm2_2c, data2 = bl_col), "rank[- ]deficient")
assert_err(jmfit(jm1_2c, bl_col, jm2 = jm_col2, data2 = bl_col), "rank[- ]deficient")
assert_err(jmfit(jm_p0, bladder1, jm2 = jm2_2c, data2 = bladder1), "p >= 1|at least one")

# 5h. Mismatched clusters, < 2 clusters, zero-event cause
bl_drop <- subset(bladder1, center != bladder1$center[1L])
assert_err(jmfit(jm1_2c, bl_drop, jm2 = jm2_2c, data2 = bladder1), "cluster IDs do not match")

bl_1cl <- transform(bladder1, center = 1L)
assert_err(jmfit(jm1_2c, bl_1cl, jm2 = jm2_2c, data2 = bl_1cl), "at least 2")

bl_noev <- transform(bladder1, ev2 = 0L)
assert_err(jmfit(jm1_2c, bladder1, jm2 = jm2_2c, data2 = bl_noev), "event")

# 6. Scalability check (q = 300, n = 1500)
set.seed(202605L)
q_sc <- 300L
n_sc <- 1500L
cl_sc <- rep(seq_len(q_sc), each = n_sc / q_sc)
v_sc <- rnorm(q_sc, 0, sqrt(0.25))
x_sc <- rnorm(n_sc)
y1_sc <- 3.0 + 0.5 * x_sc + v_sc[cl_sc] + rnorm(n_sc, 0, 1.0)
y2_sc <- 3.5 - 0.4 * x_sc + 0.8 * v_sc[cl_sc] + rnorm(n_sc, 0, 0.9)
c_sc <- rnorm(n_sc, 4.2, 1.2)
t_sc <- exp(pmin(y1_sc, y2_sc, c_sc))
st_sc <- ifelse(y1_sc <= y2_sc & y1_sc <= c_sc, 1L, ifelse(y2_sc < y1_sc & y2_sc <= c_sc, 2L, 0L))
df_sc <- data.frame(
  id = cl_sc, time = t_sc,
  e1 = as.integer(st_sc == 1L), e2 = as.integer(st_sc == 2L),
  x = x_sc
)
jm_sc1 <- jointmodeling("mean", "AFT", "log", Surv(time, e1) ~ x + (1 | id), "gaussian")
jm_sc2 <- jointmodeling("mean", "AFT", "log", Surv(time, e2) ~ x + (1 | id), "gaussian")
fit_sc <- jmfit(jm_sc1, df_sc, jm2 = jm_sc2, data2 = df_sc)
stopifnot(
  isTRUE(fit_sc$converged),
  all(is.finite(fit_sc$F.Est)),
  all(is.finite(fit_sc$D.Est)),
  length(fit_sc$V.Est) == q_sc,
  length(fit_sc$V.SE) == q_sc,
  all(is.finite(fit_sc$V.SE)) && all(fit_sc$V.SE > 0)
)

# 7. Native .Call("fhl_fit_jm_aft", ...) boundary & ABI safety checks
y_ok <- c(1.0, 2.0, 1.5, 2.5)
X_ok <- matrix(1.0, 4L, 1L)
d_ok <- c(1.0, 0.0, 1.0, 0.0)
g_ok <- c(1L, 1L, 2L, 2L)
assert_err(.Call("fhl_fit_jm_aft", y_ok, X_ok, d_ok, y_ok, X_ok, d_ok, c(1L, 1L, 9L, 2L), g_ok, 2L, 5L, PACKAGE = "frailtyHL"), "out of range")
assert_err(.Call("fhl_fit_jm_aft", y_ok, X_ok, c(1.0, 2.0, 0.0, 0.0), y_ok, X_ok, d_ok, g_ok, g_ok, 2L, 5L, PACKAGE = "frailtyHL"), "only 0 and 1")
assert_err(.Call("fhl_fit_jm_aft", y_ok, X_ok, rep(0.0, 4L), y_ok, X_ok, d_ok, g_ok, g_ok, 2L, 5L, PACKAGE = "frailtyHL"), "uncensored event")
assert_err(.Call("fhl_fit_jm_aft", y_ok, X_ok, d_ok, y_ok, X_ok, d_ok, g_ok, g_ok, 1L, 5L, PACKAGE = "frailtyHL"), "qq must be >= 2")
assert_err(.Call("fhl_fit_jm_aft", y_ok, X_ok, d_ok, y_ok, X_ok, d_ok, g_ok, g_ok, 2L, 0L, PACKAGE = "frailtyHL"), "maxiter must be >= 1")
assert_err(.Call("fhl_fit_jm_aft", y_ok, c(1.0, 2.0), d_ok, y_ok, X_ok, d_ok, g_ok, g_ok, 2L, 5L, PACKAGE = "frailtyHL"), "Invalid SEXP")

options(frailtyHL.verbose = old_verb)
cat("JOINT AFT + AFT TESTS PASS\n")
