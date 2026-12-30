# Tests for Univariate 1-RE and 2-RE Penalized AFT Variable Selection (mlmfit.vs / fhl_fit_aft_vs)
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

# Pure-R independent oracle for Park & Ha (2019) penalized 1-RE / 2-RE AFT metrics:
# evaluates exact h1, h, p_v(h), p_{b,v}(h), LQA penalty D_pen,
# effective df e(lambda), sandwich cov(beta_A) = (H_bb + P_A)^{-1} H_bb (H_bb + P_A)^{-1}, and BIC.
eval_aft_vs_oracle <- function(y, X, delta, Z_list, beta, v, alpha, phi,
                               penalty, lambda, pen_mask,
                               a = 3.7, b = 30, eps_lqa = 1e-8) {
  n <- nrow(X)
  p <- ncol(X)
  nrand <- length(Z_list)
  Z <- do.call(cbind, Z_list)
  q_vec <- vapply(Z_list, ncol, integer(1L))
  q <- sum(q_vec)

  mills <- function(m) {
    ls <- pnorm(m, lower.tail = FALSE, log.p = TRUE)
    lam <- exp(dnorm(m, log = TRUE) - ls)
    list(logS = ls, lam = lam, xi = lam * (lam - m))
  }

  mu <- drop(X %*% beta + Z %*% v)
  m <- (y - mu) / sqrt(phi)
  mj <- mills(m)

  l1 <- ifelse(delta == 1, -0.5 * (log(2 * pi * phi) + m^2), mj$logS)
  h1 <- sum(l1)

  h2 <- 0.0
  Q_diag <- numeric(q)
  off <- 0L
  for (k in seq_len(nrand)) {
    qk <- q_vec[k]
    idx <- off + seq_len(qk)
    vk <- v[idx]
    ak <- alpha[k]
    h2 <- h2 - 0.5 * (qk * log(2 * pi * ak) + sum(vk * vk) / ak)
    Q_diag[idx] <- 1.0 / ak
    off <- off + qk
  }
  h <- h1 + h2

  W_star <- ifelse(delta == 1, 1.0, mj$xi) / phi
  H_vv <- crossprod(Z, Z * W_star) + diag(Q_diag, q)
  R_vv <- chol(H_vv)
  logdet_Hvv <- 2.0 * sum(log(diag(R_vv)))
  pv_h <- h - 0.5 * (logdet_Hvv - q * log(2 * pi))

  # Full unpenalized Hessian for p_{beta,v}(h)
  E <- cbind(X, Z)
  H_full <- crossprod(E, E * W_star)
  H_full[p + seq_len(q), p + seq_len(q)] <- H_vv
  R_full <- chol(H_full)
  logdet_Hfull <- 2.0 * sum(log(diag(R_full)))
  pbvh <- h - 0.5 * (logdet_Hfull - (p + q) * log(2 * pi))

  # LQA diagonal D_pen on each coordinate
  D_pen <- numeric(p)
  if (lambda > 0) {
    for (j in seq_len(p)) {
      if (pen_mask[j] == 0L) next
      ab <- abs(beta[j])
      if (penalty == "LASSO") {
        D_pen[j] <- n * lambda / (ab + eps_lqa)
      } else if (penalty == "SCAD") {
        jp <- if (ab <= lambda) lambda else max(a * lambda - ab, 0.0) / (a - 1.0)
        D_pen[j] <- n * jp / (ab + eps_lqa)
      } else if (penalty == "HL") {
        arg <- 8.0 * b * ab * ab / lambda
        u <- if (b > 2.0) {
          (2.0 * b * ab * ab / lambda) / (sqrt(arg + (b - 2.0)^2) + (b - 2.0))
        } else if (b == 2.0) {
          ab / sqrt(lambda)
        } else {
          (sqrt(arg + (2.0 - b)^2) + (2.0 - b)) / 4.0
        }
        D_pen[j] <- 1.0 / (lambda * (u + eps_lqa))
      }
    }
  }

  act <- which(pen_mask == 0L | beta != 0.0)
  cov_beta <- matrix(0.0, p, p)
  df_eff <- 0.0
  if (length(act) > 0L) {
    XA <- X[, act, drop = FALSE]
    H_b <- crossprod(XA, XA * W_star)
    H_bv <- crossprod(XA, Z * W_star)
    H_vv_inv <- chol2inv(R_vv)
    H_bb <- H_b - H_bv %*% H_vv_inv %*% t(H_bv)
    P_A <- diag(D_pen[act], length(act))
    # Park & Ha (2019) eq. (16): e(gamma) = tr[(H_beta + P_A)^{-1} H_beta]
    df_eff <- sum(diag(solve(H_b + P_A, H_b)))
    # Park & Ha (2019) eq. (17): sandwich covariance using Schur complement H_bb
    M_A <- solve(H_bb + P_A)
    cov_beta[act, act] <- M_A %*% H_bb %*% M_A
  }
  bic <- -2.0 * pv_h + df_eff * log(n)
  list(
    h1 = h1, h = h, pv_h = pv_h, pbvh = pbvh,
    df = df_eff, bic = bic,
    cov_beta = cov_beta, se = sqrt(pmax(diag(cov_beta), 0.0))
  )
}

old_verb <- getOption("frailtyHL.verbose")
options(frailtyHL.verbose = FALSE)

# ==============================================================================
# Dataset preparation matching Park & Ha (2019) Sections 4 and 5.2
# ==============================================================================
data(bladder, package = "frailtyHL")
bl <- subset(bladder, surtime > 0)
bl$ev <- as.integer(bl$status == 1L)
jm_bl <- jointmodeling(
  "mean", "AFT", "log",
  Surv(surtime, ev) ~ CHEMO + AGE + SEX + factor(PRIORREC) + factor(NOTUM) +
    TUM3CM + TLOCC + CIS + factor(GLOCAL) + (1 | center),
  "gaussian"
)

data(cgd, package = "frailtyHL")
cg <- transform(
  cgd,
  gap = tstop - tstart,
  x1 = as.integer(treat == "rIFN-g"),
  x2 = as.integer(inherit == "autosomal"),
  x3 = as.numeric(scale(age)),
  x4 = as.numeric(scale(height)),
  x5 = as.numeric(scale(weight)),
  x6 = steroids,
  x7 = propylac,
  x8 = as.integer(sex == "female")
)
jm_cg <- jointmodeling(
  "mean", "AFT", "log",
  Surv(gap, status) ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + (1 | center) + (1 | id),
  "gaussian"
)
jm_cg_slash <- jointmodeling(
  "mean", "AFT", "log",
  Surv(gap, status) ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + (1 | center / id),
  "gaussian"
)

# ==============================================================================
# 1. Exact parity at lambda = 0 vs mlmfit(..., mord = 0) for 1-RE and 2-RE
# ==============================================================================
fit_mlm_bl <- mlmfit(jm_bl, bl, mord = 0, Maxiter = 200)
fit_mlm_cg <- mlmfit(jm_cg, cg, mord = 0, Maxiter = 200)

for (pen in c("LASSO", "SCAD", "HL")) {
  out_q <- capture.output(
    f0_bl <- suppressWarnings(mlmfit.vs(jm_bl, bl, penalty = pen, lambda = 0, Maxiter = 200))
  )
  stopifnot(
    length(out_q) == 0L,
    inherits(f0_bl, "mlmfit.vs"),
    isTRUE(f0_bl$converged),
    identical(f0_bl$penalty, pen),
    identical(f0_bl$nrand, 1L),
    max(abs(f0_bl$F.Est[, "Estimate"] - fit_mlm_bl$F.Est[, "Estimate"])) < 1e-6,
    max(abs(f0_bl$F.Est[, "Std. Error"] - fit_mlm_bl$F.Est[, "Std. Error"])) < 1e-6,
    max(abs(f0_bl$D.Est - fit_mlm_bl$D.Est)) < 1e-6,
    max(abs(f0_bl$V.Est - fit_mlm_bl$V.Est)) < 1e-6
  )

  out_q2 <- capture.output(
    f0_cg <- suppressWarnings(mlmfit.vs(jm_cg, cg, penalty = pen, lambda = 0, Maxiter = 200))
  )
  stopifnot(
    length(out_q2) == 0L,
    inherits(f0_cg, "mlmfit.vs"),
    isTRUE(f0_cg$converged),
    identical(f0_cg$penalty, pen),
    identical(f0_cg$nrand, 2L),
    max(abs(f0_cg$F.Est[, "Estimate"] - fit_mlm_cg$F.Est[, "Estimate"])) < 1e-6,
    max(abs(f0_cg$F.Est[, "Std. Error"] - fit_mlm_cg$F.Est[, "Std. Error"])) < 1e-6,
    max(abs(f0_cg$D.Est - fit_mlm_cg$D.Est)) < 1e-6,
    max(abs(f0_cg$V.Est - fit_mlm_cg$V.Est)) < 1e-6
  )
}

# ==============================================================================
# 2. Pure-R independent oracle verification for 1-RE (Bladder) and 2-RE (CGD)
# ==============================================================================
X_bl <- model.matrix(
  ~ CHEMO + AGE + SEX + factor(PRIORREC) + factor(NOTUM) + TUM3CM + TLOCC + CIS + factor(GLOCAL),
  data = bl
)
Z_bl <- list(model.matrix(~ factor(bl$center) - 1))
y_bl <- log(bl$surtime)
pm_bl_no  <- c(0L, rep(1L, ncol(X_bl) - 1L))
pm_bl_all <- rep(1L, ncol(X_bl))

for (cs in list(
  list(pen = "LASSO", lam = 0.009, pint = FALSE, pm = pm_bl_no),
  list(pen = "LASSO", lam = 0.009, pint = TRUE,  pm = pm_bl_all),
  list(pen = "SCAD",  lam = 0.120, pint = FALSE, pm = pm_bl_no),
  list(pen = "SCAD",  lam = 0.120, pint = TRUE,  pm = pm_bl_all),
  list(pen = "HL",    lam = 0.036, pint = FALSE, pm = pm_bl_no),
  list(pen = "HL",    lam = 0.036, pint = TRUE,  pm = pm_bl_all)
)) {
  fv <- mlmfit.vs(jm_bl, bl, penalty = cs$pen, lambda = cs$lam,
                  penalize.intercept = cs$pint, init = "unpenalized", Maxiter = 200)
  or <- eval_aft_vs_oracle(
    y_bl, X_bl, bl$ev, Z_bl,
    beta = fv$F.Est[, "Estimate"], v = fv$V.Est,
    alpha = fv$D.Est[1L, "alpha_h"], phi = fv$D.Est[1L, "phi_h"],
    penalty = cs$pen, lambda = cs$lam, pen_mask = cs$pm
  )
  stopifnot(
    isTRUE(fv$converged),
    abs(fv$h.like[1L, "h1"] - or$h1) < 1e-8,
    abs(fv$h.like[1L, "h"] - or$h) < 1e-8,
    abs(fv$p.vh - or$pv_h) < 1e-8,
    abs(fv$h.like[1L, "p.bvh"] - or$pbvh) < 1e-8,
    abs(fv$df.eff - or$df) < 1e-7,
    abs(fv$BIC - or$bic) < 1e-7,
    max(abs(fv$cov.beta - or$cov_beta)) < 1e-7,
    max(abs(fv$F.Est[, "Std. Error"] - or$se)) < 1e-7
  )
}

X_cg <- model.matrix(~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8, data = cg)
Z_cg <- list(model.matrix(~ factor(cg$center) - 1), model.matrix(~ factor(cg$id) - 1))
y_cg <- log(cg$gap)
pm_cg_no  <- c(0L, rep(1L, ncol(X_cg) - 1L))
pm_cg_all <- rep(1L, ncol(X_cg))

for (cs in list(
  list(pen = "LASSO", lam = 0.020, pint = FALSE, pm = pm_cg_no),
  list(pen = "LASSO", lam = 0.020, pint = TRUE,  pm = pm_cg_all),
  list(pen = "SCAD",  lam = 0.161, pint = FALSE, pm = pm_cg_no),
  list(pen = "SCAD",  lam = 0.161, pint = TRUE,  pm = pm_cg_all),
  list(pen = "HL",    lam = 0.077, pint = FALSE, pm = pm_cg_no),
  list(pen = "HL",    lam = 0.077, pint = TRUE,  pm = pm_cg_all)
)) {
  fv <- mlmfit.vs(jm_cg, cg, penalty = cs$pen, lambda = cs$lam,
                  penalize.intercept = cs$pint, init = "unpenalized", Maxiter = 500)
  or <- eval_aft_vs_oracle(
    y_cg, X_cg, cg$status, Z_cg,
    beta = fv$F.Est[, "Estimate"], v = fv$V.Est,
    alpha = c(fv$D.Est[1L, "alpha1_h"], fv$D.Est[1L, "alpha2_h"]),
    phi = fv$D.Est[1L, "phi_h"],
    penalty = cs$pen, lambda = cs$lam, pen_mask = cs$pm
  )
  stopifnot(
    isTRUE(fv$converged),
    abs(fv$h.like[1L, "h1"] - or$h1) < 1e-8,
    abs(fv$h.like[1L, "h"] - or$h) < 1e-8,
    abs(fv$p.vh - or$pv_h) < 1e-8,
    abs(fv$h.like[1L, "p.bvh"] - or$pbvh) < 1e-8,
    abs(fv$df.eff - or$df) < 1e-7,
    abs(fv$BIC - or$bic) < 1e-7,
    max(abs(fv$cov.beta - or$cov_beta)) < 1e-7,
    max(abs(fv$F.Est[, "Std. Error"] - or$se)) < 1e-7
  )
}

# ==============================================================================
# 3. Park & Ha (2019) Table 4 (Bladder 1-RE, penalize.intercept = TRUE)
# ==============================================================================
bl_lasso <- mlmfit.vs(jm_bl, bl, penalty = "LASSO", lambda = seq(0.004, 0.015, by = 0.001),
                      penalize.intercept = TRUE, init = "unpenalized")
bl_scad  <- mlmfit.vs(jm_bl, bl, penalty = "SCAD", lambda = seq(0.080, 0.160, by = 0.005),
                      penalize.intercept = TRUE, init = "unpenalized")
bl_hl    <- mlmfit.vs(jm_bl, bl, penalty = "HL", lambda = seq(0.020, 0.055, by = 0.002),
                      penalize.intercept = TRUE, init = "unpenalized")

t4_lasso_beta <- c(6.692, 0.905, 0.190, 0, 0, -0.428, -0.512, -0.761, 0, -0.172, 0, -0.333, -0.483)
t4_lasso_se   <- c(0.236, 0.194, 0.113, 0, 0,  0.160,  0.152,  0.217, 0,  0.108, 0,  0.137,  0.178)
t4_scad_beta  <- c(7.043, 1.071, 0,     0, 0,  0,     -0.868, -1.603, 0,  0,     0, -0.686, -1.175)
t4_scad_se    <- c(0.293, 0.252, 0,     0, 0,  0,      0.208,  0.350, 0,  0,     0,  0.211,  0.338)
t4_hl_beta    <- c(6.902, 0.940, 0,     0, 0, -0.437, -0.619, -1.034, 0,  0,     0, -0.483, -0.835)
t4_hl_se      <- c(0.254, 0.217, 0,     0, 0,  0.174,  0.173,  0.281, 0,  0,     0,  0.164,  0.257)

sel_t4_lasso <- c("(Intercept)", "CHEMO", "AGE", "factor(PRIORREC)2",
                  "factor(NOTUM)1", "factor(NOTUM)2", "TLOCC",
                  "factor(GLOCAL)1", "factor(GLOCAL)2")
sel_t4_scad  <- c("(Intercept)", "CHEMO", "factor(NOTUM)1", "factor(NOTUM)2",
                  "factor(GLOCAL)1", "factor(GLOCAL)2")
sel_t4_hl    <- c("(Intercept)", "CHEMO", "factor(PRIORREC)2",
                  "factor(NOTUM)1", "factor(NOTUM)2",
                  "factor(GLOCAL)1", "factor(GLOCAL)2")

stopifnot(
  isTRUE(bl_lasso$converged),
  isTRUE(bl_scad$converged),
  isTRUE(bl_hl$converged),
  abs(bl_lasso$lambda.opt - 0.009) <= 0.002,
  abs(bl_scad$lambda.opt  - 0.120) <= 0.015,
  abs(bl_hl$lambda.opt    - 0.036) <= 0.006,
  identical(bl_lasso$selected, sel_t4_lasso),
  identical(bl_scad$selected,  sel_t4_scad),
  identical(bl_hl$selected,    sel_t4_hl),
  max(abs(bl_lasso$F.Est[, "Estimate"] - t4_lasso_beta)) < 0.002,
  max(abs(bl_lasso$F.Est[, "Std. Error"] - t4_lasso_se)) < 0.002,
  max(abs(bl_lasso$D.Est[1L, ] - c(0.097, 2.696))) < 0.002,
  max(abs(bl_scad$F.Est[, "Estimate"] - t4_scad_beta)) < 0.002,
  max(abs(bl_scad$F.Est[, "Std. Error"] - t4_scad_se)) < 0.002,
  max(abs(bl_scad$D.Est[1L, ] - c(0.112, 2.839))) < 0.002,
  max(abs(bl_hl$F.Est[, "Estimate"] - t4_hl_beta)) < 0.002,
  max(abs(bl_hl$F.Est[, "Std. Error"] - t4_hl_se)) < 0.002,
  max(abs(bl_hl$D.Est[1L, ] - c(0.105, 2.724))) < 0.002
)

# ==============================================================================
# 4. Park & Ha (2019) Table 6 (CGD 2-RE nested, penalize.intercept = TRUE)
# ==============================================================================
cg_lasso <- mlmfit.vs(jm_cg, cg, penalty = "LASSO", lambda = seq(0.012, 0.030, by = 0.002),
                      penalize.intercept = TRUE, init = "unpenalized")
cg_scad  <- mlmfit.vs(jm_cg, cg, penalty = "SCAD", lambda = seq(0.101, 0.181, by = 0.005),
                      penalize.intercept = TRUE, init = "auto")
cg_hl    <- mlmfit.vs(jm_cg, cg, penalty = "HL", lambda = seq(0.062, 0.092, by = 0.003),
                      penalize.intercept = TRUE, init = "unpenalized")

# Verify (1 | center / id) slash notation gives identical results to (1 | center) + (1 | id)
# (expandSlash orders id:center first and center second, swapping alpha1_h and alpha2_h)
cg_hl_slash <- mlmfit.vs(jm_cg_slash, cg, penalty = "HL", lambda = cg_hl$lambda.opt,
                         penalize.intercept = TRUE, init = "unpenalized")
stopifnot(
  max(abs(cg_hl_slash$F.Est[, "Estimate"] - cg_hl$F.Est[, "Estimate"])) < 1e-7,
  max(abs(cg_hl_slash$F.Est[, "Std. Error"] - cg_hl$F.Est[, "Std. Error"])) < 1e-7,
  max(abs(cg_hl_slash$D.Est[1L, c("alpha2_h", "alpha1_h", "phi_h")] -
          cg_hl$D.Est[1L, c("alpha1_h", "alpha2_h", "phi_h")])) < 1e-7,
  abs(cg_hl_slash$BIC - cg_hl$BIC) < 1e-7
)

# Verify init = "auto" (LASSO warm-start) also recovers Table 6 HL identically
cg_hl_auto <- mlmfit.vs(jm_cg, cg, penalty = "HL", lambda = seq(0.062, 0.092, by = 0.003),
                        penalize.intercept = TRUE, init = "auto")
stopifnot(
  isTRUE(cg_hl_auto$converged),
  identical(cg_hl_auto$selected, c("(Intercept)", "x1")),
  abs(cg_hl_auto$BIC - cg_hl$BIC) < 1e-4
)

t6_lasso_beta <- c(5.278, 0.986, 0, 0.214, 0, 0, 0, 0.440, 0)
t6_lasso_se   <- c(0.219, 0.226, 0, 0.108, 0, 0, 0, 0.150, 0)
t6_scad_beta  <- c(5.767, 1.283, 0, 0,     0, 0, 0, 0,     0)
t6_scad_se    <- c(0.235, 0.359, 0, 0,     0, 0, 0, 0,     0)
t6_hl_beta    <- c(5.759, 1.148, 0, 0,     0, 0, 0, 0,     0)
t6_hl_se      <- c(0.219, 0.304, 0, 0,     0, 0, 0, 0,     0)

stopifnot(
  isTRUE(cg_lasso$converged),
  isTRUE(cg_scad$converged),
  isTRUE(cg_hl$converged),
  abs(cg_lasso$lambda.opt - 0.020) <= 0.002,
  cg_scad$lambda.opt >= 0.115 && cg_scad$lambda.opt <= 0.175,
  abs(cg_hl$lambda.opt    - 0.077) <= 0.003,
  identical(cg_lasso$selected, c("(Intercept)", "x1", "x3", "x7")),
  identical(cg_scad$selected,  c("(Intercept)", "x1")),
  identical(cg_hl$selected,    c("(Intercept)", "x1")),
  max(abs(cg_lasso$F.Est[, "Estimate"] - t6_lasso_beta)) < 0.002,
  max(abs(cg_lasso$F.Est[, "Std. Error"] - t6_lasso_se)) < 0.002,
  max(abs(cg_lasso$D.Est[1L, ] - c(0.046, 0.654, 2.260))) < 0.002,
  max(abs(cg_scad$F.Est[, "Estimate"] - t6_scad_beta)) < 0.002,
  max(abs(cg_scad$F.Est[, "Std. Error"] - t6_scad_se)) < 0.002,
  max(abs(cg_scad$D.Est[1L, ] - c(0.068, 0.915, 2.387))) < 0.002,
  max(abs(cg_hl$F.Est[, "Estimate"] - t6_hl_beta)) < 0.002,
  max(abs(cg_hl$F.Est[, "Std. Error"] - t6_hl_se)) < 0.002,
  max(abs(cg_hl$D.Est[1L, ] - c(0.061, 0.869, 2.349))) < 0.002
)

# ==============================================================================
# 5. penalize.intercept = FALSE default, huge-lambda edge cases, path monotonicity
# ==============================================================================
jm_bl_small <- jointmodeling(
  "mean", "AFT", "log",
  Surv(surtime, ev) ~ CHEMO + AGE + SEX + TUM3CM + (1 | center),
  "gaussian"
)
f_def <- mlmfit.vs(jm_bl_small, bl, penalty = "LASSO", lambda = 5.0)
stopifnot(
  identical(f_def$penalize.intercept, FALSE),
  isTRUE(f_def$converged),
  f_def$F.Est["(Intercept)", "Estimate"] != 0,
  f_def$F.Est["(Intercept)", "Std. Error"] > 0,
  all(f_def$F.Est[-1L, "Estimate"] == 0),
  all(f_def$F.Est[-1L, "Std. Error"] == 0),
  all(is.na(f_def$F.Est[-1L, "t_value"])),
  all(is.na(f_def$F.Est[-1L, "p_value"])),
  identical(f_def$selected, "(Intercept)")
)

# Huge lambda with penalize.intercept = TRUE zeros ALL coordinates (|A| == 0 edge case)
f_zero_all <- mlmfit.vs(jm_bl_small, bl, penalty = "LASSO", lambda = 5.0,
                        penalize.intercept = TRUE)
stopifnot(
  isTRUE(f_zero_all$converged),
  all(f_zero_all$F.Est[, "Estimate"] == 0),
  all(f_zero_all$F.Est[, "Std. Error"] == 0),
  abs(f_zero_all$df.eff) < 1e-12,
  is.finite(f_zero_all$BIC),
  length(f_zero_all$selected) == 0L
)

# Path monotonicity: LASSO active count weakly decreases from lambda = 0 to 5
f_mono <- mlmfit.vs(jm_bl_small, bl, penalty = "LASSO",
                    lambda = c(0, 0.008, 0.04, 5.0), penalize.intercept = FALSE)
stopifnot(
  nrow(f_mono$path) == 4L,
  ncol(f_mono$path.beta) == 4L,
  f_mono$path$n.selected[1L] >= f_mono$path$n.selected[4L],
  f_mono$path$n.selected[4L] == 1L
)

# ==============================================================================
# 6. standardize = TRUE invariance at lambda = 0 & manual scale() parity at lambda > 0
# ==============================================================================
bl_sc <- transform(bl, AGE_BIG = 1000 + 25 * AGE)
jm_sc <- jointmodeling(
  "mean", "AFT", "log",
  Surv(surtime, ev) ~ CHEMO + AGE_BIG + SEX + TUM3CM + (1 | center),
  "gaussian"
)
f0_raw <- mlmfit.vs(jm_sc, bl_sc, penalty = "LASSO", lambda = 0, standardize = FALSE)
f0_std <- mlmfit.vs(jm_sc, bl_sc, penalty = "LASSO", lambda = 0, standardize = TRUE)
stopifnot(
  max(abs(f0_std$F.Est[, "Estimate"] - f0_raw$F.Est[, "Estimate"])) < 1e-6,
  max(abs(f0_std$F.Est[, "Std. Error"] - f0_raw$F.Est[, "Std. Error"])) < 1e-6,
  max(abs(f0_std$cov.beta - f0_raw$cov.beta)) < 1e-6,
  max(abs(f0_std$D.Est - f0_raw$D.Est)) < 1e-6,
  max(abs(f0_std$V.Est - f0_raw$V.Est)) < 1e-6,
  abs(f0_std$p.vh - f0_raw$p.vh) < 1e-6,
  abs(f0_std$h.like[1L, "p.bvh"] - f0_raw$h.like[1L, "p.bvh"]) < 1e-6,
  abs(f0_std$BIC - f0_raw$BIC) < 1e-6
)

# At lambda > 0: exact equivalence to manual scale() + linear back-transform,
# and pruned non-intercept betas stay exact 0 with SE = 0 and cov.beta row/col = 0
bl_man <- transform(
  bl_sc,
  CHEMO = as.numeric(scale(CHEMO)),
  AGE_BIG = as.numeric(scale(AGE_BIG)),
  SEX = as.numeric(scale(SEX)),
  TUM3CM = as.numeric(scale(TUM3CM))
)
f_std_p <- mlmfit.vs(jm_sc, bl_sc, penalty = "LASSO", lambda = 0.03, standardize = TRUE)
f_man_p <- mlmfit.vs(jm_sc, bl_man, penalty = "LASSO", lambda = 0.03, standardize = FALSE)
sds_sc <- c(1.0, sd(bl_sc$CHEMO), sd(bl_sc$AGE_BIG), sd(bl_sc$SEX), sd(bl_sc$TUM3CM))
pruned_idx <- which(f_man_p$F.Est[-1L, "Estimate"] == 0.0) + 1L
stopifnot(
  length(pruned_idx) >= 1L,
  max(abs(f_std_p$F.Est[-1L, "Estimate"] * sds_sc[-1L] - f_man_p$F.Est[-1L, "Estimate"])) < 1e-7,
  max(abs(f_std_p$F.Est[-1L, "Std. Error"] * sds_sc[-1L] - f_man_p$F.Est[-1L, "Std. Error"])) < 1e-7,
  all(f_std_p$F.Est[pruned_idx, "Estimate"] == 0.0),
  all(f_std_p$F.Est[pruned_idx, "Std. Error"] == 0.0),
  all(f_std_p$cov.beta[pruned_idx, ] == 0.0),
  all(f_std_p$cov.beta[, pruned_idx] == 0.0),
  abs(f_std_p$BIC - f_man_p$BIC) < 1e-7,
  max(abs(f_std_p$D.Est - f_man_p$D.Est)) < 1e-7
)

# Warning when combining standardize = TRUE and penalize.intercept = TRUE
w_si <- character(0)
withCallingHandlers(
  f_si <- mlmfit.vs(jm_bl_small, bl, penalty = "LASSO", lambda = 0.02,
                    standardize = TRUE, penalize.intercept = TRUE),
  warning = function(w) { w_si <<- c(w_si, conditionMessage(w)); invokeRestart("muffleWarning") }
)
stopifnot(any(grepl("standardized coordinates", w_si, fixed = TRUE)))

# ==============================================================================
# 7. Crossed 2-RE synthetic test (signal recovery + oracle check)
# ==============================================================================
set.seed(202609L)
q1_cr <- 12L; q2_cr <- 15L; n_cr <- 240L
g1_cr <- rep(seq_len(q1_cr), length.out = n_cr)
g2_cr <- sample(rep(seq_len(q2_cr), length.out = n_cr))
v1_cr <- rnorm(q1_cr, 0, sqrt(0.35))
v2_cr <- rnorm(q2_cr, 0, sqrt(0.45))
X_cr <- matrix(rnorm(n_cr * 6L), n_cr, 6L)
colnames(X_cr) <- paste0("z", 1:6)
lt_cr <- 2.5 + 0.9 * X_cr[, 1L] - 0.85 * X_cr[, 4L] + v1_cr[g1_cr] + v2_cr[g2_cr] +
  rnorm(n_cr, 0, sqrt(0.8))
lc_cr <- rnorm(n_cr, 3.4, 1.2)
df_cr <- data.frame(
  g1 = factor(g1_cr), g2 = factor(g2_cr),
  time = exp(pmin(lt_cr, lc_cr)),
  status = as.integer(lt_cr <= lc_cr),
  X_cr
)
jm_cr <- jointmodeling(
  "mean", "AFT", "log",
  Surv(time, status) ~ z1 + z2 + z3 + z4 + z5 + z6 + (1 | g1) + (1 | g2),
  "gaussian"
)
f_cr_mlm <- mlmfit(jm_cr, df_cr, mord = 0)
f_cr_0   <- mlmfit.vs(jm_cr, df_cr, penalty = "LASSO", lambda = 0)
f_cr_scad <- mlmfit.vs(jm_cr, df_cr, penalty = "SCAD",
                       lambda = seq(0.04, 0.24, by = 0.02), penalize.intercept = FALSE)
f_cr_hl   <- mlmfit.vs(jm_cr, df_cr, penalty = "HL",
                       lambda = seq(0.004, 0.08, by = 0.008), penalize.intercept = FALSE)
stopifnot(
  isTRUE(f_cr_0$converged),
  max(abs(f_cr_0$F.Est[, "Estimate"] - f_cr_mlm$F.Est[, "Estimate"])) < 1e-6,
  max(abs(f_cr_0$D.Est - f_cr_mlm$D.Est)) < 1e-6,
  isTRUE(f_cr_scad$converged),
  isTRUE(f_cr_hl$converged),
  identical(f_cr_scad$selected, c("(Intercept)", "z1", "z4")),
  identical(f_cr_hl$selected,   c("(Intercept)", "z1", "z4"))
)

# ==============================================================================
# 8. Custom initial values (B, v, theta), S3 print/summary, warnings & validation
# ==============================================================================
f_unp_i <- mlmfit.vs(jm_bl_small, bl, penalty = "SCAD", lambda = 0.08, init = "unpenalized")
f_mlm_s <- mlmfit(jm_bl_small, bl, mord = 0)
f_cus_i <- mlmfit.vs(
  jm_bl_small, bl, penalty = "SCAD", lambda = 0.08,
  B = as.numeric(f_mlm_s$F.Est[, "Estimate"]),
  v = f_mlm_s$V.Est,
  theta = as.numeric(f_mlm_s$D.Est[1L, ])
)
stopifnot(
  isTRUE(f_unp_i$converged),
  isTRUE(f_cus_i$converged),
  max(abs(f_unp_i$F.Est[, "Estimate"] - f_cus_i$F.Est[, "Estimate"])) < 1e-6,
  abs(f_unp_i$BIC - f_cus_i$BIC) < 1e-6
)

# S3 print / summary / print.summary for 1-RE and 2-RE
for (obj in list(bl_scad, cg_hl)) {
  p_txt <- capture.output(print(obj))
  sm <- summary(obj)
  s_txt <- capture.output(print(sm))
  stopifnot(
    inherits(sm, "summary.mlmfit.vs"),
    any(grepl(paste0("Penalty: ", obj$penalty), p_txt, fixed = TRUE)),
    any(grepl("Selected", s_txt, fixed = TRUE))
  )
}

# HL b = 2 stability & HL lambda = 0 warning
w_hl0 <- character(0)
withCallingHandlers(
  f_hl0 <- mlmfit.vs(jm_bl_small, bl, penalty = "HL", lambda = 0, b = 2),
  warning = function(w) { w_hl0 <<- c(w_hl0, conditionMessage(w)); invokeRestart("muffleWarning") }
)
stopifnot(isTRUE(f_hl0$converged), any(grepl("discontinuous unpenalized boundary", w_hl0, fixed = TRUE)))

f_hl_b2 <- mlmfit.vs(jm_bl_small, bl, penalty = "HL", lambda = 0.05, b = 2, init = "unpenalized")
stopifnot(isTRUE(f_hl_b2$converged), all(is.finite(f_hl_b2$F.Est[, "Estimate"])), is.finite(f_hl_b2$BIC))

# Duplicate lambda and boundary warnings
w_dup <- character(0)
withCallingHandlers(
  f_dup <- mlmfit.vs(jm_bl_small, bl, penalty = "LASSO", lambda = c(0.001, 0.002, 0.002)),
  warning = function(w) { w_dup <<- c(w_dup, conditionMessage(w)); invokeRestart("muffleWarning") }
)
stopifnot(nrow(f_dup$path) == 2L, any(grepl("Duplicate values", w_dup, fixed = TRUE)))

# Maxiter = 1 non-convergence warning
w_m1 <- character(0)
withCallingHandlers(
  f_m1 <- mlmfit.vs(jm_bl_small, bl, penalty = "LASSO", lambda = 0.01, Maxiter = 1),
  warning = function(w) { w_m1 <<- c(w_m1, conditionMessage(w)); invokeRestart("muffleWarning") }
)
stopifnot(identical(f_m1$converged, FALSE), any(grepl("did not converge", w_m1, fixed = TRUE)))

# Input validation errors
assert_err(mlmfit.vs(jm_bl_small, bl, penalty = "RIDGE"), "LASSO")
assert_err(mlmfit.vs(jm_bl_small, bl, lambda = -0.01), "non-negative")
assert_err(mlmfit.vs(jm_bl_small, bl, lambda = c(0.01, NA_real_)), "finite")
assert_err(mlmfit.vs(jm_bl_small, bl, lambda = c(0.01, Inf)), "finite")
assert_err(mlmfit.vs(jm_bl_small, bl, lambda = numeric(0)), "non-empty")
assert_err(mlmfit.vs(jm_bl_small, bl, penalty = "SCAD", a = 2.0), "greater than 2")
assert_err(mlmfit.vs(jm_bl_small, bl, penalty = "HL", b = 0), "positive")
assert_err(mlmfit.vs(jm_bl_small, bl, zero.tol = -1), "non-negative")
assert_err(mlmfit.vs(jm_bl_small, bl, B = c(1, 2)), "length")
assert_err(mlmfit.vs(jm_bl_small, bl, v = c(1, 2)), "length")
assert_err(mlmfit.vs(jm_bl_small, bl, theta = c(-1, 1)), "theta")
assert_err(mlmfit.vs(jm_bl_small, "not_a_df"), "data.frame")
jm_fm <- jointmodeling("mean", "FM", "log", Surv(surtime, ev) ~ CHEMO + (1 | center), "gaussian")
assert_err(mlmfit.vs(jm_fm, bl), "RespDist")
bl_dup <- transform(bl, CHEMO2 = CHEMO)
jm_rd <- jointmodeling("mean", "AFT", "log", Surv(surtime, ev) ~ CHEMO + CHEMO2 + (1 | center), "gaussian")
assert_err(mlmfit.vs(jm_rd, bl_dup), "rank-deficient")

# Sparse dgCMatrix & dense matrix Z support via native fhl_fit_aft_vs matches INTSXP group vector
Z_bl_dense <- Z_bl[[1L]]
Z_bl_sp <- Matrix::Matrix(Z_bl_dense, sparse = TRUE)
Z_bl_sp <- methods::as(Z_bl_sp, "dgCMatrix")
g_bl_int <- as.integer(factor(bl$center))
ctrl_z <- c(200.0, 1e-6, 1e-4, 1e-8)
pm_z <- rep(1L, ncol(X_bl))
c_int <- .Call("fhl_fit_aft_vs", y_bl, X_bl, as.double(bl$ev), g_bl_int, ncol(Z_bl_dense),
               NULL, 0L, 0L, 0.009, 3.7, pm_z, NULL, NULL, NULL, ctrl_z, PACKAGE = "frailtyHL")
c_sp  <- .Call("fhl_fit_aft_vs", y_bl, X_bl, as.double(bl$ev), Z_bl_sp, ncol(Z_bl_dense),
               NULL, 0L, 0L, 0.009, 3.7, pm_z, NULL, NULL, NULL, ctrl_z, PACKAGE = "frailtyHL")
c_den <- .Call("fhl_fit_aft_vs", y_bl, X_bl, as.double(bl$ev), Z_bl_dense, ncol(Z_bl_dense),
               NULL, 0L, 0L, 0.009, 3.7, pm_z, NULL, NULL, NULL, ctrl_z, PACKAGE = "frailtyHL")
stopifnot(
  max(abs(c_sp$beta - c_int$beta)) < 1e-12,
  max(abs(c_den$beta - c_int$beta)) < 1e-12,
  abs(c_sp$bic - c_int$bic) < 1e-12,
  abs(c_den$bic - c_int$bic) < 1e-12
)

# jmfit.vs(jm1, dat) error hint pointing to mlmfit.vs()
assert_err(jmfit.vs(jm_bl_small, bl), "mlmfit\\.vs")

# Native ABI guards on fhl_fit_aft_vs
y_ok <- c(1.0, 2.0, 1.5, 2.5)
X_ok <- matrix(1.0, 4L, 1L)
d_ok <- c(1.0, 0.0, 1.0, 0.0)
g_ok <- c(1L, 1L, 2L, 2L)
ctrl_ok <- c(5.0, 1e-6, 1e-4, 1e-8)
assert_err(.Call("fhl_fit_aft_vs", y_ok, X_ok, d_ok, g_ok, 2L, NULL, 0L,
                 99L, 0.01, 3.7, c(1L), NULL, NULL, NULL, ctrl_ok, PACKAGE = "frailtyHL"), "pen_type|penalty")
assert_err(.Call("fhl_fit_aft_vs", y_ok, X_ok, d_ok, g_ok, 2L, NULL, 0L,
                 0L, -0.1, 3.7, c(1L), NULL, NULL, NULL, ctrl_ok, PACKAGE = "frailtyHL"), "lambda|negative")
assert_err(.Call("fhl_fit_aft_vs", y_ok, X_ok, d_ok, g_ok, 2L, NULL, 0L,
                 0L, 0.01, 3.7, c(1L, 1L), NULL, NULL, NULL, ctrl_ok, PACKAGE = "frailtyHL"), "pen_mask|length")
assert_err(.Call("fhl_fit_aft_vs", y_ok, X_ok, d_ok, c(1L, 1L, 9L, 2L), 2L, NULL, 0L,
                 0L, 0.01, 3.7, c(1L), NULL, NULL, NULL, ctrl_ok, PACKAGE = "frailtyHL"), "Invalid|range")

options(frailtyHL.verbose = old_verb)
cat("UNIVARIATE 1-RE & 2-RE AFT VARIABLE SELECTION TESTS PASS\n")
