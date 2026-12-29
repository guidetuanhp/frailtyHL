# Tests for Penalized Joint AFT + AFT Variable Selection (jmfit.vs / fhl_fit_jm_aft_vs)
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

# Pure-R independent oracle for PST 2026 penalized Joint AFT metrics:
# evaluates exact h1, h, p_v(h), active Schur complement S_A, LQA penalty D_pen,
# effective df e(lambda) = tr(M_A S_A), sandwich cov(beta_A) = M_A S_A M_A, and BIC.
eval_jm_aft_vs_oracle <- function(y1, X1, d1, g1, y2, X2, d2, g2, q,
                                  beta, v, theta, penalty, lambda, pen_mask,
                                  a = 3.7, b = 30, eps_lqa = 1e-8) {
  n1 <- nrow(X1); n2 <- nrow(X2)
  p1 <- ncol(X1); p2 <- ncol(X2); p <- p1 + p2
  b1 <- beta[seq_len(p1)]; b2 <- beta[p1 + seq_len(p2)]
  phi1 <- theta[1L]; phi2 <- theta[2L]; alpha <- theta[3L]; gamma <- theta[4L]

  mills <- function(m) {
    ls <- pnorm(m, lower.tail = FALSE, log.p = TRUE)
    lam <- exp(dnorm(m, log = TRUE) - ls)
    list(logS = ls, lam = lam, xi = lam * (lam - m))
  }

  m1 <- (y1 - drop(X1 %*% b1) - v[g1]) / sqrt(phi1)
  m2 <- (y2 - drop(X2 %*% b2) - gamma * v[g2]) / sqrt(phi2)
  mj1 <- mills(m1); mj2 <- mills(m2)

  l1 <- ifelse(d1 == 1, -0.5 * (log(2 * pi * phi1) + m1^2), mj1$logS)
  l2 <- ifelse(d2 == 1, -0.5 * (log(2 * pi * phi2) + m2^2), mj2$logS)
  h1 <- sum(l1) + sum(l2)
  h <- h1 - 0.5 * sum(log(2 * pi * alpha) + v^2 / alpha)

  W1 <- ifelse(d1 == 1, 1.0, mj1$xi) / phi1
  W2 <- ifelse(d2 == 1, 1.0, mj2$xi) / phi2

  Z1_v <- model.matrix(~ factor(g1, levels = seq_len(q)) - 1)
  Z2_v <- gamma * model.matrix(~ factor(g2, levels = seq_len(q)) - 1)
  D_v <- colSums(Z1_v * Z1_v * W1) + colSums(Z2_v * Z2_v * W2) + 1.0 / alpha
  pv_h <- h - 0.5 * sum(log(D_v / (2 * pi)))

  # LQA diagonal D_pen on each coordinate
  D_pen <- numeric(p)
  n_sub <- c(rep(n1, p1), rep(n2, p2))
  if (lambda > 0) {
    for (j in seq_len(p)) {
      if (pen_mask[j] == 0L) next
      ab <- abs(beta[j])
      if (penalty == "LASSO") {
        D_pen[j] <- n_sub[j] * lambda / (ab + eps_lqa)
      } else if (penalty == "SCAD") {
        jp <- if (ab <= lambda) lambda else max(a * lambda - ab, 0.0) / (a - 1.0)
        D_pen[j] <- n_sub[j] * jp / (ab + eps_lqa)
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

  # Active set A (all unpenalized + nonzero penalized)
  act <- which(pen_mask == 0L | beta != 0.0)
  cov_beta <- matrix(0.0, p, p)
  df_eff <- 0.0
  if (length(act) > 0L) {
    X_big <- rbind(cbind(X1, matrix(0, n1, p2)), cbind(matrix(0, n2, p1), X2))
    Z_big <- rbind(Z1_v, Z2_v)
    W_big <- c(W1, W2)
    XA <- X_big[, act, drop = FALSE]
    Hbb <- crossprod(XA, XA * W_big)
    Hbv <- crossprod(XA, Z_big * W_big)
    S_A <- Hbb - Hbv %*% (t(Hbv) / D_v)
    M_A <- solve(S_A + diag(D_pen[act], length(act)))
    df_eff <- sum(diag(M_A %*% S_A))
    cov_beta[act, act] <- M_A %*% S_A %*% M_A
  }
  n_bic <- 0.5 * (n1 + n2)
  bic <- -2.0 * pv_h + df_eff * log(n_bic)
  list(h1 = h1, h = h, pv_h = pv_h, df = df_eff, bic = bic,
       cov_beta = cov_beta, se = sqrt(pmax(diag(cov_beta), 0.0)))
}

old_verb <- getOption("frailtyHL.verbose")
options(frailtyHL.verbose = FALSE)

data(bladder, package = "frailtyHL")
bl <- subset(bladder, surtime > 0)
bl$ev1 <- as.integer(bl$status == 1L)
bl$ev2 <- as.integer(bl$status == 2L)

jm1 <- jointmodeling("mean", "AFT", "log", Surv(surtime, ev1) ~ CHEMO + AGE + SEX + TUM3CM + (1 | center), "gaussian")
jm2 <- jointmodeling("mean", "AFT", "log", Surv(surtime, ev2) ~ CHEMO + AGE + SEX + TUM3CM + (1 | center), "gaussian")

# 1. Exact equivalence at lambda = 0 vs jmfit() across LASSO, SCAD, HL
fit_jm <- jmfit(jm1, bl, jm2 = jm2, data2 = bl, Maxiter = 200)
for (pen in c("LASSO", "SCAD", "HL")) {
  out_q <- capture.output(
    fit0 <- jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl, penalty = pen, lambda = 0, Maxiter = 200)
  )
  stopifnot(
    length(out_q) == 0L,
    inherits(fit0, "jmfit.vs"),
    isTRUE(fit0$converged),
    identical(fit0$penalty, pen),
    max(abs(fit0$F.Est[, "Estimate"] - fit_jm$F.Est[, "Estimate"])) < 1e-8,
    max(abs(fit0$F.Est[, "Std. Error"] - fit_jm$F.Est[, "Std. Error"])) < 1e-8,
    max(abs(fit0$D.Est - fit_jm$D.Est)) < 1e-8,
    max(abs(fit0$V.Est - fit_jm$V.Est)) < 1e-8,
    max(abs(fit0$V.SE - fit_jm$V.SE)) < 1e-8,
    abs(fit0$correlation - fit_jm$correlation) < 1e-9,
    abs(fit0$h.like[1L, "h1"] - fit_jm$h.like[1L, "h1"]) < 1e-8,
    abs(fit0$h.like[1L, "h"] - fit_jm$h.like[1L, "h"]) < 1e-8,
    abs(fit0$h.like[1L, "p.bvh"] - fit_jm$h.like[1L, "p.bvh"]) < 1e-8
  )
}

# 2. Pure-R independent oracle check for LASSO, SCAD, HL (p_v(h), df, BIC, sandwich cov & SE)
X_bl <- model.matrix(~ CHEMO + AGE + SEX + TUM3CM, data = bl)
g_bl <- as.integer(factor(bl$center))
q_bl <- max(g_bl)
y_bl <- log(bl$surtime)
pm_noint <- c(0L, rep(1L, ncol(X_bl) - 1L), 0L, rep(1L, ncol(X_bl) - 1L))
pm_all   <- rep(1L, 2L * ncol(X_bl))

oracle_cases <- list(
  list(pen = "LASSO", lam = 0.015, pint = FALSE, pm = pm_noint),
  list(pen = "LASSO", lam = 0.015, pint = TRUE,  pm = pm_all),
  list(pen = "SCAD",  lam = 0.08,  pint = FALSE, pm = pm_noint),
  list(pen = "SCAD",  lam = 0.08,  pint = TRUE,  pm = pm_all),
  list(pen = "HL",    lam = 0.04,  pint = FALSE, pm = pm_noint),
  list(pen = "HL",    lam = 0.04,  pint = TRUE,  pm = pm_all)
)
for (cs in oracle_cases) {
  fv <- jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl,
                 penalty = cs$pen, lambda = cs$lam,
                 penalize.intercept = cs$pint, init = "unpenalized", Maxiter = 200)
  or <- eval_jm_aft_vs_oracle(
    y_bl, X_bl, bl$ev1, g_bl, y_bl, X_bl, bl$ev2, g_bl, q_bl,
    beta = fv$F.Est[, "Estimate"], v = fv$V.Est, theta = as.numeric(fv$D.Est[1L, ]),
    penalty = cs$pen, lambda = cs$lam, pen_mask = cs$pm
  )
  stopifnot(
    isTRUE(fv$converged),
    abs(fv$h.like[1L, "h1"] - or$h1) < 1e-9,
    abs(fv$h.like[1L, "h"] - or$h) < 1e-9,
    abs(fv$p.vh - or$pv_h) < 1e-9,
    abs(fv$df.eff - or$df) < 1e-8,
    abs(fv$BIC - or$bic) < 1e-8,
    max(abs(fv$cov.beta - or$cov_beta)) < 1e-8,
    max(abs(fv$F.Est[, "Std. Error"] - or$se)) < 1e-8
  )
}

# 3. standardize = TRUE vs FALSE exact invariance at lambda = 0 (including intercept SE!),
#    and exact equivalence to manual pre-standardization at lambda > 0
bl_sc <- transform(bl, AGE_BIG = 1000 + 25 * AGE)
jm1_sc <- jointmodeling("mean", "AFT", "log", Surv(surtime, ev1) ~ CHEMO + AGE_BIG + SEX + (1 | center), "gaussian")
jm2_sc <- jointmodeling("mean", "AFT", "log", Surv(surtime, ev2) ~ CHEMO + AGE_BIG + SEX + (1 | center), "gaussian")

f0_raw <- jmfit.vs(jm1_sc, bl_sc, jm2 = jm2_sc, data2 = bl_sc,
                   penalty = "LASSO", lambda = 0, standardize = FALSE)
f0_std <- jmfit.vs(jm1_sc, bl_sc, jm2 = jm2_sc, data2 = bl_sc,
                   penalty = "LASSO", lambda = 0, standardize = TRUE)
stopifnot(
  max(abs(f0_std$F.Est[, "Estimate"] - f0_raw$F.Est[, "Estimate"])) < 1e-7,
  max(abs(f0_std$F.Est[, "Std. Error"] - f0_raw$F.Est[, "Std. Error"])) < 1e-7,
  max(abs(f0_std$cov.beta - f0_raw$cov.beta)) < 1e-7,
  max(abs(f0_std$D.Est - f0_raw$D.Est)) < 1e-7,
  max(abs(f0_std$V.Est - f0_raw$V.Est)) < 1e-7,
  abs(f0_std$p.vh - f0_raw$p.vh) < 1e-7,
  abs(f0_std$h.like[1L, "p.bvh"] - f0_raw$h.like[1L, "p.bvh"]) < 1e-7,
  abs(f0_std$BIC - f0_raw$BIC) < 1e-7
)

# At lambda > 0, standardize = TRUE matches manual scale() + linear back-transform
bl_man <- transform(bl_sc,
                    CHEMO = as.numeric(scale(CHEMO)),
                    AGE_BIG = as.numeric(scale(AGE_BIG)),
                    SEX = as.numeric(scale(SEX)))
f_std_p <- jmfit.vs(jm1_sc, bl_sc, jm2 = jm2_sc, data2 = bl_sc,
                    penalty = "LASSO", lambda = 0.012, standardize = TRUE)
f_man_p <- jmfit.vs(jm1_sc, bl_man, jm2 = jm2_sc, data2 = bl_man,
                    penalty = "LASSO", lambda = 0.012, standardize = FALSE)
s_age <- sd(bl_sc$AGE_BIG)
stopifnot(
  abs(f_std_p$F.Est[3L, "Estimate"] * s_age - f_man_p$F.Est[3L, "Estimate"]) < 1e-9,
  abs(f_std_p$F.Est[3L, "Std. Error"] * s_age - f_man_p$F.Est[3L, "Std. Error"]) < 1e-9,
  abs(f_std_p$BIC - f_man_p$BIC) < 1e-9,
  max(abs(f_std_p$D.Est - f_man_p$D.Est)) < 1e-9
)

# 4. Modern vs legacy calling conventions, print & summary methods
f_mod <- jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl, penalty = "scad", lambda = c(0, 0.05, 0.09), init = "unpenalized")
f_leg <- jmfit.vs(jm1, jm2, bl, bl, penalty = "SCAD", lambda = c(0, 0.05, 0.09), init = "unpenalized")
stopifnot(
  identical(f_mod$F.Est, f_leg$F.Est),
  identical(f_mod$D.Est, f_leg$D.Est),
  identical(f_mod$BIC, f_leg$BIC),
  identical(f_mod$lambda.opt, f_leg$lambda.opt),
  identical(f_mod$selected, f_leg$selected)
)
p_txt <- capture.output(print(f_mod))
sm_vs <- summary(f_mod)
s_txt <- capture.output(print(sm_vs))
stopifnot(
  inherits(sm_vs, "summary.jmfit.vs"),
  any(grepl("Penalty: SCAD", p_txt, fixed = TRUE)),
  any(grepl("Selected terms:", s_txt, fixed = TRUE)),
  any(grepl("Correlation between latent log event times", s_txt, fixed = TRUE))
)

# 5. Sparsity recovery, penalize.intercept FALSE vs TRUE, huge lambda -> all penalized zeroed
set.seed(202607L)
q_sp <- 25L; ni_sp <- 12L; n_sp <- q_sp * ni_sp
id_sp <- rep(seq_len(q_sp), each = ni_sp)
v_sp <- rnorm(q_sp, 0, sqrt(0.4))
X_sp <- matrix(rnorm(n_sp * 6L), n_sp, 6L)
colnames(X_sp) <- paste0("x", 1:6)
lt1 <- 2.0 + 0.9 * X_sp[, 1L] - 0.8 * X_sp[, 2L] + v_sp[id_sp] + rnorm(n_sp, 0, sqrt(1.0))
lt2 <- 2.2 - 0.8 * X_sp[, 1L] + 0.9 * X_sp[, 3L] + 0.8 * v_sp[id_sp] + rnorm(n_sp, 0, sqrt(1.0))
cc <- runif(n_sp, 0, 45)
tt <- exp(pmin(lt1, lt2))
st <- ifelse(tt <= cc, ifelse(lt1 <= lt2, 1L, 2L), 0L)
df_sp <- data.frame(id = id_sp, time = pmin(tt, cc), e1 = as.integer(st == 1L), e2 = as.integer(st == 2L), X_sp)

jm_sp1 <- jointmodeling("mean", "AFT", "log", Surv(time, e1) ~ x1 + x2 + x3 + x4 + x5 + x6 + (1 | id), "gaussian")
jm_sp2 <- jointmodeling("mean", "AFT", "log", Surv(time, e2) ~ x1 + x2 + x3 + x4 + x5 + x6 + (1 | id), "gaussian")

# Huge lambda with penalize.intercept = FALSE keeps intercepts, zeros all slopes
f_huge_no <- jmfit.vs(jm_sp1, df_sp, jm2 = jm_sp2, data2 = df_sp,
                      penalty = "LASSO", lambda = 5.0, penalize.intercept = FALSE)
stopifnot(
  isTRUE(f_huge_no$converged),
  f_huge_no$F.Est[1L, "Estimate"] != 0,
  f_huge_no$F.Est[8L, "Estimate"] != 0,
  all(f_huge_no$F.Est[2:7, "Estimate"] == 0),
  all(f_huge_no$F.Est[9:14, "Estimate"] == 0),
  all(f_huge_no$F.Est[2:7, "Std. Error"] == 0),
  all(is.na(f_huge_no$F.Est[2:7, "t_value"]))
)

# Huge lambda with penalize.intercept = TRUE zeros ALL coordinates (|A| == 0 edge case)
f_huge_yes <- jmfit.vs(jm_sp1, df_sp, jm2 = jm_sp2, data2 = df_sp,
                       penalty = "LASSO", lambda = 5.0, penalize.intercept = TRUE)
stopifnot(
  isTRUE(f_huge_yes$converged),
  all(f_huge_yes$F.Est[, "Estimate"] == 0),
  all(f_huge_yes$F.Est[, "Std. Error"] == 0),
  abs(f_huge_yes$df.eff) < 1e-12,
  is.finite(f_huge_yes$BIC)
)

# Path monotonicity: LASSO total active count weakly decreases from lambda = 0 to lambda = 5
f_mono <- jmfit.vs(jm_sp1, df_sp, jm2 = jm_sp2, data2 = df_sp,
                   penalty = "LASSO", lambda = c(0, 0.02, 0.1, 5.0), penalize.intercept = FALSE)
tot_sel <- f_mono$path$n.selected1 + f_mono$path$n.selected2
stopifnot(
  nrow(f_mono$path) == 4L,
  ncol(f_mono$path.beta) == 4L,
  tot_sel[1L] >= tot_sel[4L],
  tot_sel[4L] == 2L
)

# True signal recovery via SCAD & HL on synthetic data
f_scad_sp <- jmfit.vs(jm_sp1, df_sp, jm2 = jm_sp2, data2 = df_sp,
                      penalty = "SCAD", lambda = seq(0.02, 0.25, by = 0.02),
                      penalize.intercept = FALSE)
f_hl_sp   <- jmfit.vs(jm_sp1, df_sp, jm2 = jm_sp2, data2 = df_sp,
                      penalty = "HL", lambda = seq(0.01, 0.20, by = 0.02),
                      penalize.intercept = FALSE)
stopifnot(
  all(c("(Intercept)", "x1", "x2") %in% f_scad_sp$selected$survival1),
  all(c("(Intercept)", "x1", "x3") %in% f_scad_sp$selected$survival2),
  all(c("(Intercept)", "x1", "x2") %in% f_hl_sp$selected$survival1),
  all(c("(Intercept)", "x1", "x3") %in% f_hl_sp$selected$survival2)
)

# 6. init = "auto" vs "unpenalized" vs custom B, v, theta
f_unp_init <- jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl,
                       penalty = "SCAD", lambda = 0.08, init = "unpenalized")
f_cust_init <- jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl,
                        penalty = "SCAD", lambda = 0.08,
                        B = as.numeric(fit_jm$F.Est[, "Estimate"]),
                        v = fit_jm$V.Est,
                        theta = as.numeric(fit_jm$D.Est[1L, ]))
stopifnot(
  isTRUE(f_unp_init$converged),
  isTRUE(f_cust_init$converged),
  max(abs(f_unp_init$F.Est[, "Estimate"] - f_cust_init$F.Est[, "Estimate"])) < 1e-7,
  abs(f_unp_init$BIC - f_cust_init$BIC) < 1e-7
)

# 7. General bivariate AFT: n1 != n2, X1 != X2, permuted cluster levels
set.seed(202608L)
q_g <- 20L
cl_g <- paste0("H", sprintf("%02d", seq_len(q_g)))
v_g <- rnorm(q_g, 0, sqrt(0.35))
g1_i <- c(seq_len(q_g), sample(seq_len(q_g), 140L, replace = TRUE))
g2_i <- c(seq_len(q_g), sample(seq_len(q_g), 190L, replace = TRUE))
x1a <- rnorm(length(g1_i)); x1b <- rnorm(length(g1_i))
y1l <- 2.0 + 0.7 * x1a + v_g[g1_i] + rnorm(length(g1_i), 0, sqrt(0.8))
c1l <- rnorm(length(g1_i), 2.9, 1.0)
df1 <- data.frame(cid = factor(cl_g[g1_i], levels = cl_g),
                  t1 = exp(pmin(y1l, c1l)), d1 = as.integer(y1l <= c1l), x1a = x1a, x1b = x1b)

x2a <- rnorm(length(g2_i)); x2b <- rnorm(length(g2_i)); x2c <- rnorm(length(g2_i))
y2l <- 1.6 - 0.6 * x2a - 0.9 * v_g[g2_i] + rnorm(length(g2_i), 0, sqrt(0.7))
c2l <- rnorm(length(g2_i), 2.5, 1.0)
df2 <- data.frame(cid = factor(cl_g[g2_i], levels = cl_g),
                  t2 = exp(pmin(y2l, c2l)), d2 = as.integer(y2l <= c2l), x2a = x2a, x2b = x2b, x2c = x2c)
df2_perm <- df2[sample(nrow(df2)), ]
df2_perm$cid <- factor(as.character(df2_perm$cid), levels = rev(cl_g))

jmg1 <- jointmodeling("mean", "AFT", "log", Surv(t1, d1) ~ x1a + x1b + (1 | cid), "gaussian")
jmg2 <- jointmodeling("mean", "AFT", "log", Surv(t2, d2) ~ x2a + x2b + x2c + (1 | cid), "gaussian")
fg1 <- jmfit.vs(jmg1, df1, jm2 = jmg2, data2 = df2, penalty = "LASSO", lambda = 0.02)
fg2 <- jmfit.vs(jmg1, df1, jm2 = jmg2, data2 = df2_perm, penalty = "LASSO", lambda = 0.02)
stopifnot(
  isTRUE(fg1$converged),
  max(abs(fg1$F.Est[, "Estimate"] - fg2$F.Est[, "Estimate"])) < 1e-10,
  max(abs(fg1$D.Est - fg2$D.Est)) < 1e-10,
  max(abs(fg1$V.Est - fg2$V.Est[names(fg1$V.Est)])) < 1e-10,
  abs(fg1$BIC - fg2$BIC) < 1e-10
)

# 8. Maxiter = 1 warning & input validation / ABI guard checks
w_m1 <- character(0)
withCallingHandlers(
  f_m1 <- jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl, penalty = "LASSO", lambda = 0.01, Maxiter = 1),
  warning = function(w) { w_m1 <<- c(w_m1, conditionMessage(w)); invokeRestart("muffleWarning") }
)
stopifnot(identical(f_m1$converged, FALSE), any(grepl("did not converge", w_m1, fixed = TRUE)))

assert_err(jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl, penalty = "RIDGE"), "LASSO")
assert_err(jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl, lambda = -0.01), "non-negative")
assert_err(jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl, lambda = c(0.01, NA_real_)), "finite")
assert_err(jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl, lambda = c(0.01, Inf)), "finite")
assert_err(jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl, lambda = numeric(0)), "non-empty")
assert_err(jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl, penalty = "SCAD", a = 2.0), "greater than 2")
assert_err(jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl, penalty = "HL", b = 0), "positive")
assert_err(jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl, zero.tol = -1), "non-negative")
assert_err(jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl, B = c(1, 2)), "length")
assert_err(jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl, theta = c(-1, 1, 1, 0)), "theta")
assert_err(jmfit.vs(jm1, bl), "requires two")

# 9. Small-scale covariate parity at lambda = 0 with standardize = FALSE
bl_tiny <- transform(bl, AGE_TINY = AGE * 1e-6)
jm1_tiny <- jointmodeling("mean", "AFT", "log", Surv(surtime, ev1) ~ CHEMO + AGE_TINY + (1 | center), "gaussian")
jm2_tiny <- jointmodeling("mean", "AFT", "log", Surv(surtime, ev2) ~ CHEMO + AGE_TINY + (1 | center), "gaussian")
fit_jm_tiny <- jmfit(jm1_tiny, bl_tiny, jm2 = jm2_tiny, data2 = bl_tiny, Maxiter = 200)
fit_vs_tiny <- jmfit.vs(jm1_tiny, bl_tiny, jm2 = jm2_tiny, data2 = bl_tiny,
                        penalty = "LASSO", lambda = 0, standardize = FALSE, Maxiter = 200)
stopifnot(
  isTRUE(fit_vs_tiny$converged),
  max(abs(fit_vs_tiny$F.Est[, "Estimate"] - fit_jm_tiny$F.Est[, "Estimate"])) < 1e-5,
  max(abs(fit_vs_tiny$F.Est[, "Std. Error"] - fit_jm_tiny$F.Est[, "Std. Error"])) < 1e-5,
  max(abs(fit_vs_tiny$D.Est - fit_jm_tiny$D.Est)) < 1e-8,
  abs(fit_vs_tiny$h.like[1L, "p.bvh"] - fit_jm_tiny$h.like[1L, "p.bvh"]) < 1e-8
)

# 10. HL b = 2 stability, HL lambda = 0 warning, duplicate lambda & boundary warnings,
#     and standardize + penalize.intercept selection consistency
w_hl0 <- character(0)
withCallingHandlers(
  f_hl0 <- jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl, penalty = "HL", lambda = 0, b = 2),
  warning = function(w) { w_hl0 <<- c(w_hl0, conditionMessage(w)); invokeRestart("muffleWarning") }
)
stopifnot(
  isTRUE(f_hl0$converged),
  any(grepl("discontinuous unpenalized boundary", w_hl0, fixed = TRUE))
)
f_hl_b2 <- jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl, penalty = "HL", lambda = 0.05, b = 2, init = "unpenalized")
stopifnot(isTRUE(f_hl_b2$converged), all(is.finite(f_hl_b2$F.Est[, "Estimate"])), is.finite(f_hl_b2$BIC))

w_dup <- character(0)
withCallingHandlers(
  f_dup <- jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl, penalty = "LASSO", lambda = c(0.001, 0.002, 0.002)),
  warning = function(w) { w_dup <<- c(w_dup, conditionMessage(w)); invokeRestart("muffleWarning") }
)
stopifnot(
  nrow(f_dup$path) == 2L,
  any(grepl("Duplicate values", w_dup, fixed = TRUE)),
  any(grepl("boundary", w_dup, fixed = TRUE))
)

w_si <- character(0)
withCallingHandlers(
  f_si <- jmfit.vs(jm1, bl, jm2 = jm2, data2 = bl, penalty = "LASSO", lambda = 0.05,
                   standardize = TRUE, penalize.intercept = TRUE),
  warning = function(w) { w_si <<- c(w_si, conditionMessage(w)); invokeRestart("muffleWarning") }
)
opt_row <- which(f_si$path$lambda == f_si$lambda.opt)[1L]
stopifnot(
  any(grepl("standardized coordinates", w_si, fixed = TRUE)),
  identical(f_si$path$n.selected1[opt_row], length(f_si$selected$survival1)),
  identical(f_si$path$n.selected2[opt_row], length(f_si$selected$survival2))
)

jm_fm <- jointmodeling("mean", "FM", "log", Surv(surtime, ev1) ~ CHEMO + (1 | center), "gaussian")
assert_err(jmfit.vs(jm_fm, bl, jm2 = jm2, data2 = bl), "RespDist")

# Native ABI guards on fhl_fit_jm_aft_vs
y_ok <- c(1.0, 2.0, 1.5, 2.5)
X_ok <- matrix(1.0, 4L, 1L)
d_ok <- c(1.0, 0.0, 1.0, 0.0)
g_ok <- c(1L, 1L, 2L, 2L)
ctrl_ok <- c(5.0, 1e-8, 1e-4, 1e-8, 0.0)
assert_err(.Call("fhl_fit_jm_aft_vs", y_ok, X_ok, d_ok, y_ok, X_ok, d_ok, g_ok, g_ok, 2L,
                 99L, 0.01, 3.7, c(1L, 1L), NULL, NULL, NULL, ctrl_ok, PACKAGE = "frailtyHL"), "pen_type|penalty")
assert_err(.Call("fhl_fit_jm_aft_vs", y_ok, X_ok, d_ok, y_ok, X_ok, d_ok, g_ok, g_ok, 2L,
                 0L, -0.1, 3.7, c(1L, 1L), NULL, NULL, NULL, ctrl_ok, PACKAGE = "frailtyHL"), "lambda|negative")
assert_err(.Call("fhl_fit_jm_aft_vs", y_ok, X_ok, d_ok, y_ok, X_ok, d_ok, g_ok, g_ok, 2L,
                 0L, 0.01, 3.7, c(1L), NULL, NULL, NULL, ctrl_ok, PACKAGE = "frailtyHL"), "pen_mask|length")
assert_err(.Call("fhl_fit_jm_aft_vs", y_ok, X_ok, d_ok, y_ok, X_ok, d_ok, c(1L, 1L, 9L, 2L), g_ok, 2L,
                 0L, 0.01, 3.7, c(1L, 1L), NULL, NULL, NULL, ctrl_ok, PACKAGE = "frailtyHL"), "out of range")

options(frailtyHL.verbose = old_verb)
cat("JOINT AFT + AFT VARIABLE SELECTION TESTS PASS\n")
