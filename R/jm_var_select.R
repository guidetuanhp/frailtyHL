# ==============================================================================
# Penalized Variable Selection for Joint AFT Models (jmfit.vs)
# ==============================================================================

fhl_jm_vs_standardize <- function(X, has_icpt) {
  pk <- ncol(X)
  Xs <- X
  T_mat <- diag(1.0, pk)
  T_inv <- diag(1.0, pk)
  cols <- if (isTRUE(has_icpt)) seq_len(pk)[-1L] else seq_len(pk)
  denom <- max(nrow(X) - 1L, 1L)
  for (j in cols) {
    xj <- X[, j]
    if (isTRUE(has_icpt)) {
      mu <- mean(xj)
      sdj <- stats::sd(xj)
      if (!is.finite(sdj) || sdj <= 0) stop(sprintf("Cannot standardize constant predictor in column %d", j))
      Xs[, j] <- (xj - mu) / sdj
      T_mat[j, j] <- 1.0 / sdj
      T_mat[1L, j] <- -mu / sdj
      T_inv[j, j] <- sdj
      T_inv[1L, j] <- mu
    } else {
      sdj <- sqrt(sum(xj * xj) / denom)
      if (!is.finite(sdj) || sdj <= 0) stop(sprintf("Cannot standardize zero predictor in column %d", j))
      Xs[, j] <- xj / sdj
      T_mat[j, j] <- 1.0 / sdj
      T_inv[j, j] <- sdj
    }
  }
  storage.mode(Xs) <- "double"
  list(X = Xs, T_mat = T_mat, T_inv = T_inv)
}

fhl_jm_vs_bdiag <- function(A, B) {
  n1 <- nrow(A)
  n2 <- nrow(B)
  out <- matrix(0.0, n1 + n2, n1 + n2)
  if (n1 > 0L) out[seq_len(n1), seq_len(n1)] <- A
  if (n2 > 0L) out[n1 + seq_len(n2), n1 + seq_len(n2)] <- B
  out
}

jmfit.vs <- function(
  jm1, data, jm2 = NULL, data2 = NULL,
  penalty = c("LASSO", "SCAD", "HL"),
  lambda = NULL,
  a = 3.7,
  b = 30,
  penalize.intercept = FALSE,
  standardize = FALSE,
  init = c("auto", "unpenalized"),
  B = NULL, v = NULL, theta = NULL,
  zero.tol = 1e-4,
  Maxiter = 200
) {
  if (is.null(jm2)) {
    stop("jmfit.vs requires two jointmodeling(..., RespDist = \"AFT\") submodels and two data.frames; for single-endpoint AFT variable selection, use mlmfit.vs(jm1, data, ...)")
  }
  biv <- fhl_resolve_bivariate_jm(jm1, data, jm2, data2, fn_name = "jmfit.vs")
  if (is.null(biv)) {
    stop("Invalid arguments to jmfit.vs(); supply (jm1, data1, jm2 = jm2, data2 = data2, ...) or legacy (jm1, jm2, data1, data2, ...)")
  }
  prep <- fhl_jm_aft_setup(biv$jm1, biv$jm2, biv$data1, biv$data2, fn_name = "jmfit.vs")
  p1 <- prep$p1
  p2 <- prep$p2
  lvl1 <- prep$levels
  qq <- prep$qq

  pen <- if (missing(penalty)) "lasso" else fhl_normalize_penalty(penalty)
  pen_type <- switch(pen, lasso = 0L, scad = 1L, hl = 2L)
  pen_label <- toupper(pen)

  if (!is.numeric(a) || length(a) != 1L || !is.finite(a) || a <= 2) {
    stop("'a' must be a finite numeric scalar strictly greater than 2")
  }
  if (!is.numeric(b) || length(b) != 1L || !is.finite(b) || b <= 0) {
    stop("'b' must be a finite positive numeric scalar")
  }
  if (!is.logical(penalize.intercept) || length(penalize.intercept) != 1L || is.na(penalize.intercept)) {
    stop("'penalize.intercept' must be TRUE or FALSE")
  }
  if (!is.logical(standardize) || length(standardize) != 1L || is.na(standardize)) {
    stop("'standardize' must be TRUE or FALSE")
  }
  init <- match.arg(init)
  if (!is.numeric(zero.tol) || length(zero.tol) != 1L || !is.finite(zero.tol) || zero.tol < 0) {
    stop("'zero.tol' must be a finite non-negative numeric scalar")
  }
  Maxiter <- fhl_validate_jm_maxiter(Maxiter)

  if (is.null(lambda)) {
    lambda <- switch(
      pen,
      lasso = seq(0, 0.05, by = 0.002),
      scad  = seq(0, 0.1, by = 0.005),
      hl    = seq(0.002, 0.1, length.out = 50L)
    )
  } else {
    if (!is.numeric(lambda) || length(lambda) < 1L || any(!is.finite(lambda)) || any(lambda < 0)) {
      stop("'lambda' must be a non-empty finite non-negative numeric vector")
    }
    if (anyDuplicated(lambda)) {
      warning("Duplicate values in 'lambda' were removed (keeping first occurrence).")
      lambda <- unique(lambda)
    }
  }
  lambda <- as.double(lambda)

  if (identical(pen, "hl") && any(lambda == 0)) {
    warning("For the HL penalty, penalization increases to infinity as lambda -> 0+; lambda = 0 is evaluated as a discontinuous unpenalized boundary.")
  }

  k1 <- ncol(p1$x_mat)
  k2 <- ncol(p2$x_mat)
  p_tot <- k1 + k2
  x_names <- c(p1$x_names, p2$x_names)

  pen_mask <- rep(1L, p_tot)
  if (!isTRUE(penalize.intercept)) {
    if (isTRUE(p1$has_icpt)) pen_mask[1L] <- 0L
    if (isTRUE(p2$has_icpt)) pen_mask[k1 + 1L] <- 0L
  }
  if (isTRUE(standardize) && isTRUE(penalize.intercept) && (isTRUE(p1$has_icpt) || isTRUE(p2$has_icpt))) {
    warning("Combining standardize = TRUE with penalize.intercept = TRUE penalizes the intercept in standardized coordinates; back-transformation can yield a nonzero original-scale intercept even when the standardized intercept is pruned to zero.")
  }

  if (isTRUE(standardize)) {
    s1 <- fhl_jm_vs_standardize(p1$x_mat, p1$has_icpt)
    s2 <- fhl_jm_vs_standardize(p2$x_mat, p2$has_icpt)
    X1_fit <- s1$X
    X2_fit <- s2$X
    T_full <- fhl_jm_vs_bdiag(s1$T_mat, s2$T_mat)
    T_inv_full <- fhl_jm_vs_bdiag(s1$T_inv, s2$T_inv)
    logdet_T <- sum(log(abs(diag(T_full))))
  } else {
    X1_fit <- p1$x_mat
    X2_fit <- p2$x_mat
    T_full <- NULL
    T_inv_full <- NULL
    logdet_T <- 0.0
  }

  user_init_beta <- NULL
  if (!is.null(B)) {
    if (!is.numeric(B) || length(B) != p_tot || any(!is.finite(B))) {
      stop(sprintf("'B' must be a finite numeric vector of length %d", p_tot))
    }
    user_init_beta <- as.double(if (isTRUE(standardize)) as.numeric(T_inv_full %*% as.double(B)) else B)
  }
  user_init_v <- NULL
  if (!is.null(v)) {
    if (!is.numeric(v) || length(v) != qq || any(!is.finite(v))) {
      stop(sprintf("'v' must be a finite numeric vector of length %d", qq))
    }
    v_use <- if (!is.null(names(v)) && setequal(names(v), lvl1)) v[lvl1] else v
    user_init_v <- as.double(v_use)
  }
  user_init_theta <- NULL
  if (!is.null(theta)) {
    if (!is.numeric(theta) || length(theta) != 4L || any(!is.finite(theta)) || any(theta[1:3] <= 0)) {
      stop("'theta' must be a finite numeric vector of length 4 (phi1, phi2, alpha, gamma) with phi1, phi2, alpha > 0")
    }
    user_init_theta <- as.double(theta)
  }

  control <- as.double(c(Maxiter, 1e-8, zero.tol, 1e-8, 0.0))
  call_vs <- function(pen_t, lam_vec, pen_p, b0, v0, th0) {
    .Call(
      "fhl_fit_jm_aft_vs",
      p1$y, X1_fit, p1$delta,
      p2$y, X2_fit, p2$delta,
      prep$grp1, prep$grp2, as.integer(qq),
      pen_t, as.double(lam_vec), as.double(pen_p), pen_mask,
      b0, v0, th0, control,
      PACKAGE = "frailtyHL"
    )
  }

  init_beta <- user_init_beta
  init_v <- user_init_v
  init_theta <- user_init_theta

  # For nonconvex SCAD/HL under init = "auto", warm-start positive lambdas from BIC-optimal LASSO;
  # expand the LASSO upper bound up to 4x if the optimum hits the ceiling while terms remain active.
  if (identical(init, "auto") && is.null(init_beta) && pen %in% c("scad", "hl") && any(lambda > 0) && any(pen_mask != 0L)) {
    lasso_best <- tryCatch(
      call_vs(0L, seq(0, 0.05, by = 0.001), a, NULL, user_init_v, user_init_theta),
      error = function(e) {
        warning(sprintf("Step 0 LASSO initialization failed (%s); falling back to unpenalized initialization.", conditionMessage(e)))
        NULL
      }
    )
    if (!is.null(lasso_best)) {
      ub_cur <- 0.05
      for (exp_step in seq_len(4L)) {
        pen_nz <- any(pen_mask != 0L & as.double(lasso_best$beta) != 0.0)
        if (!is.finite(lasso_best$lambda_opt) || lasso_best$lambda_opt < ub_cur - 1e-12 || !pen_nz) break
        ub_next <- ub_cur * 2.0
        ext_fit <- tryCatch(
          call_vs(0L, seq(ub_cur, ub_next, length.out = 26L)[-1L], a, NULL, user_init_v, user_init_theta),
          error = function(...) NULL
        )
        if (is.null(ext_fit) || !is.finite(ext_fit$bic)) break
        t_cur <- if (isTRUE(as.integer(lasso_best$converged) == 1L)) 2L else 1L
        t_ext <- if (isTRUE(as.integer(ext_fit$converged) == 1L)) 2L else 1L
        if (t_ext > t_cur || (t_ext == t_cur && ext_fit$bic < lasso_best$bic)) {
          lasso_best <- ext_fit
        } else {
          break
        }
        ub_cur <- ub_next
      }
      la_beta <- as.double(lasso_best$beta)
      la_v <- as.double(lasso_best$v)
      la_theta <- as.double(c(lasso_best$phi1, lasso_best$phi2, lasso_best$alpha, lasso_best$gamma))
      if (length(la_beta) == p_tot && all(is.finite(la_beta))) {
        init_beta <- la_beta
        if (is.null(init_v) && length(la_v) == qq && all(is.finite(la_v))) init_v <- la_v
        if (is.null(init_theta) && all(is.finite(la_theta)) && all(la_theta[1:3] > 0)) init_theta <- la_theta
      }
    }
  }

  pen_param <- if (pen == "scad") a else b
  c_fit <- call_vs(pen_type, lambda, pen_param, init_beta, init_v, init_theta)

  beta_raw <- as.numeric(c_fit$beta)
  cov_raw <- as.matrix(c_fit$cov_beta)
  storage.mode(cov_raw) <- "double"
  cp <- c_fit$path
  path_beta_raw <- as.matrix(cp$beta)
  storage.mode(path_beta_raw) <- "double"

  if (isTRUE(standardize)) {
    beta_h <- as.numeric(T_full %*% beta_raw)
    cov_beta <- T_full %*% cov_raw %*% t(T_full)
    # Preserve exact zero on pruned coordinates whose row in T_full is purely diagonal
    pruned_diag <- (beta_raw == 0.0) & (diag(cov_raw) == 0.0)
    non_icpt <- rep(TRUE, p_tot)
    if (isTRUE(p1$has_icpt)) non_icpt[1L] <- FALSE
    if (isTRUE(p2$has_icpt)) non_icpt[k1 + 1L] <- FALSE
    exact_zero <- pruned_diag & non_icpt
    beta_h[exact_zero] <- 0.0
    se_beh <- sqrt(pmax(diag(cov_beta), 0.0))
    se_beh[exact_zero] <- 0.0
    cov_beta[exact_zero, ] <- 0.0
    cov_beta[, exact_zero] <- 0.0
    path_beta <- T_full %*% path_beta_raw
    zero_path <- matrix(non_icpt, p_tot, ncol(path_beta_raw)) & is.finite(path_beta_raw) & (path_beta_raw == 0.0)
    path_beta[zero_path] <- 0.0
  } else {
    beta_h <- beta_raw
    cov_beta <- cov_raw
    se_beh <- as.numeric(c_fit$se)
    path_beta <- path_beta_raw
  }

  dimnames(cov_beta) <- list(x_names, x_names)
  dimnames(path_beta) <- list(x_names, format(as.numeric(cp$lambda), trim = TRUE))

  t_value <- ifelse(se_beh > 0 & is.finite(se_beh), beta_h / se_beh, NA_real_)
  p_value <- ifelse(is.finite(t_value), 2 * pnorm(abs(t_value), lower.tail = FALSE), NA_real_)

  F.Est <- cbind(beta_h, se_beh, t_value, p_value)
  colnames(F.Est) <- c("Estimate", "Std. Error", "t_value", "p_value")
  rownames(F.Est) <- x_names

  phi1_h <- as.numeric(c_fit$phi1)
  phi2_h <- as.numeric(c_fit$phi2)
  alpha_h <- as.numeric(c_fit$alpha)
  gamma_h <- as.numeric(c_fit$gamma)
  D.Est <- cbind(phi1_h, phi2_h, alpha_h, gamma_h)

  V.Est <- as.numeric(c_fit$v); names(V.Est) <- lvl1
  V.SE <- as.numeric(c_fit$se_v); names(V.SE) <- lvl1
  correlation <- as.numeric(c_fit$corr)

  h1 <- as.numeric(c_fit$h1)
  h <- as.numeric(c_fit$h)
  p.vh <- as.numeric(c_fit$pv_h)
  p.bvh <- as.numeric(c_fit$pbvh) + logdet_T
  h.like <- cbind(h1, h, p.vh, p.bvh)

  df.eff <- as.numeric(c_fit$df)
  BIC_val <- as.numeric(c_fit$bic)
  lambda.opt <- as.numeric(c_fit$lambda_opt)
  iter <- as.integer(c_fit$iter)
  convergence <- as.numeric(c_fit$conv_val)
  converged_flag <- isTRUE(as.integer(c_fit$converged) == 1L)
  inner_indef_flag <- isTRUE(as.integer(c_fit$inner_indef) == 1L)

  n_sel1_vec <- as.integer(colSums(is.finite(path_beta[seq_len(k1), , drop = FALSE]) &
                                   path_beta[seq_len(k1), , drop = FALSE] != 0.0))
  n_sel2_vec <- as.integer(colSums(is.finite(path_beta[k1 + seq_len(k2), , drop = FALSE]) &
                                   path_beta[k1 + seq_len(k2), , drop = FALSE] != 0.0))

  path_df <- data.frame(
    lambda = as.numeric(cp$lambda),
    BIC = as.numeric(cp$bic),
    p.vh = as.numeric(cp$pv_h),
    df.eff = as.numeric(cp$df),
    n.selected1 = n_sel1_vec,
    n.selected2 = n_sel2_vec,
    converged = as.logical(as.integer(cp$converged) == 1L),
    inner.indef = as.logical(as.integer(cp$inner_indef) == 1L)
  )

  b1 <- beta_h[seq_len(k1)]
  b2 <- beta_h[k1 + seq_len(k2)]
  selected <- list(
    survival1 = p1$x_names[is.finite(b1) & b1 != 0.0],
    survival2 = p2$x_names[is.finite(b2) & b2 != 0.0]
  )

  if (!converged_flag || !is.finite(BIC_val)) {
    if (nrow(path_df) > 1L && !any(path_df$converged)) {
      warning(sprintf(
        "jmfit.vs did not converge at any lambda grid point; selected best finite BIC at lambda = %s after %d iterations (final error = %s, BIC = %s)",
        format(lambda.opt, digits = 4), iter, format(convergence, digits = 4), format(BIC_val, digits = 5)
      ))
    } else {
      warning(sprintf(
        "jmfit.vs did not converge at optimal lambda = %s within %d iterations (final error = %s, BIC = %s)",
        format(lambda.opt, digits = 4), iter, format(convergence, digits = 4), format(BIC_val, digits = 5)
      ))
    }
  }
  if (inner_indef_flag) {
    warning(sprintf(
      "Penalized inner Hessian S + P'' was non-SPD at convergence for optimal lambda = %s; solution may lie at a nonconvex saddle or inflection point.",
      format(lambda.opt, digits = 4)
    ))
  }
  if (nrow(path_df) >= 2L && is.finite(lambda.opt)) {
    lam_min <- min(path_df$lambda)
    lam_max <- max(path_df$lambda)
    if (lambda.opt == lam_max) {
      warning(sprintf(
        "Optimal lambda = %s lies on the upper boundary of the tuning grid; consider extending 'lambda' upward.",
        format(lambda.opt, digits = 4)
      ))
    } else if (lambda.opt == lam_min && lam_min > 0.0) {
      warning(sprintf(
        "Optimal lambda = %s lies on the lower boundary of the tuning grid; consider extending 'lambda' toward smaller positive values.",
        format(lambda.opt, digits = 4)
      ))
    }
  }

  res <- list(
    F.Est = F.Est,
    D.Est = D.Est,
    correlation = correlation,
    V.Est = V.Est,
    V.SE = V.SE,
    cov.beta = cov_beta,
    penalty = pen_label,
    lambda.opt = lambda.opt,
    a = as.numeric(a),
    b = as.numeric(b),
    penalize.intercept = isTRUE(penalize.intercept),
    standardize = isTRUE(standardize),
    BIC = BIC_val,
    df.eff = df.eff,
    p.vh = p.vh,
    h.like = h.like,
    path = path_df,
    path.beta = path_beta,
    selected = selected,
    iter = iter,
    convergence = convergence,
    converged = converged_flag,
    inner.indef = inner_indef_flag,
    model = "Penalized Joint Model (Bivariate Survival AFT)",
    formulas = list(survival1 = biv$jm1[[3L]], survival2 = biv$jm2[[3L]]),
    submodel_p = c(survival1 = k1, survival2 = k2)
  )
  class(res) <- "jmfit.vs"
  if (fhl_is_verbose()) print(res)
  res
}

# ------------------------------------------------------------------------------
# S3 Print and Summary Methods for jmfit.vs Objects
# ------------------------------------------------------------------------------
fhl_jmfit_vs_print_header <- function(x, digits = 5) {
  title <- if (!is.null(x$model)) x$model else "Penalized Joint Model (Bivariate Survival AFT)"
  cat(title, "\n", sep = "")
  pen_info <- x$penalty
  if (identical(pen_info, "SCAD") && !is.null(x$a)) {
    pen_info <- sprintf("SCAD (a = %g)", x$a)
  } else if (identical(pen_info, "HL") && !is.null(x$b)) {
    pen_info <- sprintf("HL (b = %g)", x$b)
  }
  cat(sprintf(
    "Penalty: %s | lambda* = %s | BIC = %.*f | df = %.*f\n",
    pen_info, format(x$lambda.opt, digits = max(digits, 4L)),
    digits, x$BIC, digits, x$df.eff
  ))
}

print.jmfit.vs <- function(x, digits = 5, ...) {
  fhl_jmfit_vs_print_header(x, digits = digits)
  fhl_jmfit_print_body(x, digits = digits, show_hlike = FALSE, show_aic = FALSE, show_diag = FALSE)
  invisible(x)
}

summary.jmfit.vs <- function(object, ...) {
  n_sel <- if (!is.null(object$selected)) vapply(object$selected, length, integer(1L)) else NULL
  ans <- list(
    model              = if (!is.null(object$model)) object$model else "Penalized Joint Model (Bivariate Survival AFT)",
    penalty            = object$penalty,
    lambda.opt         = object$lambda.opt,
    a                  = object$a,
    b                  = object$b,
    penalize.intercept = object$penalize.intercept,
    standardize        = object$standardize,
    formulas           = object$formulas,
    iter               = object$iter,
    convergence        = object$convergence,
    converged          = object$converged,
    F.Est              = object$F.Est,
    submodel_p         = object$submodel_p,
    submodels          = fhl_jmfit_split_fe(object$F.Est, object$submodel_p),
    D.Est              = object$D.Est,
    correlation        = object$correlation,
    BIC                = object$BIC,
    df.eff             = object$df.eff,
    p.vh               = object$p.vh,
    h.like             = object$h.like,
    selected           = object$selected,
    n_selected         = n_sel,
    n_clusters         = length(object$V.Est),
    v_summary          = fhl_v_summary(object$V.Est),
    V.SE               = object$V.SE
  )
  class(ans) <- "summary.jmfit.vs"
  ans
}

print.summary.jmfit.vs <- function(x, digits = 5, ...) {
  fhl_jmfit_vs_print_header(x, digits = digits)
  fhl_jmfit_print_body(x, digits = digits, show_hlike = TRUE, show_aic = FALSE,
                       show_v_line = FALSE, show_diag = FALSE)
  if (!is.null(x$n_selected) && !is.null(x$submodel_p)) {
    cat(sprintf(
      "\nSelected terms: Submodel 1 = %d / %d, Submodel 2 = %d / %d (penalize.intercept = %s, standardize = %s)\n",
      as.integer(x$n_selected[1L]), as.integer(x$submodel_p[1L]),
      as.integer(x$n_selected[2L]), as.integer(x$submodel_p[2L]),
      as.character(isTRUE(x$penalize.intercept)),
      as.character(isTRUE(x$standardize))
    ))
  }
  if (!is.null(x$v_summary)) {
    cat(sprintf("\nRandom effects (V.Est, %d clusters):\n", as.integer(x$n_clusters)))
    print(round(x$v_summary, digits = digits))
  }
  invisible(x)
}
