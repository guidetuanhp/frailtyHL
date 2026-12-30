# ==============================================================================
# Penalized Variable Selection for Univariate & Multilevel AFT Models (mlmfit.vs)
# ==============================================================================

mlmfit.vs <- function(
  jm1, data,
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
  fhl_validate_mlm_jm(jm1)
  if (missing(data) || !is.data.frame(data)) {
    stop("A 'data' data.frame argument is required in mlmfit.vs")
  }
  bars <- expandSlash(findbars(jm1[[3L]][[3L]]))
  nrand <- length(bars)
  if (!(nrand %in% c(1L, 2L))) {
    stop("mlmfit.vs supports 1 or 2 random effects")
  }
  prep <- fhl_mlm_prepare(jm1[[3L]], data, bars, allow_all_censored = FALSE)
  fhl_mlm_check_rank(prep, fn_name = "mlmfit.vs")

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

  p_tot <- ncol(prep$x_mat)
  q1 <- as.integer(prep$qq_vec[1L])
  q2 <- if (nrand == 2L) as.integer(prep$qq_vec[2L]) else 0L
  q_tot <- q1 + q2
  x_names <- prep$x_names

  pen_mask <- rep(1L, p_tot)
  if (!isTRUE(penalize.intercept) && isTRUE(prep$has_icpt)) {
    pen_mask[1L] <- 0L
  }
  if (isTRUE(standardize) && isTRUE(penalize.intercept) && isTRUE(prep$has_icpt)) {
    warning("Combining standardize = TRUE with penalize.intercept = TRUE penalizes the intercept in standardized coordinates; back-transformation can yield a nonzero original-scale intercept even when the standardized intercept is pruned to zero.")
  }

  if (isTRUE(standardize)) {
    std <- fhl_jm_vs_standardize(prep$x_mat, prep$has_icpt)
    X_fit <- std$X
    T_mat <- std$T_mat
    T_inv <- std$T_inv
    logdet_T <- sum(log(abs(diag(T_mat))))
  } else {
    X_fit <- prep$x_mat
    T_mat <- NULL
    T_inv <- NULL
    logdet_T <- 0.0
  }

  user_init_beta <- NULL
  if (!is.null(B)) {
    if (!is.numeric(B) || length(B) != p_tot || any(!is.finite(B))) {
      stop(sprintf("'B' must be a finite numeric vector of length %d", p_tot))
    }
    user_init_beta <- as.double(if (isTRUE(standardize)) as.numeric(T_inv %*% as.double(B)) else B)
  }
  user_init_v <- NULL
  if (!is.null(v)) {
    if (!is.numeric(v) || length(v) != q_tot || any(!is.finite(v))) {
      stop(sprintf("'v' must be a finite numeric vector of length %d", q_tot))
    }
    user_init_v <- as.double(v)
  }
  user_init_theta <- NULL
  if (!is.null(theta)) {
    n_th <- nrand + 1L
    if (!is.numeric(theta) || length(theta) != n_th || any(!is.finite(theta)) || any(theta <= 0)) {
      th_desc <- if (nrand == 1L) "c(alpha_h, phi_h)" else "c(alpha1_h, alpha2_h, phi_h)"
      stop(sprintf("'theta' must be a finite positive numeric vector of length %d (%s)", n_th, th_desc))
    }
    user_init_theta <- as.double(theta)
  }

  re1 <- prep$re_list[[1L]]
  re2 <- if (nrand == 2L) prep$re_list[[2L]] else NULL
  control <- as.double(c(Maxiter, 1e-6, zero.tol, 1e-8))
  call_vs <- function(pen_t, lam_vec, pen_p, b0, v0, th0) {
    .Call(
      "fhl_fit_aft_vs",
      prep$y, X_fit, prep$delta,
      re1, q1, re2, q2,
      as.integer(pen_t), as.double(lam_vec), as.double(pen_p), pen_mask,
      b0, v0, th0, control,
      PACKAGE = "frailtyHL"
    )
  }

  init_beta <- user_init_beta
  init_v <- user_init_v
  init_theta <- user_init_theta

  # For nonconvex SCAD/HL under init = "auto", warm-start from BIC-optimal LASSO (matching jmfit.vs).
  if (identical(init, "auto") && is.null(init_beta) && pen %in% c("scad", "hl") &&
      any(lambda > 0) && any(pen_mask != 0L)) {
    lasso_best <- tryCatch(
      call_vs(0L, seq(0, 0.05, by = 0.001), a, NULL, user_init_v, user_init_theta),
      error = function(e) {
        warning(sprintf("Step 0 LASSO initialization failed (%s); falling back to unpenalized initialization.",
                        conditionMessage(e)))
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
      la_theta <- as.double(c(lasso_best$alpha, lasso_best$phi))
      if (length(la_beta) == p_tot && all(is.finite(la_beta))) {
        init_beta <- la_beta
        if (is.null(init_v) && length(la_v) == q_tot && all(is.finite(la_v))) init_v <- la_v
        if (is.null(init_theta) && length(la_theta) == nrand + 1L &&
            all(is.finite(la_theta)) && all(la_theta > 0)) {
          init_theta <- la_theta
        }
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
    beta_h <- as.numeric(T_mat %*% beta_raw)
    cov_beta <- T_mat %*% cov_raw %*% t(T_mat)
    # Preserve exact zero on pruned non-intercept coordinates whose row in T_mat is diagonal.
    pruned_diag <- (beta_raw == 0.0) & (diag(cov_raw) == 0.0)
    non_icpt <- rep(TRUE, p_tot)
    if (isTRUE(prep$has_icpt)) non_icpt[1L] <- FALSE
    exact_zero <- pruned_diag & non_icpt
    beta_h[exact_zero] <- 0.0
    se_beh <- sqrt(pmax(diag(cov_beta), 0.0))
    se_beh[exact_zero] <- 0.0
    cov_beta[exact_zero, ] <- 0.0
    cov_beta[, exact_zero] <- 0.0
    path_beta <- T_mat %*% path_beta_raw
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

  alpha_vec <- as.numeric(c_fit$alpha)
  phi_h <- as.numeric(c_fit$phi)
  D.Est <- if (nrand == 1L) {
    cbind(alpha_h = alpha_vec[1L], phi_h = phi_h)
  } else {
    cbind(alpha1_h = alpha_vec[1L], alpha2_h = alpha_vec[2L], phi_h = phi_h)
  }
  V.Est <- as.numeric(c_fit$v)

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

  n_sel_vec <- as.integer(colSums(is.finite(path_beta) & path_beta != 0.0))
  path_df <- data.frame(
    lambda = as.numeric(cp$lambda),
    BIC = as.numeric(cp$bic),
    p.vh = as.numeric(cp$pv_h),
    df.eff = as.numeric(cp$df),
    n.selected = n_sel_vec,
    converged = as.logical(as.integer(cp$converged) == 1L)
  )
  selected <- x_names[is.finite(beta_h) & beta_h != 0.0]

  if (!converged_flag || !is.finite(BIC_val)) {
    if (nrow(path_df) > 1L && !any(path_df$converged)) {
      warning(sprintf(
        "mlmfit.vs did not converge at any lambda grid point; selected best finite BIC at lambda = %s after %d iterations (final error = %s, BIC = %s)",
        format(lambda.opt, digits = 4), iter, format(convergence, digits = 4), format(BIC_val, digits = 5)
      ))
    } else {
      warning(sprintf(
        "mlmfit.vs did not converge at optimal lambda = %s within %d iterations (final error = %s, BIC = %s)",
        format(lambda.opt, digits = 4), iter, format(convergence, digits = 4), format(BIC_val, digits = 5)
      ))
    }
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
    V.Est = V.Est,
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
    formula = jm1[[3L]],
    nrand = as.integer(nrand),
    model = if (nrand == 1L) "Penalized AFT Random-Effects Model" else "Penalized Multilevel AFT Random-Effects Model"
  )
  class(res) <- "mlmfit.vs"
  if (fhl_is_verbose()) print(res)
  res
}

# ------------------------------------------------------------------------------
# S3 Print and Summary Methods for mlmfit.vs Objects
# ------------------------------------------------------------------------------
fhl_mlmfit_vs_print_header <- function(x, digits = 5) {
  title <- if (!is.null(x$model)) x$model else "Penalized AFT Random-Effects Model"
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
  if (!is.null(x$formula)) {
    cat("Formula: ", deparse1(x$formula), "\n", sep = "")
  }
  if (!is.null(x$iter)) {
    st <- if (isTRUE(x$converged)) "converged" else "did not converge"
    conv_txt <- if (!is.null(x$convergence) && is.finite(x$convergence)) {
      paste0(", err = ", format(x$convergence, digits = 4))
    } else {
      ""
    }
    cat("Iterations: ", as.integer(x$iter), " (", st, conv_txt, ")\n", sep = "")
  }
}

print.mlmfit.vs <- function(x, digits = 5, ...) {
  fhl_mlmfit_vs_print_header(x, digits = digits)
  if (!is.null(x$F.Est)) {
    cat("\nEstimates for fixed effects:\n")
    print(round(x$F.Est, digits = digits))
  }
  if (!is.null(x$D.Est)) {
    cat("\nEstimates for dispersion parameters:\n")
    print(round(x$D.Est, digits = digits))
  }
  if (!is.null(x$V.Est) && length(x$V.Est) > 0L) {
    v_sum <- fhl_v_summary(x$V.Est)
    if (!is.null(v_sum)) {
      m_v <- v_sum["Mean"]
      if (abs(m_v) < 0.5 * 10^(-digits)) m_v <- 0
      cat(sprintf(
        "\nRandom effects (V.Est): %d levels (mean = %.*f, sd = %.*f)\n",
        length(x$V.Est), digits, m_v, digits, v_sum["SD"]
      ))
    }
  }
  invisible(x)
}

summary.mlmfit.vs <- function(object, ...) {
  ans <- list(
    model              = if (!is.null(object$model)) object$model else "Penalized AFT Random-Effects Model",
    formula            = object$formula,
    nrand              = object$nrand,
    penalty            = object$penalty,
    lambda.opt         = object$lambda.opt,
    a                  = object$a,
    b                  = object$b,
    penalize.intercept = object$penalize.intercept,
    standardize        = object$standardize,
    iter               = object$iter,
    convergence        = object$convergence,
    converged          = object$converged,
    F.Est              = object$F.Est,
    D.Est              = object$D.Est,
    BIC                = object$BIC,
    df.eff             = object$df.eff,
    p.vh               = object$p.vh,
    h.like             = object$h.like,
    selected           = object$selected,
    n_selected         = length(object$selected),
    n_total            = NROW(object$F.Est),
    n_levels           = length(object$V.Est),
    v_summary          = fhl_v_summary(object$V.Est)
  )
  class(ans) <- "summary.mlmfit.vs"
  ans
}

print.summary.mlmfit.vs <- function(x, digits = 5, ...) {
  fhl_mlmfit_vs_print_header(x, digits = digits)
  if (!is.null(x$F.Est)) {
    cat("\nEstimates for fixed effects:\n")
    print(round(x$F.Est, digits = digits))
  }
  if (!is.null(x$D.Est)) {
    cat("\nEstimates for dispersion parameters:\n")
    print(round(x$D.Est, digits = digits))
  }
  if (!is.null(x$h.like)) {
    cat("\nH-likelihood:\n")
    print(round(x$h.like, digits = digits))
  }
  if (!is.null(x$n_selected) && !is.null(x$n_total)) {
    cat(sprintf(
      "\nSelected terms: %d / %d (penalize.intercept = %s, standardize = %s)\n",
      as.integer(x$n_selected), as.integer(x$n_total),
      as.character(isTRUE(x$penalize.intercept)),
      as.character(isTRUE(x$standardize))
    ))
  }
  if (!is.null(x$v_summary)) {
    cat(sprintf("\nRandom effects (V.Est, %d levels):\n", as.integer(x$n_levels)))
    print(round(x$v_summary, digits = digits))
  }
  invisible(x)
}
