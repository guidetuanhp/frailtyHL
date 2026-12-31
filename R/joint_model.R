# ==============================================================================
# Joint Modeling Engine (jointmodeling, jmfit, jmfit2, jmfit3, jmfit_FM, jmfit_AFT)
# ==============================================================================
jointmodeling <- function(
  Model = "mean", RespDist = "gaussian", Link = NULL, LinPred = "constant", RandDist = NULL,
  Offset = NULL
) {
  if (!is.character(Model) || length(Model) != 1L || is.na(Model) || Model != "mean") {
    stop("Only Model = \"mean\" is supported in jointmodeling()")
  }
  if (!is.character(RespDist) || length(RespDist) != 1L || is.na(RespDist) ||
      !(RespDist %in% c("gaussian", "AFT", "FM"))) {
    stop("Unsupported 'RespDist' in jointmodeling(); expected \"gaussian\", \"AFT\", or \"FM\"")
  }
  if (is.null(Link)) {
    Link <- if (RespDist == "gaussian") "identity" else "log"
  }
  if (!is.character(Link) || length(Link) != 1L || is.na(Link) || !(Link %in% c("identity", "log"))) {
    stop("Unsupported 'Link' in jointmodeling(); expected \"identity\" or \"log\"")
  }
  if (RespDist == "gaussian" && Link != "identity") {
    stop("For RespDist = \"gaussian\", Link must be \"identity\"")
  }
  if (RespDist %in% c("AFT", "FM") && Link != "log") {
    stop("For RespDist = \"AFT\" or \"FM\", Link must be \"log\"")
  }
  if (!is.null(RandDist) && (!is.character(RandDist) || length(RandDist) != 1L || is.na(RandDist) ||
      RandDist != "gaussian")) {
    stop("Unsupported 'RandDist' in jointmodeling(); expected NULL or \"gaussian\"")
  }
  out <- list(Model, Link, LinPred, RandDist, Offset)
  attr(out, "RespDist") <- RespDist
  out
}

fhl_validate_jm_maxiter <- function(Maxiter) {
  if (!is.numeric(Maxiter) || length(Maxiter) != 1L || is.na(Maxiter) ||
      !is.finite(Maxiter) || Maxiter < 1 || Maxiter > .Machine$integer.max ||
      Maxiter != floor(Maxiter)) {
    stop("'Maxiter' must be a finite integer between 1 and .Machine$integer.max")
  }
  as.integer(Maxiter)
}

fhl_validate_exact_deriv <- function(exact.deriv) {
  if (!is.logical(exact.deriv) || length(exact.deriv) != 1L || is.na(exact.deriv)) {
    stop("'exact.deriv' must be TRUE or FALSE")
  }
  isTRUE(exact.deriv)
}

fhl_validate_jm_component <- function(comp, name = "jm", allowed_resp = NULL) {
  if (!is.list(comp) || length(comp) < 3L || !inherits(comp[[3L]], "formula")) {
    stop(sprintf("Invalid '%s' jointmodeling specification", name))
  }
  if (!identical(comp[[1L]], "mean")) {
    stop(sprintf("Only Model = \"mean\" is supported for '%s'", name))
  }
  if (!is.null(comp[[2L]]) && !(comp[[2L]] %in% c("identity", "log"))) {
    stop(sprintf("Unsupported 'Link' in '%s'", name))
  }
  if (length(comp) >= 4L && !is.null(comp[[4L]]) && !identical(comp[[4L]], "gaussian")) {
    stop(sprintf("Unsupported 'RandDist' in '%s'; expected NULL or \"gaussian\"", name))
  }
  if (length(comp) >= 5L && !is.null(comp[[5L]])) {
    stop("'Offset' in jointmodeling() is not supported in jmfit")
  }
  rd <- attr(comp, "RespDist", exact = TRUE)
  if (!is.null(allowed_resp)) {
    if (is.null(rd)) {
      stop(sprintf("Missing 'RespDist' attribute on '%s'; construct submodels with jointmodeling()", name))
    }
    if (!(rd %in% allowed_resp)) {
      if (identical(rd, "AFT") && identical(allowed_resp, "FM")) {
        stop(sprintf("RespDist = \"AFT\" is not supported for Cox-only '%s' in jmfit(); use RespDist = \"FM\" for Cox frailty submodels, or supply RespDist = \"AFT\" for both submodels", name))
      }
      stop(sprintf("Unsupported RespDist '%s' for '%s' in this joint model", rd, name))
    }
  }
  invisible(TRUE)
}

fhl_align_cluster_Z <- function(Z_ref, Z_other, label1 = "model 1", label2 = "model 2") {
  c1 <- colnames(Z_ref)
  c2 <- colnames(Z_other)
  if (is.null(c1) || is.null(c2)) {
    stop(sprintf("Missing cluster column names between %s and %s", label1, label2))
  }
  if (anyDuplicated(c1) || anyDuplicated(c2)) {
    stop(sprintf("Duplicated random-effect cluster column names between %s and %s (random slopes are not supported in jmfit)", label1, label2))
  }
  if (length(c1) != length(c2) || !setequal(c1, c2)) {
    missing_in_2 <- setdiff(c1, c2)
    missing_in_1 <- setdiff(c2, c1)
    stop(sprintf(
      "Random-effect cluster IDs do not match between %s and %s (missing in %s: %d; missing in %s: %d)",
      label1, label2, label2, length(missing_in_2), label1, length(missing_in_1)
    ))
  }
  if (identical(c1, c2)) {
    return(Z_other)
  }
  Z_other[, match(c1, c2), drop = FALSE]
}

# Resolve modern (jm1, data1, jm2, data2) vs legacy (jm1, jm2, data1, data2)
fhl_resolve_bivariate_jm <- function(jm1, data, jm2, data2, fn_name = "jmfit") {
  if (is.data.frame(data) && is.list(jm2) && length(jm2) >= 3L && inherits(jm2[[3L]], "formula")) {
    if (is.null(data2) || !is.data.frame(data2)) {
      stop(sprintf("%s requires 'data2' as a data.frame corresponding to 'jm2'", fn_name))
    }
    return(list(jm1 = jm1, jm2 = jm2, data1 = data, data2 = data2))
  }
  if (is.list(data) && !is.data.frame(data) && length(data) >= 3L && inherits(data[[3L]], "formula")) {
    if (!is.data.frame(jm2) || is.null(data2) || !is.data.frame(data2)) {
      stop(sprintf("Legacy %s(jm1, jm2, data1, data2) requires data.frame inputs for both survival datasets", fn_name))
    }
    return(list(jm1 = jm1, jm2 = data, data1 = jm2, data2 = data2))
  }
  NULL
}

# ------------------------------------------------------------------------------
# Joint Modeling Dispatcher (jmfit)
# ------------------------------------------------------------------------------
jmfit <- function(jm1, data1, jm2 = NULL, data2 = NULL, Maxiter = 200) {
  Maxiter <- fhl_validate_jm_maxiter(Maxiter)
  exact.deriv <- fhl_validate_exact_deriv(getOption("frailtyHL.exact.deriv", FALSE))
  if (is.null(jm2)) {
    if (!is.list(data1) || is.data.frame(data1) || length(data1) < 2L ||
        !is.data.frame(data1[[1L]]) || !is.data.frame(data1[[2L]])) {
      stop("For jmfit2/jmfit3, 'data1' must be a list of two data.frames: list(data_conti, data_surv)")
    }
    kkk <- length(jm1)
    if (kkk == 2L) return(jmfit2(jm1[[1L]], jm1[[2L]], data1[[1L]], data1[[2L]], Maxiter, exact.deriv = exact.deriv))
    if (kkk == 3L) return(jmfit3(jm1[[1L]], jm1[[2L]], jm1[[3L]], data1[[1L]], data1[[2L]], Maxiter, exact.deriv = exact.deriv))
    stop("Unsupported number of joint-modeling components in 'jm1'")
  }
  biv <- fhl_resolve_bivariate_jm(jm1, data1, jm2, data2, fn_name = "jmfit")
  if (!is.null(biv)) {
    if (identical(attr(biv$jm1, "RespDist", exact = TRUE), "AFT") &&
        identical(attr(biv$jm2, "RespDist", exact = TRUE), "AFT")) {
      return(jmfit_AFT(biv$jm1, biv$jm2, biv$data1, biv$data2, Maxiter))
    }
    return(jmfit_FM(biv$jm1, biv$jm2, biv$data1, biv$data2, Maxiter, exact.deriv = exact.deriv))
  }
  stop("Invalid arguments to jmfit(); supply (list(jm1, jm2[, jm3]), list(data_conti, data_surv)) or (jm1, data1, jm2 = jm2, data2 = data2)")
}

# ------------------------------------------------------------------------------
# Gaussian + Cox Frailty Joint Model Estimator (jmfit2)
# ------------------------------------------------------------------------------
jmfit2 <- function(jm1, jm2, data_conti, data_surv, Maxiter = 200,
                   exact.deriv = getOption("frailtyHL.exact.deriv", FALSE)) {
  Maxiter <- fhl_validate_jm_maxiter(Maxiter)
  exact.deriv <- fhl_validate_exact_deriv(exact.deriv)
  fhl_validate_jm_component(jm1, "jm1", allowed_resp = "gaussian")
  fhl_validate_jm_component(jm2, "jm2", allowed_resp = "FM")
  res1 <- design_hglm(jm1[[3L]], DataMain = data_conti, sparse = TRUE)
  res2 <- design_frailtyHL(jm2[[3L]], data = data_surv, caller_env = environment())

  if (is.null(res1[[3L]]) || length(res1[[7L]]) != 1L || length(res2[[4L]]) != 1L || ncol(res1[[3L]]) != ncol(res2[[4L]][[1L]])) {
    stop("jmfit2 requires matching single random-effect cluster structure between longitudinal and survival models")
  }
  Z2_aligned <- fhl_align_cluster_Z(res1[[3L]], res2[[4L]][[1L]], "jm1", "jm2")

  X1_mat <- as.matrix(res1[[2L]]); storage.mode(X1_mat) <- "double"
  X2_mat <- as.matrix(res2[[2L]]); storage.mode(X2_mat) <- "double"
  if (ncol(X1_mat) + ncol(X2_mat) < 1L) {
    stop("jmfit2 requires at least one fixed-effect covariate (p >= 1)")
  }
  fhl_check_lmm_design_rank(
    X1_mat,
    fn_name = "jmfit2",
    has_icpt = length(res1[[8L]]) > 0L && identical(res1[[8L]][1L], "(Intercept)")
  )
  fhl_check_cox_design_rank(X2_mat, fn_name = "jmfit2")

  c_fit <- .Call(
    "fhl_fit_jm_cox1",
    as.double(res1[[1L]]), X1_mat, res1[[3L]],
    as.double(res2[[3L]]), X2_mat, Z2_aligned,
    as.double(res2[[8L]]), res2[[5L]], as.integer(res2[[6L]]),
    as.double(res2[[9L]]), as.double(res2[[11L]]), as.integer(Maxiter),
    as.integer(isTRUE(exact.deriv)),
    PACKAGE = "frailtyHL"
  )
  beta_h <- c_fit[[1L]]
  se_beh <- c_fit[[2L]]
  v_h0 <- c_fit[[3L]]
  phi_h <- c_fit[[4L]]
  alpha_h <- c_fit[[5L]]
  rho_h <- c_fit[[6L]]
  i <- c_fit[[7L]]
  convergence <- c_fit[[8L]]
  converged_flag <- is.finite(convergence) && (convergence <= 1e-4)
  t_value <- beta_h / se_beh
  p_value <- 2 * pnorm(abs(t_value), lower.tail = FALSE)

  verbose <- fhl_is_verbose()
  if (verbose) {
    print("iterations : ")
    print(i)
    print("convergence : ")
    print(convergence)
    print(if (converged_flag) "converged" else "did not converge")
  }
  if (!converged_flag) {
    warning(sprintf("jmfit did not converge within %d iterations (final error = %s)",
                    as.integer(i), format(convergence, digits = 4)))
  }

  F.Est <- cbind(beta_h, se_beh, t_value, p_value)
  colnames(F.Est) <- c("Estimate", "Std. Error", "t_value", "p_value")
  rownames(F.Est) <- c(res1[[8L]], res2[[15L]])
  D.Est <- cbind(phi_h, alpha_h, rho_h)
  colnames(D.Est) <- c("phi_h", "alpha_h", "gamma_h")
  V.Est <- as.vector(v_h0)
  res <- list(
    F.Est = F.Est, D.Est = D.Est, V.Est = V.Est,
    iter = i, convergence = convergence, converged = converged_flag,
    model = "Joint Model (Longitudinal + Survival)",
    formulas = list(longitudinal = jm1[[3L]], survival = jm2[[3L]]),
    submodel_p = c(longitudinal = ncol(X1_mat), survival = ncol(X2_mat))
  )
  class(res) <- "jmfit"

  if (verbose) {
    print("Estimates for fixed effects")
    print(round(res$F.Est, digits = 5))
    print("Estimates for dispersion parameters")
    print(round(res$D.Est, digits = 5))
  }
  res
}

# ------------------------------------------------------------------------------
# Gaussian + Bivariate Cox Frailty Joint Model Estimator (jmfit3)
# ------------------------------------------------------------------------------
jmfit3 <- function(jm1, jm2, jm3, data_conti, data_surv, Maxiter = 200,
                   exact.deriv = getOption("frailtyHL.exact.deriv", FALSE)) {
  Maxiter <- fhl_validate_jm_maxiter(Maxiter)
  exact.deriv <- fhl_validate_exact_deriv(exact.deriv)
  fhl_validate_jm_component(jm1, "jm1", allowed_resp = "gaussian")
  fhl_validate_jm_component(jm2, "jm2", allowed_resp = "FM")
  fhl_validate_jm_component(jm3, "jm3", allowed_resp = "FM")
  res1 <- design_hglm(jm1[[3L]], DataMain = data_conti, sparse = TRUE)
  res2 <- design_frailtyHL(jm2[[3L]], data = data_surv, caller_env = environment())
  res3 <- design_frailtyHL(jm3[[3L]], data = data_surv, caller_env = environment())

  if (is.null(res1[[3L]]) || length(res1[[7L]]) != 1L || length(res2[[4L]]) != 1L || length(res3[[4L]]) != 1L ||
      ncol(res1[[3L]]) != ncol(res2[[4L]][[1L]]) || ncol(res1[[3L]]) != ncol(res3[[4L]][[1L]])) {
    stop("jmfit3 requires matching single random-effect cluster structure across all three submodels")
  }
  Z2_aligned <- fhl_align_cluster_Z(res1[[3L]], res2[[4L]][[1L]], "jm1", "jm2")
  Z3_aligned <- fhl_align_cluster_Z(res1[[3L]], res3[[4L]][[1L]], "jm1", "jm3")

  X1_mat <- as.matrix(res1[[2L]]); storage.mode(X1_mat) <- "double"
  X2_mat <- as.matrix(res2[[2L]]); storage.mode(X2_mat) <- "double"
  X3_mat <- as.matrix(res3[[2L]]); storage.mode(X3_mat) <- "double"
  if (ncol(X1_mat) + ncol(X2_mat) + ncol(X3_mat) < 1L) {
    stop("jmfit3 requires at least one fixed-effect covariate (p >= 1)")
  }
  fhl_check_lmm_design_rank(
    X1_mat,
    fn_name = "jmfit3",
    has_icpt = length(res1[[8L]]) > 0L && identical(res1[[8L]][1L], "(Intercept)")
  )
  fhl_check_cox_design_rank(X2_mat, fn_name = "jmfit3")
  fhl_check_cox_design_rank(X3_mat, fn_name = "jmfit3")

  c_fit <- .Call(
    "fhl_fit_jm_cox2",
    as.double(res1[[1L]]), X1_mat, res1[[3L]],
    as.double(res2[[3L]]), X2_mat, Z2_aligned,
    as.double(res2[[8L]]), res2[[5L]], as.integer(res2[[6L]]), as.double(res2[[9L]]),
    as.double(res3[[3L]]), X3_mat, Z3_aligned,
    as.double(res3[[8L]]), res3[[5L]], as.integer(res3[[6L]]), as.double(res3[[9L]]),
    as.double(res2[[11L]]), as.integer(Maxiter),
    as.integer(isTRUE(exact.deriv)),
    PACKAGE = "frailtyHL"
  )
  beta_h <- c_fit[[1L]]
  se_beh <- c_fit[[2L]]
  v_h0 <- c_fit[[3L]]
  phi_h <- c_fit[[4L]]
  alpha_h <- c_fit[[5L]]
  rho_h <- c_fit[[6L]]
  rho2_h <- c_fit[[7L]]
  i <- c_fit[[8L]]
  convergence <- c_fit[[9L]]
  converged_flag <- is.finite(convergence) && (convergence <= 1e-4)
  t_value <- beta_h / se_beh
  p_value <- 2 * pnorm(abs(t_value), lower.tail = FALSE)

  verbose <- fhl_is_verbose()
  if (verbose) {
    print("iterations : ")
    print(i)
    print("convergence : ")
    print(convergence)
    print(if (converged_flag) "converged" else "did not converge")
  }
  if (!converged_flag) {
    warning(sprintf("jmfit did not converge within %d iterations (final error = %s)",
                    as.integer(i), format(convergence, digits = 4)))
  }

  rho1_h <- rho_h
  F.Est <- cbind(beta_h, se_beh, t_value, p_value)
  colnames(F.Est) <- c("Estimate", "Std. Error", "t_value", "p_value")
  rownames(F.Est) <- c(res1[[8L]], res2[[15L]], res3[[15L]])
  D.Est <- cbind(phi_h, alpha_h, rho1_h, rho2_h)
  colnames(D.Est) <- c("phi_h", "alpha_h", "gamma1_h", "gamma2_h")
  V.Est <- as.vector(v_h0)
  res <- list(
    F.Est = F.Est, D.Est = D.Est, V.Est = V.Est,
    iter = i, convergence = convergence, converged = converged_flag,
    model = "Joint Model (Longitudinal + Competing-Risks Survival)",
    formulas = list(longitudinal = jm1[[3L]], survival1 = jm2[[3L]], survival2 = jm3[[3L]]),
    submodel_p = c(longitudinal = ncol(X1_mat), survival1 = ncol(X2_mat), survival2 = ncol(X3_mat))
  )
  class(res) <- "jmfit"

  if (verbose) {
    print("Estimates for fixed effects")
    print(round(res$F.Est, digits = 5))
    print("Estimates for dispersion parameters")
    print(round(res$D.Est, digits = 5))
  }
  res
}

# ------------------------------------------------------------------------------
# Bivariate Frailty Model Joint Estimator (jmfit_FM)
# ------------------------------------------------------------------------------
jmfit_FM <- function(jm1, jm2, data_conti, data_surv, Maxiter = 200,
                     exact.deriv = getOption("frailtyHL.exact.deriv", FALSE)) {
  Maxiter <- fhl_validate_jm_maxiter(Maxiter)
  exact.deriv <- fhl_validate_exact_deriv(exact.deriv)
  fhl_validate_jm_component(jm1, "jm1", allowed_resp = "FM")
  fhl_validate_jm_component(jm2, "jm2", allowed_resp = "FM")
  res1 <- design_frailtyHL(jm1[[3L]], data = data_conti, caller_env = environment())
  res2 <- design_frailtyHL(jm2[[3L]], data = data_surv, caller_env = environment())

  if (length(res1[[4L]]) != 1L || length(res2[[4L]]) != 1L ||
      nrow(res1[[2L]]) != nrow(res2[[2L]]) ||
      ncol(res1[[4L]][[1L]]) != ncol(res2[[4L]][[1L]])) {
    stop("jmfit_FM requires matching sample sizes and single random-effect cluster dimensions")
  }
  Z2_aligned <- fhl_align_cluster_Z(res1[[4L]][[1L]], res2[[4L]][[1L]], "jm1", "jm2")

  X1_mat <- as.matrix(res1[[2L]]); storage.mode(X1_mat) <- "double"
  X2_mat <- as.matrix(res2[[2L]]); storage.mode(X2_mat) <- "double"
  if (ncol(X1_mat) + ncol(X2_mat) < 1L) {
    stop("jmfit_FM requires at least one fixed-effect covariate (p >= 1)")
  }
  fhl_check_cox_design_rank(X1_mat, fn_name = "jmfit_FM")
  fhl_check_cox_design_rank(X2_mat, fn_name = "jmfit_FM")

  c_fit <- .Call(
    "fhl_fit_jm_frailty",
    as.double(res1[[3L]]), X1_mat, res1[[4L]][[1L]],
    as.double(res1[[8L]]), res1[[5L]], as.integer(res1[[6L]]), as.double(res1[[9L]]),
    as.double(res2[[3L]]), X2_mat, Z2_aligned,
    as.double(res2[[8L]]), res2[[5L]], as.integer(res2[[6L]]), as.double(res2[[9L]]),
    as.double(res1[[11L]]), as.integer(Maxiter),
    as.integer(isTRUE(exact.deriv)),
    PACKAGE = "frailtyHL"
  )
  beta_h <- c_fit[[1L]]
  se_beh <- c_fit[[2L]]
  v_h0 <- c_fit[[3L]]
  alpha_h <- c_fit[[4L]]
  rho_h <- c_fit[[5L]]
  i <- c_fit[[6L]]
  h0 <- c_fit[[7L]]
  hp <- c_fit[[8L]]
  p.bvh <- c_fit[[9L]]
  cAIC <- c_fit[[10L]]
  rAIC <- c_fit[[11L]]
  convergence <- c_fit[[12L]]
  converged_flag <- is.finite(convergence) && (convergence <= 1e-6)

  t_value <- beta_h / se_beh
  p_value <- 2 * pnorm(abs(t_value), lower.tail = FALSE)

  verbose <- fhl_is_verbose()
  if (verbose) {
    print("iterations : ")
    print(i)
    print("convergence : ")
    print(convergence)
    print(if (converged_flag) "converged" else "did not converge")
  }
  if (!converged_flag) {
    warning(sprintf("jmfit_FM did not converge within %d iterations (final error = %s)",
                    as.integer(i), format(convergence, digits = 4)))
  }

  F.Est <- cbind(beta_h, se_beh, t_value, p_value)
  colnames(F.Est) <- c("Estimate", "Std. Error", "t_value", "p_value")
  rownames(F.Est) <- c(res1[[15L]], res2[[15L]])
  D.Est <- cbind(alpha_h, rho_h)
  colnames(D.Est) <- c("alpha_h", "rho_h")
  V.Est <- as.vector(v_h0)
  h.like <- cbind(h0, hp, p.bvh)
  AIC <- cbind(cAIC, rAIC)

  if (verbose) {
    print("Estimates for fixed effects")
    print(round(F.Est, digits = 5))
    print("Estimates for dispersion parameters")
    print(round(D.Est, digits = 5))
    print("Likelihood")
    print(round(h.like, digits = 5))
    print("AIC")
    print(round(AIC, digits = 5))
  }

  res <- list(
    F.Est = F.Est, D.Est = D.Est, V.Est = V.Est,
    h.like = h.like, aic = AIC,
    iter = i, convergence = convergence, converged = converged_flag,
    model = "Joint Model (Bivariate Survival Frailty)",
    formulas = list(survival1 = jm1[[3L]], survival2 = jm2[[3L]]),
    submodel_p = c(survival1 = ncol(X1_mat), survival2 = ncol(X2_mat))
  )
  class(res) <- "jmfit"
  res
}

# ------------------------------------------------------------------------------
# Bivariate AFT Model Joint Estimator (jmfit_AFT)
# ------------------------------------------------------------------------------
fhl_jm_aft_prepare <- function(formula, data, label = "jm", fn_name = "jmfit") {
  if (!inherits(formula, "formula") || length(formula) < 3L) {
    stop(sprintf("'%s' formula must be two-sided in %s", label, fn_name))
  }
  special <- c("strata", "cluster")
  fhl_check_no_special_calls(formula, specials = special, fn_name = paste0(fn_name, "()"))
  bars <- expandSlash(findbars(formula[[3L]]))
  if (length(bars) != 1L) {
    stop(sprintf("%s requires exactly one random-effect term '(1 | group)' in '%s'", fn_name, label))
  }
  bar <- bars[[1L]]
  if (!is.numeric(bar[[2L]]) || length(bar[[2L]]) != 1L || bar[[2L]] != 1) {
    stop(sprintf("Random slopes are not supported in %s ('%s' must use '(1 | group)')", fn_name, label))
  }

  frame_form <- subbars(formula)
  fixed_form <- nobars(formula)
  if (!inherits(fixed_form, "formula")) {
    fixed_form <- stats::as.formula(substitute(foo ~ 1, list(foo = fixed_form)), env = environment(formula))
  }
  environment(fixed_form) <- environment(frame_form) <- environment(formula)
  mf_terms <- terms(frame_form, special, data = data)
  mf <- model.frame(mf_terms, data = data, na.action = stats::na.pass, drop.unused.levels = TRUE)
  if (length(model.offset(mf)) > 0L) stop(sprintf("'offset()' terms are not supported in %s", fn_name))
  if (length(model.weights(mf)) > 0L) stop(sprintf("'weights' are not supported in %s", fn_name))

  Y <- model.response(mf, "any")
  stype <- attr(Y, "type")
  if (!inherits(Y, "Surv") || is.null(ncol(Y)) || ncol(Y) != 2L ||
      (!is.null(stype) && !identical(stype, "right"))) {
    stop(sprintf("'%s' response must be a right-censored Surv(time, status) object in %s", label, fn_name))
  }
  for (col_k in seq_len(ncol(mf))) {
    col_v <- mf[[col_k]]
    if (anyNA(col_v) || (is.numeric(col_v) && any(!is.finite(col_v)))) {
      stop(sprintf("Missing or non-finite values (NA/NaN/Inf) are not allowed in '%s' inputs in %s", label, fn_name))
    }
  }

  y_time <- as.double(Y[, 1L])
  delta_vec <- as.double(Y[, 2L])
  mt_fix <- if ("." %in% all.vars(fixed_form)) {
    re_vars <- setdiff(fhl_re_group_vars(formula), all.vars(fixed_form))
    drop_nm <- intersect(names(data), re_vars)
    src_rhs <- if (length(drop_nm) > 0L) data[, setdiff(names(data), drop_nm), drop = FALSE] else data
    terms(fixed_form, special, data = src_rhs)
  } else {
    terms(fixed_form, special, data = data)
  }
  sp_fix <- attr(mt_fix, "specials")
  if (!is.null(sp_fix$cluster) || !is.null(sp_fix$strata)) {
    stop(sprintf("'cluster()' and 'strata()' terms are not supported in %s", fn_name))
  }
  x_mat <- if (!is.empty.model(mt_fix)) model.matrix(mt_fix, mf) else matrix(0.0, nrow(mf), 0L)
  if (ncol(x_mat) < 1L) {
    stop(sprintf("%s requires at least one fixed-effect predictor or intercept in '%s' (p >= 1)", fn_name, label))
  }
  x_names <- colnames(x_mat)
  has_icpt <- isTRUE(attr(mt_fix, "intercept") == 1L) ||
    (!is.null(x_names) && length(x_names) >= 1L && identical(x_names[1L], "(Intercept)"))
  dimnames(x_mat) <- NULL
  storage.mode(x_mat) <- "double"

  fhl_validate_surv_data(y_time, delta_vec, x_mat, fn_name = fn_name, require_pos_time = TRUE)
  fhl_check_lmm_design_rank(x_mat, fn_name = fn_name, has_icpt = has_icpt)

  fac <- fhl_eval_group_factor(bar[[3L]], mf, environment(formula))
  if (anyNA(fac)) {
    stop(sprintf("Missing values (NA) are not allowed in random-effect grouping factor in '%s' in %s", label, fn_name))
  }
  if (nlevels(fac) < 2L) {
    stop(sprintf("Random-effect grouping factor in '%s' must have at least 2 levels", label))
  }
  list(
    y = log(y_time),
    x_mat = x_mat,
    x_names = x_names,
    has_icpt = has_icpt,
    delta = delta_vec,
    grp = as.integer(fac),
    levels = levels(fac)
  )
}

fhl_jm_aft_setup <- function(jm1, jm2, data1, data2, fn_name = "jmfit") {
  fhl_validate_jm_component(jm1, "jm1", allowed_resp = "AFT")
  fhl_validate_jm_component(jm2, "jm2", allowed_resp = "AFT")
  if (!is.null(jm1[[2L]]) && !identical(jm1[[2L]], "log")) {
    stop(sprintf("%s requires Link = \"log\" for 'jm1'", fn_name))
  }
  if (!is.null(jm2[[2L]]) && !identical(jm2[[2L]], "log")) {
    stop(sprintf("%s requires Link = \"log\" for 'jm2'", fn_name))
  }
  if (!is.data.frame(data1) || !is.data.frame(data2)) {
    stop(sprintf("%s requires data.frame inputs for both survival datasets", fn_name))
  }

  p1 <- fhl_jm_aft_prepare(jm1[[3L]], data1, "jm1", fn_name = fn_name)
  p2 <- fhl_jm_aft_prepare(jm2[[3L]], data2, "jm2", fn_name = fn_name)

  lvl1 <- p1$levels
  lvl2 <- p2$levels
  if (length(lvl1) != length(lvl2) || !setequal(lvl1, lvl2)) {
    stop(sprintf(
      "Random-effect cluster IDs do not match between jm1 and jm2 (missing in jm2: %d; missing in jm1: %d)",
      length(setdiff(lvl1, lvl2)), length(setdiff(lvl2, lvl1))
    ))
  }
  list(
    p1 = p1,
    p2 = p2,
    grp1 = p1$grp,
    grp2 = as.integer(if (identical(lvl1, lvl2)) p2$grp else match(lvl2, lvl1)[p2$grp]),
    qq = length(lvl1),
    levels = lvl1
  )
}

jmfit_AFT <- function(jm1, jm2, data1, data2, Maxiter = 200) {
  Maxiter <- fhl_validate_jm_maxiter(Maxiter)
  prep <- fhl_jm_aft_setup(jm1, jm2, data1, data2, fn_name = "jmfit")
  p1 <- prep$p1
  p2 <- prep$p2

  c_fit <- .Call(
    "fhl_fit_jm_aft",
    p1$y, p1$x_mat, p1$delta,
    p2$y, p2$x_mat, p2$delta,
    prep$grp1, prep$grp2, as.integer(prep$qq), as.integer(Maxiter),
    PACKAGE = "frailtyHL"
  )
  beta_h      <- as.numeric(c_fit[[1L]])
  se_beh      <- as.numeric(c_fit[[2L]])
  v_h         <- as.numeric(c_fit[[3L]])
  se_v        <- as.numeric(c_fit[[4L]])
  phi1_h      <- as.numeric(c_fit[[5L]])
  phi2_h      <- as.numeric(c_fit[[6L]])
  alpha_h     <- as.numeric(c_fit[[7L]])
  gamma_h     <- as.numeric(c_fit[[8L]])
  correlation <- as.numeric(c_fit[[9L]])
  h1          <- as.numeric(c_fit[[10L]])
  h           <- as.numeric(c_fit[[11L]])
  p.bvh       <- as.numeric(c_fit[[12L]])
  cAIC        <- as.numeric(c_fit[[13L]])
  rAIC        <- as.numeric(c_fit[[14L]])
  iter                 <- as.integer(c_fit[[15L]])
  convergence          <- as.numeric(c_fit[[16L]])
  converged_flag       <- isTRUE(as.integer(c_fit[[17L]]) == 1L)
  raw_grad_inf         <- as.numeric(c_fit[[18L]])
  proj_grad_inf        <- as.numeric(c_fit[[19L]])
  hessian_min_eig      <- as.numeric(c_fit[[20L]])
  boundary_active      <- as.logical(c_fit[[21L]])
  names(boundary_active) <- c("log_phi1", "log_phi2", "log_alpha", "gamma")
  convergence_status   <- as.character(c_fit[[22L]])
  separation_suspected <- isTRUE(as.logical(c_fit[[23L]]))

  t_value <- beta_h / se_beh
  p_value <- 2 * pnorm(abs(t_value), lower.tail = FALSE)

  if (!converged_flag) {
    if (is.finite(proj_grad_inf) && proj_grad_inf < 1e-8 &&
        is.finite(hessian_min_eig) && hessian_min_eig < -1e-6) {
      warning(sprintf(
        "jmfit (AFT) did not converge: first-order stationarity reached (||g_proj||_inf = %s) with unresolved negative curvature (hessian_min_eig = %s)",
        format(proj_grad_inf, digits = 4), format(hessian_min_eig, digits = 4)
      ))
    } else {
      warning(sprintf("jmfit (AFT) did not converge within %d iterations (final error = %s)",
                      iter, format(convergence, digits = 4)))
    }
  }
  D.Est <- cbind(phi1_h, phi2_h, alpha_h, gamma_h)
  if (any(boundary_active)) {
    conv_note <- if (converged_flag) "converged at boundary (projected KKT satisfied)" else "not converged"
    warning(sprintf(
      "jmfit (AFT) hit optimization box boundary on [%s] (%s; ||g_raw||_inf = %s, ||g_proj||_inf = %s); dispersion estimates may reflect box clipping",
      paste(fhl_jmfit_aft_bound_desc(boundary_active, D.Est), collapse = ", "), conv_note,
      format(raw_grad_inf, digits = 4), format(proj_grad_inf, digits = 4)
    ))
  }
  if (separation_suspected) {
    warning("jmfit (AFT) suspects separation or non-existent finite maximizer (extreme coefficient or standard error magnitude)")
  }

  F.Est <- cbind(beta_h, se_beh, t_value, p_value)
  colnames(F.Est) <- c("Estimate", "Std. Error", "t_value", "p_value")
  rownames(F.Est) <- c(p1$x_names, p2$x_names)
  V.Est <- as.vector(v_h); names(V.Est) <- prep$levels
  V.SE <- as.vector(se_v); names(V.SE) <- prep$levels
  h.like <- cbind(h1, h, p.bvh)
  AIC <- cbind(cAIC, rAIC)

  res <- list(
    F.Est = F.Est, D.Est = D.Est, V.Est = V.Est, V.SE = V.SE,
    correlation = correlation,
    h.like = h.like, aic = AIC,
    iter = iter, convergence = convergence, converged = converged_flag,
    convergence_status = convergence_status,
    boundary_active = boundary_active,
    hessian_min_eig = hessian_min_eig,
    raw_grad_inf = raw_grad_inf,
    proj_grad_inf = proj_grad_inf,
    separation_suspected = separation_suspected,
    model = "Joint Model (Bivariate Survival AFT)",
    formulas = list(survival1 = jm1[[3L]], survival2 = jm2[[3L]]),
    submodel_p = c(survival1 = ncol(p1$x_mat), survival2 = ncol(p2$x_mat))
  )
  class(res) <- "jmfit"
  if (fhl_is_verbose()) print(res)
  res
}

# ------------------------------------------------------------------------------
# S3 Print and Summary Methods for jmfit Objects
# ------------------------------------------------------------------------------
fhl_jmfit_split_fe <- function(F.Est, submodel_p) {
  if (is.null(F.Est) || is.null(submodel_p) || sum(submodel_p) != NROW(F.Est)) {
    return(NULL)
  }
  out <- vector("list", length(submodel_p))
  names(out) <- names(submodel_p)
  offset <- 0L
  for (k in seq_along(submodel_p)) {
    pk <- as.integer(submodel_p[k])
    out[[k]] <- if (pk > 0L) F.Est[(offset + 1L):(offset + pk), , drop = FALSE] else F.Est[0L, , drop = FALSE]
    offset <- offset + pk
  }
  out
}

fhl_jmfit_submodel_label <- function(nm, idx) {
  switch(
    nm,
    longitudinal = sprintf("Submodel %d (Longitudinal)", idx),
    survival     = sprintf("Submodel %d (Survival)", idx),
    survival1    = sprintf("Submodel %d (Survival 1)", idx),
    survival2    = sprintf("Submodel %d (Survival 2)", idx),
    sprintf("Submodel %d (%s)", idx, nm)
  )
}

fhl_v_summary <- function(v_vec) {
  v_fin <- if (!is.null(v_vec)) v_vec[is.finite(v_vec)] else numeric(0L)
  if (length(v_fin) == 0L) return(NULL)
  c(
    Min.   = min(v_fin),
    Median = stats::median(v_fin),
    Mean   = mean(v_fin),
    SD     = if (length(v_fin) > 1L) stats::sd(v_fin) else NA_real_,
    Max.   = max(v_fin)
  )
}

fhl_jmfit_aft_bound_desc <- function(boundary_active, D.Est = NULL) {
  idx <- which(boundary_active)
  act <- if (!is.null(names(boundary_active))) names(boundary_active)[idx] else as.character(idx)
  if (length(act) == 0L || is.null(D.Est) || NROW(D.Est) < 1L || NCOL(D.Est) < 4L) return(act)
  d1 <- as.numeric(D.Est[1L, 1L:4L])
  eta <- c(log_phi1 = NA_real_, log_phi2 = NA_real_, log_alpha = NA_real_, gamma = d1[4L])
  pos <- which(is.finite(d1[1L:3L]) & d1[1L:3L] > 0)
  eta[pos] <- log(d1[pos])
  lim <- c(log_phi1 = 16, log_phi2 = 16, log_alpha = 16, gamma = 20)
  vapply(act, function(nm) {
    e <- eta[nm]; L <- lim[nm]
    if (is.finite(e) && is.finite(L)) sprintf("%s (%s bound %+.0f)", nm, if (e <= 0) "lower" else "upper", if (e <= 0) -L else L) else nm
  }, character(1L), USE.NAMES = FALSE)
}

fhl_jmfit_print_diagnostics <- function(x) {
  has_bound <- !is.null(x$boundary_active) && isTRUE(any(x$boundary_active))
  has_issue <- isFALSE(x$converged) || has_bound || isTRUE(x$separation_suspected)
  if (!has_issue) return(invisible(NULL))

  if (!is.null(x$convergence_status) && length(x$convergence_status) == 1L && nzchar(x$convergence_status)) {
    cat("Status: ", x$convergence_status, "\n", sep = "")
  }
  if (has_bound) {
    cat("Active bounds: ", paste(fhl_jmfit_aft_bound_desc(x$boundary_active, x$D.Est), collapse = ", "), "\n", sep = "")
  }
  if (isTRUE(x$separation_suspected)) {
    cat("Separation suspected: TRUE\n")
  }
  invisible(NULL)
}

fhl_jmfit_print_body <- function(x, digits = 5, show_hlike = TRUE, show_aic = TRUE,
                                 show_v_line = TRUE, show_diag = TRUE) {
  if (!is.null(x$formulas) && length(x$formulas) > 0L) {
    fnms <- names(x$formulas)
    for (k in seq_along(x$formulas)) {
      lbl <- if (!is.null(fnms)) fhl_jmfit_submodel_label(fnms[k], k) else sprintf("Submodel %d", k)
      cat("  ", lbl, ": ", deparse1(x$formulas[[k]]), "\n", sep = "")
    }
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
  if (isTRUE(show_diag)) fhl_jmfit_print_diagnostics(x)
  cat("\nEstimates for fixed effects:\n")
  fe_blocks <- if (!is.null(x$submodels) && length(x$submodels) > 0L) {
    x$submodels
  } else {
    fhl_jmfit_split_fe(x$F.Est, x$submodel_p)
  }
  if (!is.null(fe_blocks)) {
    bnms <- names(fe_blocks)
    for (k in seq_along(fe_blocks)) {
      cat("  ", fhl_jmfit_submodel_label(bnms[k], k), ":\n", sep = "")
      if (NROW(fe_blocks[[k]]) > 0L) {
        print(round(fe_blocks[[k]], digits = digits))
      } else {
        cat("  (no fixed effects)\n")
      }
      if (k < length(fe_blocks)) cat("\n")
    }
  } else if (!is.null(x$F.Est)) {
    print(round(x$F.Est, digits = digits))
  }
  if (!is.null(x$D.Est)) {
    cat("\nEstimates for dispersion parameters:\n")
    print(round(x$D.Est, digits = digits))
  }
  if (!is.null(x$correlation) && length(x$correlation) == 1L) {
    corr_val <- x$correlation
    if (is.finite(corr_val) && abs(corr_val) < 0.5 * 10^(-digits)) corr_val <- 0
    cat("\nCorrelation between latent log event times: ",
        if (is.finite(corr_val)) sprintf("%.*f", digits, corr_val) else format(corr_val),
        "\n", sep = "")
  }
  if (isTRUE(show_hlike) && !is.null(x$h.like)) {
    cat("\nLikelihood:\n")
    print(round(x$h.like, digits = digits))
  }
  if (isTRUE(show_aic) && !is.null(x$aic)) {
    cat("\nAIC:\n")
    print(round(x$aic, digits = digits))
  }
  if (isTRUE(show_v_line) && !is.null(x$V.Est) && length(x$V.Est) > 0L) {
    v_fin <- x$V.Est[is.finite(x$V.Est)]
    if (length(v_fin) > 0L) {
      m_v <- mean(v_fin)
      if (abs(m_v) < 0.5 * 10^(-digits)) m_v <- 0
      sd_v <- if (length(v_fin) > 1L) stats::sd(v_fin) else NA_real_
      cat(sprintf(
        "\nRandom effects (V.Est): %d clusters (mean = %.*f, sd = %.*f)\n",
        length(x$V.Est), digits, m_v, digits, sd_v
      ))
    }
  }
  invisible(NULL)
}

print.jmfit <- function(x, digits = 5, ...) {
  title <- if (!is.null(x$model)) x$model else "Joint Model"
  cat(title, "\n", sep = "")
  fhl_jmfit_print_body(x, digits = digits)
  invisible(x)
}

summary.jmfit <- function(object, ...) {
  ans <- list(
    model       = if (!is.null(object$model)) object$model else "Joint Model",
    formulas    = object$formulas,
    iter        = object$iter,
    convergence = object$convergence,
    converged   = object$converged,
    F.Est       = object$F.Est,
    submodels   = fhl_jmfit_split_fe(object$F.Est, object$submodel_p),
    D.Est       = object$D.Est,
    correlation = object$correlation,
    h.like      = object$h.like,
    aic         = object$aic,
    n_clusters  = length(object$V.Est),
    v_summary   = fhl_v_summary(object$V.Est),
    V.SE        = object$V.SE
  )
  diag_fields <- c("convergence_status", "boundary_active", "hessian_min_eig",
                   "raw_grad_inf", "proj_grad_inf", "separation_suspected")
  for (dfld in diag_fields) {
    if (!is.null(object[[dfld]])) ans[[dfld]] <- object[[dfld]]
  }
  class(ans) <- "summary.jmfit"
  ans
}

print.summary.jmfit <- function(x, digits = 5, ...) {
  cat(x$model, "\n", sep = "")
  fhl_jmfit_print_body(x, digits = digits, show_v_line = FALSE)
  if (!is.null(x$v_summary)) {
    cat(sprintf("\nRandom effects (V.Est, %d clusters):\n", as.integer(x$n_clusters)))
    print(round(x$v_summary, digits = digits))
  }
  invisible(x)
}
