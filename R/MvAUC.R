# Purpose: Multivariate AUMCF estimation.
# Updated: 2026-06-16

#' Calculate AUC Components for One Arm and Event Type
#'
#' @param data Per-process data for a single arm.
#' @param tau Truncation time.
#' @param calc_var Calculate influence contributions and area variance?
#' @param calc_curve_var Calculate pointwise curve variances?
#' @return List with area, mcf, psi, n, var_area.
#' @noRd
MvProcessAUC <- function(
    data,
    tau,
    calc_var = TRUE,
    calc_curve_var = calc_var
) {

  if (NROW(data) < 1) {
    stop("No observations available for the requested arm and event type.")
  }

  n <- length(unique(data$idx))
  if (!any(data$status == 1)) {
    out <- list(
      area = 0,
      mcf = data.frame(
        time = 0,
        censor = 0,
        death = 0,
        events = 0,
        nar = n,
        haz = 0,
        surv = 1,
        event_rate = 0,
        weighted_event_rate = 0,
        mcf = 0,
        var_mcf = 0,
        se_mcf = 0
      ),
      n = n
    )
    if (calc_var) {
      out$psi <- data.frame(
        idx = unique(data$idx),
        psi = 0
      )
      out$var_area <- 0
    }
    return(out)
  }

  if (calc_var) {
    fit <- .FitMCF(data$idx, data$status, data$time, tau, data$jump_weights,
                   calc_var = calc_curve_var)
    mcf <- fit$mcf
  } else {
    mcf <- CalcMCF(data$idx, data$status, data$time, calc_var = calc_curve_var,
                   jump_weights = data$jump_weights)
  }

  area <- AUC(
    times = mcf$time,
    values = mcf$mcf,
    tau = tau
  )

  out <- list(
    area = area,
    mcf = mcf,
    n = n
  )

  if (calc_var) {
    out$psi <- fit$psi
    out$var_area <- mean(fit$psi$psi^2)
  }

  return(out)
}


#' Calculate Multivariate Theta and Influence Functions for One Arm
#'
#' @param arm_data Arm-specific formatted data.
#' @param event_types Event types.
#' @param tau Truncation time.
#' @param cens_after_last Censor after last event?
#' @param covar_cols Covariate column names, or NULL.
#' @param calc_influence Calculate area influence contributions?
#' @param calc_curve_var Calculate pointwise curve variances?
#' @return List with per-process results and stacked influence matrix.
#' @noRd
MvArmTheta <- function(
    arm_data,
    event_types,
    tau,
    cens_after_last = TRUE,
    covar_cols = NULL,
    calc_influence = TRUE,
    calc_curve_var = TRUE
) {

  K <- length(event_types)
  arm <- unique(arm_data$arm)
  all_idx <- sort(unique(arm_data$idx))
  n_arm <- length(all_idx)

  areas <- numeric(K)
  names(areas) <- as.character(event_types)
  mcf_list <- vector("list", K)
  names(mcf_list) <- as.character(event_types)
  n_ak <- numeric(K)
  names(n_ak) <- as.character(event_types)
  psi_mat <- eligible <- NULL
  if (calc_influence) {
    psi_mat <- matrix(0, nrow = n_arm, ncol = K,
                      dimnames = list(as.character(all_idx), as.character(event_types)))
    eligible <- matrix(FALSE, nrow = n_arm, ncol = K)
  }
  xbar_by_k <- vector("list", K)
  if (!is.null(covar_cols)) {
    subject_covars <- arm_data[match(all_idx, arm_data$idx), covar_cols, drop = FALSE]
  }

  for (k in seq_len(K)) {
    et <- event_types[k]
    at_risk_idx <- .MvAtRiskIdx(data = arm_data, k = et)

    if (length(at_risk_idx) == 0) {
      stop(
        "No at-risk subjects for arm ", arm, " and event type ", et, "."
      )
    }

    arm_k <- arm_data[arm_data$idx %in% at_risk_idx, , drop = FALSE]
    proc <- .SubsetProcessK(
      data = arm_k,
      k = et,
      cens_after_last = cens_after_last
    )

    fit <- MvProcessAUC(
      data = proc,
      tau = tau,
      calc_var = calc_influence,
      calc_curve_var = calc_curve_var
    )
    areas[k] <- fit$area
    mcf_list[[as.character(et)]] <- fit$mcf
    n_ak[k] <- fit$n

    if (calc_influence) {
      psi_k <- fit$psi
      row_match <- match(psi_k$idx, all_idx)
      psi_mat[row_match, k] <- (n_arm / fit$n) * psi_k$psi
      eligible[row_match, k] <- TRUE
      if (!is.null(covar_cols)) {
        xbar_by_k[[k]] <- colMeans(subject_covars[row_match, , drop = FALSE])
      }
    }
  }

  out <- list(
    arm = arm,
    areas = areas,
    mcf_list = mcf_list,
    n_arm = n_arm,
    n_ak = n_ak,
    psi_mat = psi_mat,
    idx = all_idx,
    eligible = eligible,
    xbar_by_k = xbar_by_k
  )
  return(out)
}


#' Calculate Multivariate Augmented AUC Statistics
#'
#' @param data Formatted multivariate data.
#' @param event_types Event types.
#' @param tau Truncation time.
#' @param alpha Type I error level.
#' @param cens_after_last Censor after last event?
#' @param covar_cols Covariate column names or NULL.
#' @param process_weights Optional contrast weights of length K.
#' @param return_areas Return area summaries?
#' @param estimates_only Return only the fitted contrast estimates?
#' @return List of test statistics and covariance components.
#' @noRd
CalcMvAugAUC <- function(
    data,
    event_types,
    tau,
    alpha = 0.05,
    cens_after_last = TRUE,
    covar_cols = NULL,
    process_weights = NULL,
    return_areas = FALSE,
    estimates_only = FALSE
) {

  K <- length(event_types)

  data0 <- data[data[["arm"]] == 0, , drop = FALSE]
  data1 <- data[data[["arm"]] == 1, , drop = FALSE]
  calc_influence <- !estimates_only || !is.null(covar_cols)

  a0 <- MvArmTheta(
    arm_data = data0,
    event_types = event_types,
    tau = tau,
    cens_after_last = cens_after_last,
    covar_cols = covar_cols,
    calc_influence = calc_influence,
    calc_curve_var = !estimates_only
  )
  a1 <- MvArmTheta(
    arm_data = data1,
    event_types = event_types,
    tau = tau,
    cens_after_last = cens_after_last,
    covar_cols = covar_cols,
    calc_influence = calc_influence,
    calc_curve_var = !estimates_only
  )

  theta0 <- a0$areas
  theta1 <- a1$areas
  delta <- theta1 - theta0

  if (!is.null(covar_cols)) {
    cov0 <- as.matrix(data0[match(a0$idx, data0$idx), covar_cols, drop = FALSE])
    cov1 <- as.matrix(data1[match(a1$idx, data1$idx), covar_cols, drop = FALSE])

    aug0 <- CalcMvAugCompArm(
      covars = cov0,
      psi_mat = a0$psi_mat,
      xbar_by_k = a0$xbar_by_k,
      eligible = a0$eligible
    )
    aug1 <- CalcMvAugCompArm(
      covars = cov1,
      psi_mat = a1$psi_mat,
      xbar_by_k = a1$xbar_by_k,
      eligible = a1$eligible
    )

    sigma_imb <- aug0$sigma + aug1$sigma
    gamma <- aug0$gamma + aug1$gamma

    p <- ncol(cov0)
    delta_z <- numeric(K * p)
    for (k in seq_len(K)) {
      cols <- ((k - 1L) * p + 1L):(k * p)
      delta_z[cols] <- a1$xbar_by_k[[k]] - a0$xbar_by_k[[k]]
    }

    B <- MASS::ginv(sigma_imb) %*% gamma
    correction <- as.numeric(crossprod(B, delta_z))
    delta <- delta - correction
  }
  if (estimates_only) return(as.numeric(delta))

  sigma0 <- crossprod(a0$psi_mat) / a0$n_arm
  sigma1 <- crossprod(a1$psi_mat) / a1$n_arm
  cov_delta <- sigma1 / a1$n_arm + sigma0 / a0$n_arm
  if (!is.null(covar_cols)) cov_delta <- cov_delta - crossprod(B, gamma)

  se_delta <- sqrt(pmax(diag(cov_delta), 0))
  crit <- stats::qnorm(1 - alpha / 2)

  contrasts <- data.frame(
    contrast = "A1-A0",
    event_type = event_types,
    observed = as.numeric(delta),
    se = se_delta,
    lower = as.numeric(delta) - crit * se_delta,
    upper = as.numeric(delta) + crit * se_delta,
    p = .WaldP(delta, se_delta),
    stringsAsFactors = FALSE
  )

  weighted <- data.frame()
  if (!is.null(process_weights)) {
    if (length(process_weights) != K) {
      stop("process_weights must have length K = ", K, ".")
    }
    w <- as.numeric(process_weights)
    obs_w <- sum(w * delta)
    var_w <- as.numeric(t(w) %*% cov_delta %*% w)
    se_w <- sqrt(max(var_w, 0))
    weighted <- data.frame(
      contrast = "w'Delta",
      observed = obs_w,
      se = se_w,
      lower = obs_w - crit * se_w,
      upper = obs_w + crit * se_w,
      p = .WaldP(obs_w, se_w),
      stringsAsFactors = FALSE
    )
  }

  out <- list(
    contrasts = contrasts,
    cov_delta = cov_delta,
    cov_theta = list("0" = sigma0, "1" = sigma1),
    theta0 = theta0,
    theta1 = theta1,
    weighted = weighted,
    a0 = a0,
    a1 = a1,
    tau = tau
  )

  if (return_areas) {
    se0 <- sqrt(diag(sigma0) / a0$n_arm)
    se1 <- sqrt(diag(sigma1) / a1$n_arm)
    areas0 <- data.frame(
      arm = 0,
      event_type = event_types,
      n = a0$n_ak,
      tau = tau,
      area = as.numeric(theta0),
      se = se0
    )
    areas1 <- data.frame(
      arm = 1,
      event_type = event_types,
      n = a1$n_ak,
      tau = tau,
      area = as.numeric(theta1),
      se = se1
    )
    out$marg_areas <- rbind(areas0, areas1)

    mcf0 <- lapply(names(a0$mcf_list), function(et) {
      m <- a0$mcf_list[[et]]
      m$arm <- 0
      m$event_type <- as.integer(et)
      return(m)
    })
    mcf1 <- lapply(names(a1$mcf_list), function(et) {
      m <- a1$mcf_list[[et]]
      m$arm <- 1
      m$event_type <- as.integer(et)
      return(m)
    })
    out$mcf <- do.call(rbind, c(mcf0, mcf1))
  }

  return(out)
}
