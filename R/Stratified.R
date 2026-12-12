# Purpose: Stratified estimation of AUC.
# Updated: 2024-02-20

# -----------------------------------------------------------------------------
# Calculate Stratified AUC.
# -----------------------------------------------------------------------------

#' Calculate Test Statistics for Stratified Estimator
#'
#' @param data Data.frame containing: {arm, idx, status, strata, time, jump_weights}.
#' @param tau Truncation time.
#' @param alpha Type I error.
#' @param return_areas Return the AUCs?
#' @param calc_var Calculate sampling variances of the areas?
#' @return If `return_areas`, list containing:
#' \itemize{
#'   \item 'avg_mcf', average MCF across strata.
#'   \item 'contrasts', including the difference and ratio of areas.
#'   \item 'marg_areas', the marginal areas for each arm.
#'   \item 'stratum_areas', the per-stratum and per-arm areas.
#'   \item 'weights', the weights of each stratum.
#' }
#' @noRd
CalcStratAUC <- function(
  data,
  tau,
  alpha = 0.05,
  return_areas = FALSE,
  calc_var = TRUE
) {
  
  # Stratum sizes.
  idx <- time <- status <- arm <- strata <- jump_weights <- NULL
  stratum_sizes <- data %>%
    dplyr::group_by(strata) %>%
    dplyr::summarise("n" = length(unique(idx)), .groups = "drop") %>%
    as.data.frame()
  stratum_sizes$strat_weight <- stratum_sizes$n / sum(stratum_sizes$n)
  
  # Stratum areas.
  stratum_areas <- data %>%
    dplyr::group_by(arm, strata) %>%
    dplyr::reframe(
      StratumAUC(idx, status, time, tau, jump_weights, calc_var, return_areas)
    ) %>% 
    dplyr::inner_join(
      stratum_sizes[, c("strata", "strat_weight")], 
      by = "strata"
    ) %>%
    as.data.frame()
  
  # Marginal areas.
  area <- n <- se_area <- strat_weight <- NULL
  marg_areas <- stratum_areas %>%
    dplyr::group_by(arm) %>%
    dplyr::reframe(
      MargAUC(areas = area, n = n, ses = if (calc_var) se_area else NULL,
              weights = strat_weight),
    ) %>%
    as.data.frame()
  marg_areas$tau <- tau
  
  # Difference and ratio.
  contrasts <- ContrastAreas(marg_areas = marg_areas, alpha = alpha) 
  
  # Output
  if (return_areas) {
    
    if (nrow(stratum_areas) > 1L) {
      arm_curves <- lapply(intersect(c(1, 0), marg_areas$arm), function(a) {
        rows <- stratum_areas$arm == a
        weights <- stratum_areas$strat_weight[rows]
        curve <- AvgMCF(stratum_areas$mcf[rows], weights / sum(weights))
        curve$arm <- a
        curve
      })
      avg_mcf <- do.call(rbind, arm_curves)
    } else {
      avg_mcf <- stratum_areas$mcf[[1L]]
    }
    stratum_areas$mcf <- NULL
    
    # Outputs.
    out <- list(
      avg_mcf = avg_mcf,
      contrasts = contrasts,
      marg_areas = marg_areas,
      stratum_areas = stratum_areas
    )
  } else {
    out <- contrasts
  }
  return(out)
}


# -----------------------------------------------------------------------------

#' Stratum AUC.
#' 
#' Calculates the AUC for a single stratum.
#' 
#' @param idx Subject index.
#' @param status Event status.
#' @param time Observation time.
#' @param tau Truncation time. 
#' @param jump_weights Optional column of jump weights, controlling the size of the jump
#'   in the cumulative count curve at times with status == 1.
#' @param calc_var Calculate analytical variance? 
#' @param return_curve Return the fitted curve with its pointwise variances?
#' @return Data.frame containing:
#' \itemize{
#'   \item Truncation time 'tau' and estimated 'area'.
#'   \item Variance 'var_area' and standard error 'se_area', if requested.
#' }
#' @noRd
StratumAUC <- function(
    idx,
    status,
    time,
    tau, 
    jump_weights,
    calc_var = TRUE,
    return_curve = FALSE
) { 
  
  # Fit MCF.
  if (calc_var) {
    fit <- .FitMCF(idx, status, time, tau, jump_weights, calc_var = return_curve)
    mcf <- fit$mcf
  } else {
    mcf <- CalcMCF(idx, status, time, calc_var = return_curve,
                   jump_weights = jump_weights)
  }
  
  # Find AUC.
  area <- AUC(
    times = mcf$time,
    values = mcf$mcf,
    tau = tau
  )
  
  # Output.
  n <- mcf$nar[1L]
  out <- data.frame(
    n = n,
    tau = tau,
    area = area
  )
  
  if (calc_var) {
    
    out$var_area <- mean(fit$psi$psi^2)
    out$se_area <- sqrt(out$var_area / n)
  }
  if (return_curve) out$mcf <- list(mcf)
  
  return(out)
}


# -----------------------------------------------------------------------------

#' Calculate Marginal Area
#' 
#' Calculates the marginal AUC across strata.
#' 
#' @param areas Estimated statistics.
#' @param n Sample sizes.
#' @param ses Standard errors.
#' @param weights Stratum size weights.
#' @return Data.frame containing:
#' \itemize{
#'   \item The marginal area.
#'   \item The standard error of the area.
#' }
#' @noRd
MargAUC <- function(
  areas,
  n,
  ses,
  weights
) {
  
  # Output.
  out <- data.frame(n = sum(n), area = sum(weights * areas))
  
  # Add standard error, if provided.
  if (!is.null(ses)) {
    out$se <- sqrt(sum(weights^2 * ses^2))
  }
  
  return(out)
}


# -----------------------------------------------------------------------------
# Average MCF and marginal MCF (from AvgMCF.R)
# -----------------------------------------------------------------------------

#' Calculate Average MCF Curve
#'
#' Calculates the weighted average of MCF curves for a stratified analysis.
#'
#' @param curve_list List of tabulated MCFs as returned by \code{\link{CalcMCF}}.
#' @param strat_weights Numeric vector of stratum weights.
#' @return Data.frame containing `Time` and the averaged MCF `Avg_MCF`.
#' @noRd
AvgMCF <- function(curve_list, strat_weights) {
  time <- lapply(curve_list, function(x) { x$time })
  time <- do.call(c, time)
  time <- sort(unique(time))
  aux <- function(x) {
    g <- stats::stepfun(x$time, c(0, x$mcf), right = FALSE)
    return(g(time))
  }
  mcfs <- lapply(curve_list, aux)
  mcfs <- do.call(cbind, mcfs)
  avg_mcf <- mcfs %*% strat_weights
  aux <- function(x) {
    g <- stats::stepfun(x$time, c(0, x$se_mcf^2), right = FALSE)
    return(g(time))
  }
  vars <- lapply(curve_list, aux)
  vars <- do.call(cbind, vars)
  avg_var <- vars %*% (strat_weights^2)
  n <- sum(vapply(curve_list, function(x) x$nar[1L], numeric(1L)))
  out <- data.frame(
    time = time,
    mcf = avg_mcf,
    var_mcf = n * avg_var,
    se_mcf = sqrt(avg_var)
  )
  return(out)
}

#' Calculate Marginal MCF
#'
#' Calculates the marginal MCF, averaged across strata, with stratum
#' weights proportional to the total number of subjects (across arms)
#' belonging to that stratum.
#' Treating the stratum weights as fixed, each arm's pointwise sampling variance
#' is the sum of squared stratum standard errors weighted by squared stratum weights.
#' As with \code{CalcMCF}, \code{var_mcf} equals \code{se_mcf^2} times the
#' number of subjects in that arm.
#'
#' @param data Data.frame containing (arm, idx, status, strata, time, jump_weights).
#' @return Data.frame.
#' @export
CalcMargMCF <- function(data) {
  arm <- idx <- status <- strata <- time <- jump_weights <- NULL
  data <- data %>%
    dplyr::select(arm, idx, status, strata, time, jump_weights)
  n0 <- n1 <- NULL
  stratum_sizes <- data %>%
    dplyr::group_by(strata) %>%
    dplyr::summarise(
      n0 = length(unique(idx[arm == 0])),
      n1 = length(unique(idx[arm == 1])),
      .groups = "drop"
    )
  arm_curves <- lapply(intersect(c(1, 0), data$arm), function(a) {
    curves <- data[data$arm == a, , drop = FALSE] %>%
      dplyr::group_by(strata) %>%
      dplyr::reframe(
        CalcMCF(idx = idx, status = status, time = time, jump_weights = jump_weights, calc_var = TRUE)
      ) %>%
      dplyr::group_by(strata) %>%
      dplyr::group_split()
    n_arm <- if (a == 1) stratum_sizes$n1 else stratum_sizes$n0
    weights <- (stratum_sizes$n0 + stratum_sizes$n1)[n_arm > 0]
    marginal <- AvgMCF(curves, strat_weights = weights / sum(weights))
    marginal$arm <- a
    marginal
  })
  do.call(rbind, arm_curves)
}


# -----------------------------------------------------------------------------
# Main function for single-arm stratified estimator.
# -----------------------------------------------------------------------------

#' Single-Arm Area Under the Cumulative Count Curve
#'
#' Confidence intervals and p-values for the difference and ratio of areas under
#' the mean cumulative count curves, comparing treatment (arm = 1) with
#' reference (arm = 0).
#'
#' @param data Formatted data.frame. \code{\link{FormatData}}.
#' @param tau Truncation time.
#' @param alpha Alpha level.
#' @param boot Logical, construct bootstrap confidence intervals?
#' @param reps Replicates for bootstrap/permutation inference.
#' @return Object of class \code{CompStratAUCs} with these slots:
#' \itemize{
#'   \item `@Areas`: The AUC for each arm.
#'   \item `@CIs`: Observed difference and ratio in areas with confidence intervals.
#'   \item `@Curves`: Mean cumulative count curve for each arm; averaged across strata
#'     if present.
#'   \item `@Pvals`: Bootstrap and permutation p-values.
#'   \item `@Reps`: Bootstrap and permutation realizations of the test statistics.
#'   \item `@Weights`: Per-stratum weights and AUCs.
#' }
SingleArmStratAUC <- function(
    data,
    tau,
    alpha = 0.05,
    boot = FALSE,
    reps = 2000
) {
  
  # Observed test stats.
  obs <- CalcStratAUC(
    data = data,
    alpha = alpha,
    tau = tau,
    return_areas = TRUE
  )
  obs_stats <- obs$contrasts
  
  # CIs.
  cis <- obs_stats %>% dplyr::select(-c("p"))
  cis <- data.frame(method = "asymptotic", cis)
  
  # P-values.
  pvals <- obs_stats %>% dplyr::select(c("contrast", "observed", "p"))
  pvals <- data.frame(method = "asymptotic", pvals)
  
  # Simulation replicates.
  sim_reps <- list()
  
  # -------------------------------------------------------
  
  # Bootstrap inference.
  if (boot) {
    
    # Simulate.
    boot_sim <- BootSimStrat(
      data = data,
      tau = tau,
      alpha = alpha,
      reps = reps
    )
    sim_reps$boot_sim <- boot_sim
    
    # Confidence intervals.
    boot_cis <- BootCIs(
      sim = boot_sim,
      obs_stats = obs_stats,
      alpha = alpha
    )
    cis <- rbind(
      cis,
      boot_cis
    )
    cis <- cis[order(cis$contrast), ]
  
  }
  
  # -------------------------------------------------------
  
  # Output
  out <- methods::new(
    Class = "CompStratAUCs",
    StratumAreas = obs$stratum_areas,
    MargAreas = obs$marg_areas,
    CIs = cis,
    MCF = obs$avg_mcf,
    Reps = sim_reps,
    Pvals = pvals
  )
  
  return(out)
}


# -----------------------------------------------------------------------------
# Main function for two-arm stratified estimator.
# -----------------------------------------------------------------------------

#' Inference on the Area Under the Cumulative Count Curve
#'
#' Confidence intervals and p-values for the difference and ratio of areas under
#' the mean cumulative count curves, comparing treatment (arm = 1) with
#' reference (arm = 0).
#'
#' @param data Formatted data.frame. \code{\link{FormatData}}.
#' @param tau Truncation time.
#' @param alpha Alpha level.
#' @param boot Logical, construct bootstrap confidence intervals?
#' @param perm Logical, perform permutation test?
#' @param reps Replicates for bootstrap/permutation inference.
#' @return Object of class \code{CompStratAUCs} with these slots:
#' \itemize{
#'   \item `@Areas`: The AUC for each arm.
#'   \item `@CIs`: Observed difference and ratio in areas with confidence intervals.
#'   \item `@Curves`: Mean cumulative count curve for each arm; averaged across strata
#'     if present.
#'   \item `@Pvals`: Bootstrap and permutation p-values.
#'   \item `@Reps`: Bootstrap and permutation realizations of the test statistics.
#'   \item `@Weights`: Per-stratum weights and AUCs.
#' }
#' @examples
#' \donttest{
#' # Simulate data set.
#' n <- 100
#' covariates <- data.frame(
#'   arm = c(rep(1, n/2), rep(0, n/2)),
#'   strata = stats::rbinom(n, 1, 0.2)
#' )
#' data <- GenData(
#'   beta_event = c(log(0.5), log(0.8)),
#'   covariates = covariates
#' )
#'
#' aucs <- CompareAUCs(
#'   data,
#'   strata = data$strata,
#'   tau = 2,
#'   boot = TRUE,
#'   perm = TRUE,
#'   reps = 25,
#'   alpha = 0.05
#' )
#' show(aucs)
#' }
CompareStratAUCs <- function(
  data,
  tau,
  alpha = 0.05,
  boot = FALSE,
  perm = FALSE,
  reps = 2000
) {
  obs <- CalcStratAUC(
    data = data,
    alpha = alpha,
    tau = tau,
    return_areas = TRUE
  )
  obs_stats <- obs$contrasts

  res <- .AddResamplingResults(
    obs_stats = obs_stats,
    data = data,
    tau = tau,
    alpha = alpha,
    boot = boot,
    perm = perm,
    reps = reps,
    boot_sim_fun = BootSimStrat,
    perm_sim_fun = PermSimStrat
  )
  pvals <- res$pvals
  pvals <- pvals[order(pvals$observed), ]

  methods::new(
    Class = "CompStratAUCs",
    StratumAreas = obs$stratum_areas,
    MargAreas = obs$marg_areas,
    CIs = res$cis,
    MCF = obs$avg_mcf,
    Reps = res$sim_reps,
    Pvals = pvals
  )
}
