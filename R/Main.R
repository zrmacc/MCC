# Purpose: Main function for package.
# Updated: 2024-02-19

# -----------------------------------------------------------------------------
# Single-sample.
# -----------------------------------------------------------------------------

#' Single Arm Area Under the Cumulative Count Curve
#'
#' @param data Data.frame. 
#' @param alpha Type I error level.
#' @param boot Logical, construct bootstrap confidence intervals (slow)?
#' @param cens_after_last Add censoring at the last recurrent event for subjects
#'   without a terminal row? If \code{FALSE}, a censoring or death row is required.
#' @param idx_name Name of column containing a unique subject index.
#' @param reps Number of replicates for bootstrap inference.
#' @param status_name Name of column containing the status. Must be coded as 0 for
#'   censoring, 1 for event, 2 for death. Each subject should have an 
#'   observation-terminating event, either censoring or death.
#' @param strata Optional stratification factor.
#' @param tau Non-negative truncation time. The default uses the common supported
#'   follow-up across contributing strata. A supplied time beyond that support
#'   or the observed follow-up range is used with a warning and constant
#'   continuation of the fitted curve. Strata that end in death for all
#'   subjects still at risk do not shorten the common follow-up.
#' @param time_name Name of column containing the observation time.
#' @param jump_weights Optional column of jump weights, controlling the size of the jump
#'   in the cumulative count curve at times with status == 1.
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
#' @export
#' @examples
#' # Simulate data set.
#' covar <- data.frame(strata = rep(c(1, 2), each = 50))
#' data <- GenData(beta_event = log(0.5), covariates = covar)
#' # Calculate AUC.
#' auc <- SingleArmAUC(data, strata = data$strata, tau = 2)
#' \donttest{auc <- SingleArmAUC(data, boot = TRUE, reps = 100, strata = data$strata, tau = 2)}
#' show(auc)
SingleArmAUC <- function(
    data,
    alpha = 0.05,
    boot = FALSE,
    cens_after_last = TRUE,
    idx_name = "idx",
    reps = 2000,
    status_name = "status",
    strata = NULL,
    tau = NULL,
    time_name = "time",
    jump_weights = NULL
) {
  
  if (boot) .ValidateResamplingReps(reps)
  data <- FormatData(
    data,
    arm_name = NULL,
    cens_after_last = cens_after_last,
    idx_name = idx_name,
    status_name = status_name,
    strata = strata,
    time_name = time_name,
    jump_weights = jump_weights
  )

  tau <- .ResolveAUCTau(tau, .FollowUpByGroup(data, "strata"))

  # Calculate AUC.
  data$arm <- 0
  out <- SingleArmStratAUC(
    data = data,
    tau = tau,
    alpha = alpha,
    boot = boot,
    reps = reps
  )
  
  # Output.
  return(out)
}


# -----------------------------------------------------------------------------
# Two-sample.
# -----------------------------------------------------------------------------


#' Inference on the Area Under the Cumulative Count Curve
#'
#' Confidence intervals and p-values for the difference and ratio of areas under
#' the mean cumulative count curves, comparing treatment (arm = 1) with
#' reference (arm = 0).
#' 
#' Permutation tests shuffle treatment assignments at the subject level within
#' the supplied strata, or across subjects when strata are omitted. Use this
#' test when the assignments are exchangeable under the null within those
#' strata. The two-sided Monte Carlo tail includes ties. Bootstrap p-values
#' use centered contrasts, with ratios tested on the log scale. The bootstrap
#' ratio interval requires a positive reference area in the data and every
#' draw. Log-ratio tests also require positive treatment areas.
#'
#' @param data Data.frame. 
#' @param alpha Type I error level.
#' @param arm_name Name of column containing treatment arm. Must be coded as 1
#'   for treatment, 0 for reference.
#' @param boot Logical, construct bootstrap confidence intervals (slow)?
#' @param cens_after_last Add censoring at the last recurrent event for subjects
#'   without a terminal row? If \code{FALSE}, a censoring or death row is required.
#' @param covars Optional baseline covariates. Supply one row per input
#'   observation in input order or one row per subject keyed by `idx_name`.
#'   Expand factor and interaction terms before fitting.
#' @param idx_name Name of column containing a unique subject index.
#' @param perm Logical, perform permutation test (slow)?
#' @param reps Number of replicates for bootstrap/permutation inference.
#' @param status_name Name of column containing the status. Must be coded as 0 for
#'   censoring, 1 for event, 2 for death. Each subject should have an 
#'   observation-terminating event, either censoring or death.
#' @param strata Optional stratum per input row, constant within subject.
#'   Each observed stratum must include both arms. Supply either strata or
#'   covariates.
#' @param tau Non-negative truncation time. The default uses the common supported
#'   follow-up across contributing arms and strata. A supplied time beyond that
#'   support or the observed follow-up range is used with a warning and constant
#'   continuation of the fitted curves. Arm-stratum groups that end in death
#'   for all subjects still at risk do not shorten the common follow-up.
#' @param time_name Name of column containing the observation time.
#' @param jump_weights Optional column of jump weights, controlling the size of the jump
#'   in the cumulative count curve at times with status == 1.
#' @return Object of class \code{CompStratAUCs} or \code{CompAugAUCs} with these slots:
#' \itemize{
#'   \item `@Areas`: The AUC for each arm.
#'   \item `@CIs`: Observed difference and ratio in areas with confidence intervals.
#'   \item `@Curves`: Mean cumulative count curve for each arm; averaged across strata
#'     if present.
#'   \item `@Pvals`: Bootstrap and permutation p-values.
#'   \item `@Reps`: Bootstrap and permutation realizations of the test statistics.
#'   \item `@Weights`: Per-stratum weights and AUCs.
#' }
#' @export
#' @examples
#' \donttest{
#' # Simulate data set.
#' covariates <- data.frame(arm = c(rep(1, 50), rep(0, 50)))
#' data <- GenData(
#'   beta_event = log(0.5),
#'   covariates = covariates
#' )
#'
#' aucs <- CompareAUCs(
#'   data,
#'   tau = 2,
#'   boot = TRUE,
#'   perm = TRUE,
#'   reps = 25,
#'   alpha = 0.05
#' )
#' show(aucs)
#' }
CompareAUCs <- function(
  data,
  alpha = 0.05,
  arm_name = "arm",
  boot = FALSE,
  cens_after_last = TRUE,
  covars = NULL,
  idx_name = "idx",
  perm = FALSE,
  reps = 2000,
  status_name = "status",
  strata = NULL,
  tau = NULL,
  time_name = "time",
  jump_weights = NULL
) {
  
  # Check that covariates and strata are not both provided.
  if (!is.null(covars) & !is.null(strata)) {
    msg <- paste0(
      "If adjustment for both strata and covariates is needed,\n",
      "include strata indicators within the covariates.")
    stop(msg)
  }
  
  if (boot || perm) .ValidateResamplingReps(reps)
  data <- FormatData(
    data,
    arm_name = arm_name,
    cens_after_last = cens_after_last,
    covars = covars,
    idx_name = idx_name,
    status_name = status_name,
    strata = strata,
    time_name = time_name,
    jump_weights = jump_weights
  )
  if (!setequal(data$arm, 0:1)) {
    stop("Supply observations in both arms, coded 0 and 1.", call. = FALSE)
  }
  if (!is.null(data$strata)) {
    arm_counts <- vapply(split(data$arm, data$strata, drop = TRUE),
                         function(arm) length(unique(arm)), integer(1L))
    if (any(arm_counts != 2L)) {
      stop("Each observed stratum must include subjects from both arms.", call. = FALSE)
    }
  }

  groups <- if (is.null(data$strata)) "arm" else c("arm", "strata")
  tau <- .ResolveAUCTau(tau, .FollowUpByGroup(data, groups))
  
  # Select analysis method.
  if (!is.null(covars)) {
    Analysis <- CompareAugAUCs
  } else {
    Analysis <- CompareStratAUCs
  }
  out <- Analysis(
    data = data,
    tau = tau,
    alpha = alpha,
    boot = boot,
    perm = perm,
    reps = reps
  )
  
  # Output.
  return(out)
}

