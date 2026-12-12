# Purpose: Main function for multivariate AUC comparison.
# Updated: 2026-06-16

#' Inference on Multivariate Areas Under the Cumulative Count Curves
#'
#' Confidence intervals and p-values for the multivariate difference in areas
#' under the mean cumulative count curves, comparing treatment (arm = 1) with
#' reference (arm = 0). By default returns the K-dimensional contrast vector
#' \eqn{\hat{\Delta}(\tau)}; optional \code{process_weights} provide a
#' secondary scalar combination \eqn{w^\top\hat{\Delta}(\tau)} in the
#' \code{Weighted} slot.
#'
#' @section Terminal events:
#' Data are in long format with an \code{event_type} column on every row.
#' Recurrent events (\code{status == 1}) must have a non-missing event type.
#' For each event type \eqn{k} for which a subject is at risk (see section
#' \strong{Risk sets}), follow-up must end with a single observation-terminating
#' event (\code{status} is 0 or 2). A terminal row with missing
#' \code{event_type} ends follow-up for all event types; a terminal row with
#' \code{event_type = k} ends follow-up for process \eqn{k} only. The earlier
#' terminal time determines follow-up when both rows apply, with death taking
#' precedence over censoring at a tie. A later recurrent event is an input
#' error. If a patient
#' has a terminal event for some event types but not others, then by default
#' (\code{cens_after_last = TRUE}) a censoring row is added at the last
#' recurrent event time for each remaining at-risk event type. With
#' \code{cens_after_last = FALSE}, a missing terminal row is an input error.
#'
#' @section Risk sets:
#' A subject is at risk for process \eqn{k} if they have at least one row with
#' non-missing \code{event_type = k} (recurrent or typed terminal). Subjects
#' with no type-\eqn{k} rows are excluded from the analysis of \eqn{k}. A global
#' terminal row does not place a subject in the risk set for processes without
#' typed rows. To include a subject at risk for \eqn{k} with zero recurrent
#' type-\eqn{k} events, add a typed censoring or death row with
#' \code{event_type = k}. Drop event rows that should not count before calling
#' this function.
#'
#' @section Inference:
#' When \code{reps = NULL} (default), Wald confidence intervals are based on
#' the influence-function covariance. These are marginal (per event type), not
#' simultaneous over \eqn{\hat{\Delta}}. When \code{reps} is a positive
#' integer, subject-level bootstrap intervals and centered, two-sided
#' bootstrap p-values are appended. If a draw lacks eligible subjects in an
#' arm, the affected contrast is undefined. Bootstrap inference requires a
#' defined estimate in every draw.
#'
#' @param data Data.frame in long format with columns for arm, subject index,
#'   time, status, and event type.
#' @param alpha Type I error level.
#' @param arm_name Name of treatment arm column (1 = treatment, 0 = reference).
#' @param cens_after_last Add censoring at the last recurrent event for an
#'   at-risk process without a terminal row? If \code{FALSE}, a row is required.
#' @param covars Optional baseline covariates for augmentation. Supply one row
#'   per input observation in input order or one row per subject keyed by
#'   `idx_name`.
#' @param event_type_name Name of event type column.
#' @param idx_name Name of subject index column.
#' @param reps Number of bootstrap replicates; \code{NULL} for asymptotic only.
#' @param status_name Name of status column (0 = censor, 1 = event, 2 = death).
#' @param tau Non-negative truncation time. The default uses the common supported
#'   follow-up across arms and event processes. A supplied time beyond that
#'   support or the observed follow-up range is used with a warning and constant
#'   continuation of the fitted curves. Arm-process groups that end in death
#'   for all subjects still at risk do not shorten the common follow-up.
#' @param time_name Name of time column.
#' @param process_weights Optional numeric vector of length \eqn{K} defining
#'   contrast weights for the secondary scalar estimand
#'   \eqn{w^\top\hat{\Delta}(\tau)} in the \code{Weighted} slot.
#' @return Object of class \code{CompMvAugAUCs}.
#' @seealso \code{\link{CompareAUCs}} for univariate analysis.
#' @export
#' @examples
#' \donttest{
#' # K = 1 (backward compatible with univariate data).
#' covariates <- data.frame(arm = c(rep(1, 50), rep(0, 50)))
#' data <- GenData(beta_event = log(0.5), covariates = covariates)
#' mv <- CompareMvAUCs(data, tau = 2)
#' show(mv)
#' }
CompareMvAUCs <- function(
    data,
    alpha = 0.05,
    arm_name = "arm",
    cens_after_last = TRUE,
    covars = NULL,
    event_type_name = "event_type",
    idx_name = "idx",
    reps = NULL,
    status_name = "status",
    tau = NULL,
    time_name = "time",
    process_weights = NULL
) {

  if (!is.null(reps)) .ValidateResamplingReps(reps)
  fmt <- FormatMvData(
    data = data,
    arm_name = arm_name,
    cens_after_last = cens_after_last,
    covars = covars,
    event_type_name = event_type_name,
    idx_name = idx_name,
    status_name = status_name,
    time_name = time_name
  )

  data <- fmt$data
  if (!setequal(data$arm, 0:1)) {
    stop("Supply observations in both arms, coded 0 and 1.", call. = FALSE)
  }
  event_types <- fmt$event_types
  cens_after_last <- if (fmt$univariate_path) {
    cens_after_last
  } else {
    fmt$cens_after_last
  }

  covar_cols <- NULL
  if (!is.null(covars)) {
    covar_cols <- setdiff(
      names(data),
      c(
        "arm", "idx", "status", "time", "jump_weights", "strata",
        "event_type", "orig_idx"
      )
    )
  }

  follow_up <- if (fmt$univariate_path) .FollowUpByGroup(data, "arm") else fmt$follow_up
  tau <- .ResolveAUCTau(tau, follow_up)

  obs <- CalcMvAugAUC(
    data = data,
    event_types = event_types,
    tau = tau,
    alpha = alpha,
    cens_after_last = cens_after_last,
    covar_cols = covar_cols,
    process_weights = process_weights,
    return_areas = TRUE
  )

  obs_stats <- obs$contrasts
  res <- .AddMvResamplingResults(
    obs_stats = obs_stats,
    data = data,
    event_types = event_types,
    tau = tau,
    alpha = alpha,
    reps = reps,
    cens_after_last = cens_after_last,
    covar_cols = covar_cols
  )

  weighted <- obs$weighted
  if (is.null(process_weights)) {
    weighted <- data.frame()
  }

  methods::new(
    Class = "CompMvAugAUCs",
    Areas = obs$marg_areas,
    CIs = res$cis,
    CovDelta = obs$cov_delta,
    CovTheta = obs$cov_theta,
    MCF = obs$mcf,
    Pvals = res$pvals,
    Reps = res$sim_reps,
    Weighted = weighted
  )
}
