# Purpose: Calculations of the AUC.
# Updated: 2025-11-08

# -----------------------------------------------------------------------------
# Area under the mean cumulative function.
# -----------------------------------------------------------------------------

.FollowUpByGroup <- function(data, groups) {
  time <- status <- NULL
  data[data$status != 1L, , drop = FALSE] %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(groups))) %>%
    dplyr::summarise(
      last_time = max(time),
      ends_in_death = all(status[time == max(time)] == 2L),
      .groups = "drop"
    )
}

# The default is bounded by the latest observed end even when all curves have
# reached zero terminal-event survival.
.ResolveAUCTau <- function(tau, follow_up) {
  observed_end <- max(follow_up$last_time)
  # When all subjects still at risk die, estimated survival is zero thereafter.
  common_end <- min(c(observed_end, follow_up$last_time[!follow_up$ends_in_death]))
  if (is.null(tau)) return(common_end)

  if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau < 0) {
    stop("tau must be a finite, non-negative number.", call. = FALSE)
  }
  if (tau > observed_end) {
    warning("Requested tau (", tau, ") is beyond the observed follow-up range (ends at ",
            observed_end, "). The fitted curves are carried forward as constants.", call. = FALSE)
  } else if (tau > common_end) {
    warning("Requested tau (", tau, ") is beyond common supported follow-up (ends at ",
            common_end, "). The fitted curves are carried forward as constants where needed.",
            call. = FALSE)
  }
  tau
}

#' Find Area Under the Curve
#'
#' @param times Time points.
#' @param values Values.
#' @param tau Truncation time.
#' @return Numeric area under the curve.
#' @export
AUC <- function(times, values, tau) {
  
  # Extend times to include 0 and tau.
  times_ext <- c(0, times, tau)
  values_ext <- c(0, values)
  deltas <- diff(values_ext)
  if (any(deltas < 0)) {
    stop("The values supplied to AUC should be monotone increasing.")
  }
  
  # Step intervals.
  lefts <- utils::head(times_ext, -1)
  rights <- utils::tail(times_ext, -1)
  heights <- values_ext
  
  # Clip intervals to [0, tau].
  lefts <- pmax(lefts, 0)
  rights <- pmin(rights, tau)
  
  # Compute widths and contribution
  widths <- rights - lefts
  area <- sum(widths[widths > 0] * heights[widths > 0])
  return(area)
}


#' Calculate Variance of AUC
#' 
#' @param data Data.frame containing (idx, status, time).
#' @param tau Truncation time.
#' @param mcf Tabulated MCF, if already computed.
#' @param return_psi Return influence function contributions?
#' @param jump_weights Optional column of jump weights, controlling the size of the jump
#'   in the cumulative count curve at times with status == 1.
#' @return Numeric variance.
#' @details As in \code{CalcMCF}, a subject without a censoring or death row
#'   stays at risk through the end of the supplied time grid.
#' @export
VarAUC <- function(data, tau, mcf = NULL, return_psi = FALSE, jump_weights = NULL) {
  
  if (is.null(jump_weights)) {
    jump_weights <- 1
  }
  data$jump_weights <- jump_weights
  
  if (is.null(mcf)) {
    mcf <- CalcMCF(
      idx = data$idx, 
      status = data$status, 
      time = data$time, 
      jump_weights = data$jump_weights, 
      calc_var = FALSE
    )
  }
  
  # Variance calculation.
  out <- PsiAUC(
    event_rate = mcf$weighted_event_rate,
    grid_time = mcf$time,
    idx = data$idx,
    haz = mcf$haz,
    nar = mcf$nar,
    status = data$status,
    surv = mcf$surv,
    tau = tau,
    time = data$time,
    weights = data$jump_weights
  )
  
  if (return_psi) {
    return(out)
  } else {
    return(mean(out$psi^2))
  }
}

