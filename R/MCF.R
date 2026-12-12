# Purpose: R wrapper for CalcMCF function.
# Updated: 2024-02-21

#' Calculate Mean Cumulative Function
#' 
#' Tabulates the mean cumulative function. See equation 2.1 of 
#'  <doi:10.1111/j.0006-341X.2000.00554.x>.
#'  
#' @param idx Unique subject index. 
#' @param status Status, coded as 0 for censoring, 1 for event, 2 for death. 
#' @param time Observation time.
#' @param calc_var Calculate variance of the MCF?
#' @param jump_weights Jump weights.
#' @return Data.frame with these columns:
#' \itemize{
#'    \item `times`, distinct observation times.
#'    \item `censor`, number of censorings.
#'    \item `death`, number of deaths.
#'    \item `event`, number of events.
#'    \item `haz`, instantaneous hazard (of death).
#'    \item `surv`, survival probability.
#'    \item `event_rate`, instantaneous event rate.
#'    \item `mcf`, mean cumulative function. 
#'    \item `se_mcf`, standard error of the MCF.
#' }
#' @details With \code{calc_var = TRUE}, \code{var_mcf} is the mean squared
#'   exact empirical influence-function contribution at each time, and
#'   \code{se_mcf = sqrt(var_mcf / n)}, where \code{n} is the number of subjects.
#'   These pointwise variances are allowed to decrease over time.
#'   A subject without a censoring or death row stays at risk through the end
#'   of the supplied time grid. See \code{FormatData} to add or require terminal rows.
#' @export
CalcMCF <- function(
  idx,
  status,
  time,
  calc_var = TRUE,
  jump_weights = NULL
){
  
  # Jump weights.
  n <- length(idx)
  if (is.null(jump_weights)) jump_weights <- 1
  if (length(jump_weights) == 1L) jump_weights <- rep(jump_weights, n)
  
  # Call MCF.
  out <- CalcMCFCpp(
    idx = idx,
    status = status,
    time = time,
    weights = jump_weights,
    calc_var = calc_var
  )
  return(out)
}

