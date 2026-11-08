# Purpose: Influence function at truncation time tau (MCF or AUC).
# Updated: 2026-03-08

#' Calculate Influence Function at Truncation Time
#'
#' Returns the influence function contributions (idx, psi) at the truncation
#' time \code{tau}. One row per subject. The choice of \code{type} determines
#' whether the influence is for the mean cumulative function (MCF) at \code{tau}
#' or for the area under the MCF up to \code{tau} (AUC).
#'
#' @param data Data.frame with columns \code{idx}, \code{status}, \code{time}.
#' @param tau Truncation time.
#' @param type Character. \code{"MCF"} for the MCF influence at \code{tau}, or
#'   \code{"AUC"} for the AUC influence (area under the MCF up to \code{tau}).
#' @param mcf Tabulated MCF as returned by \code{\link{CalcMCF}}. If \code{NULL},
#'   computed from \code{data}.
#' @param jump_weights Optional numeric vector of jump weights (one per row of
#'   \code{data}).
#' @return Data.frame with columns \code{idx}, \code{psi} (one row per subject).
#' @details Contributions are exact directional derivatives of the empirical
#'   MCF or AUMCF functional in centered subject directions. They retain the
#'   empirical survival-product jump terms and count recurrent events before
#'   the survival decrement at a shared recurrent-event and death time.
#' @export
InfluenceFunction <- function(
    data,
    tau,
    type = c("MCF", "AUC"),
    mcf = NULL,
    jump_weights = NULL
) {

  type <- match.arg(type)

  if (is.null(jump_weights)) {
    jump_weights <- rep(1, nrow(data))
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

  if (type == "AUC") {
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
  } else {
    prop_risk <- mcf$nar / mcf$nar[1]
    out <- PsiMCF(
      idx = data$idx,
      event_rate = mcf$weighted_event_rate,
      haz = mcf$haz,
      mcf = mcf$mcf,
      prop_risk = prop_risk,
      status = data$status,
      surv = mcf$surv,
      time = data$time,
      weights = data$jump_weights,
      tau = tau
    )
  }
  return(out)
}
