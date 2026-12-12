# Purpose: Permutation inference at the subject level.

#' Permute Treatment Assignments
#'
#' @param data Data frame containing arm, idx, and optional strata.
#' @return Data frame with arm labels permuted within strata.
#' @noRd
PermData <- function(data) {
  subjects <- data[!duplicated(data$idx), , drop = FALSE]
  blocks <- if (is.null(subjects$strata)) {
    list(seq_len(nrow(subjects)))
  } else {
    split(seq_len(nrow(subjects)), subjects$strata, drop = TRUE)
  }
  for (block in blocks) {
    subjects$arm[block] <- subjects$arm[block[sample.int(length(block))]]
  }
  data$arm <- subjects$arm[match(data$idx, subjects$idx)]
  data
}

#' Inclusive two-sided Monte Carlo p-value
#' @noRd
CalcP <- function(draws, observed) {
  if (!is.finite(observed) || !length(draws) || any(!is.finite(draws))) {
    return(NA_real_)
  }
  cutoff <- abs(observed) * (1 - 64 * .Machine$double.eps)
  (1 + sum(abs(draws) >= cutoff)) / (length(draws) + 1)
}

.LogRatio <- function(x) {
  valid <- is.finite(x) & x > 0
  result <- rep(NA_real_, length(x))
  result[valid] <- log(x[valid])
  result
}

.ResamplingP <- function(draws, observed, ratio = FALSE, bootstrap = FALSE) {
  if (ratio) {
    draws <- .LogRatio(draws)
    observed <- .LogRatio(observed)
  }
  if (bootstrap) draws <- draws - observed
  CalcP(draws, observed)
}

#' Permutation draws for a stratified comparison
#'
#' @param data Formatted long-format event data.
#' @param tau Truncation time.
#' @param alpha Two-sided significance level.
#' @param reps Number of permutations.
#' @return Data frame of permuted differences and ratios.
PermSimStrat <- function(data, tau, alpha = 0.05, reps = 2000) {
  draws <- vapply(seq_len(reps), function(i) {
    CalcStratAUC(PermData(data), tau = tau, alpha = alpha, calc_var = FALSE)$observed
  }, numeric(2L))
  data.frame(perm_diff = draws[1L, ], perm_ratio = draws[2L, ])
}

#' Permutation draws for an augmented comparison
#'
#' @inheritParams PermSimStrat
#' @return Data frame of permuted adjusted differences.
PermSimAug <- function(data, tau, alpha = 0.05, reps = 2000) {
  draws <- vapply(seq_len(reps), function(i) {
    .CalcAugAUC(PermData(data), tau = tau, alpha = alpha, estimates_only = TRUE)
  }, numeric(1L))
  data.frame(perm_diff = draws)
}
