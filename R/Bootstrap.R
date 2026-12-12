# Purpose: Functions for bootstrap simulation.
# Updated: 2024-02-24

# -----------------------------------------------------------------------------
# Grouped bootstrap (from Resampling.R)
# -----------------------------------------------------------------------------

#' Grouped Bootstrap.
#'
#' Bootstrap observations grouped by an index.
#'
#' @param data Data.frame containing `idx`.
#' @return Bootstrapped data.frame.
#' @noRd
GroupBoot <- function(data) {
  ids <- sort(unique(data$idx))
  n <- length(ids)
  split_data <- split(data, data$idx)
  key <- sample(x = n, size = n, replace = TRUE)
  out <- split_data[key]
  Relab <- function(i) {
    sub <- out[[i]]
    sub$idx <- ids[i]
    return(sub)
  }
  out <- lapply(seq_len(n), Relab)
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  return(out)
}

#' Stratified, Grouped Bootstrap.
#'
#' @param data Data.frame containing `idx` and `strata`.
#' @return Bootstrapped data.frame.
#' @noRd
StratGroupBoot <- function(data) {
  out <- lapply(split(x = data, f = data$strata, drop = TRUE), GroupBoot)
  out <- do.call(rbind, out)
  return(out)
}

.ValidateResamplingReps <- function(reps) {
  if (!is.numeric(reps) || length(reps) != 1L || !is.finite(reps) ||
      reps < 1 || reps != floor(reps)) {
    stop("The number of resampling replicates must be a positive integer.", call. = FALSE)
  }
}

#' Bootstrap draws for a stratified analysis
#'
#' @param data Formatted long-format event data.
#' @param tau Truncation time.
#' @param alpha Two-sided significance level.
#' @param reps Number of bootstrap replicates.
#' @return Data frame of bootstrap area or contrast estimates.
BootSimStrat <- function(data, tau, alpha = 0.05, reps = 2000) {
  arms <- split(data, data$arm, drop = TRUE)
  draws <- vapply(seq_len(reps), function(i) {
    boot <- do.call(rbind, lapply(arms, StratGroupBoot))
    CalcStratAUC(boot, tau = tau, alpha = alpha, calc_var = FALSE)$observed
  }, numeric(length(arms)))
  if (length(arms) == 1L) {
    data.frame(area = draws)
  } else {
    data.frame(boot_diff = draws[1L, ], boot_ratio = draws[2L, ])
  }
}

#' Bootstrap draws for an augmented comparison
#'
#' @inheritParams BootSimStrat
#' @return Data frame of bootstrap adjusted differences.
BootSimAug <- function(data, tau, alpha = 0.05, reps = 2000) {
  arms <- split(data, data$arm, drop = TRUE)
  draws <- vapply(seq_len(reps), function(i) {
    boot <- do.call(rbind, lapply(arms, GroupBoot))
    .CalcAugAUC(boot, tau = tau, alpha = alpha, estimates_only = TRUE)
  }, numeric(1L))
  data.frame(boot_diff = draws)
}
