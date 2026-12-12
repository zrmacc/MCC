# Purpose: Combine resampling and asymptotic inference.

.ResampledPValues <- function(sim, obs_stats, method) {
  bootstrap <- method == "bootstrap"
  prefix <- if (bootstrap) "boot_" else "perm_"
  p <- vapply(seq_len(nrow(obs_stats)), function(i) {
    ratio <- obs_stats$contrast[i] == "A1/A0"
    column <- paste0(prefix, if (ratio) "ratio" else "diff")
    .ResamplingP(sim[[column]], obs_stats$observed[i], ratio, bootstrap)
  }, numeric(1L))
  data.frame(method = method, contrast = obs_stats$contrast,
             observed = obs_stats$observed, p = p)
}

#' Assemble asymptotic and resampling inference
#' @noRd
.AddResamplingResults <- function(obs_stats, data, tau, alpha, boot, perm, reps,
                                  boot_sim_fun, perm_sim_fun) {
  cis <- data.frame(method = "asymptotic", obs_stats[setdiff(names(obs_stats), "p")])
  pvals <- data.frame(method = "asymptotic", obs_stats[c("contrast", "observed", "p")])
  sim_reps <- list()

  if (boot) {
    boot_sim <- boot_sim_fun(data, tau = tau, alpha = alpha, reps = reps)
    sim_reps$boot_sim <- boot_sim
    cis <- rbind(cis, BootCIs(boot_sim, obs_stats, alpha))
    cis <- cis[order(cis$contrast), ]
    pvals <- rbind(pvals, .ResampledPValues(boot_sim, obs_stats, "bootstrap"))
  }
  if (perm) {
    perm_sim <- perm_sim_fun(data, tau = tau, alpha = alpha, reps = reps)
    sim_reps$perm_sim <- perm_sim
    pvals <- rbind(pvals, .ResampledPValues(perm_sim, obs_stats, "permutation"))
  }
  list(cis = cis, pvals = pvals, sim_reps = sim_reps)
}

.BootstrapSummary <- function(draws, observed, alpha, ratio = FALSE) {
  if (ratio) {
    draws <- .LogRatio(draws)
    observed <- .LogRatio(observed)
  }
  if (!is.finite(observed) || !length(draws) || any(!is.finite(draws))) {
    return(c(se = NA_real_, lower = NA_real_, upper = NA_real_))
  }
  interval <- stats::quantile(draws, probs = c(alpha / 2, 1 - alpha / 2), names = FALSE)
  se <- stats::sd(draws)
  if (ratio) {
    se <- exp(mean(draws)) * se
    interval <- exp(interval)
  }
  c(se = se, lower = interval[1L], upper = interval[2L])
}

#' Percentile bootstrap confidence intervals
#'
#' @param sim Data frame of bootstrap estimates.
#' @param obs_stats Observed contrasts.
#' @param alpha Two-sided significance level.
#' @return Data frame of percentile bootstrap intervals.
BootCIs <- function(sim, obs_stats, alpha = 0.05) {
  do.call(rbind, lapply(seq_len(nrow(obs_stats)), function(i) {
    contrast <- obs_stats$contrast[i]
    observed <- obs_stats$observed[i]
    column <- switch(contrast, A0 = "area", "A1-A0" = "boot_diff", "A1/A0" = "boot_ratio")
    bounds <- .BootstrapSummary(sim[[column]], observed, alpha, ratio = contrast == "A1/A0")
    data.frame(method = "bootstrap", contrast = contrast, observed = observed,
               se = bounds[["se"]], lower = bounds[["lower"]], upper = bounds[["upper"]])
  }))
}
