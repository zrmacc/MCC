# Purpose: Bootstrap inference for multivariate AUC contrasts.

#' Assemble multivariate confidence intervals and p-values
#' @noRd
.AddMvResamplingResults <- function(obs_stats, data, event_types, tau, alpha, reps,
                                    cens_after_last, covar_cols) {
  cis <- data.frame(method = "asymptotic", obs_stats[setdiff(names(obs_stats), "p")])
  pvals <- data.frame(method = "asymptotic",
                      obs_stats[c("contrast", "event_type", "observed", "p")])
  sim_reps <- list()
  if (is.null(reps)) return(list(cis = cis, pvals = pvals, sim_reps = sim_reps))

  boot_sim <- BootSimMvAug(data, event_types, tau, alpha, reps, cens_after_last, covar_cols)
  sim_reps$boot_sim <- boot_sim
  missing <- colSums(!is.finite(as.matrix(boot_sim)))
  if (any(missing > 0L)) {
    affected <- paste0(event_types[missing > 0], " (", missing[missing > 0], "/", reps, ")")
    warning("Bootstrap estimates were undefined for event types ", paste(affected, collapse = ", "),
            ". Bootstrap intervals and p-values are missing for these event types.", call. = FALSE)
  }

  results <- lapply(seq_len(nrow(obs_stats)), function(i) {
    row <- obs_stats[i, ]
    draws <- boot_sim[[paste0("boot_diff_", row$event_type)]]
    interval <- .BootstrapSummary(draws, row$observed, alpha)
    data.frame(method = "bootstrap", contrast = row$contrast, event_type = row$event_type,
               observed = row$observed, se = interval[["se"]], lower = interval[["lower"]],
               upper = interval[["upper"]], p = .ResamplingP(draws, row$observed, bootstrap = TRUE))
  })
  results <- do.call(rbind, results)
  cis <- rbind(cis, results[setdiff(names(results), "p")])
  cis <- cis[order(cis$event_type, cis$method), ]
  pvals <- rbind(pvals, results[names(pvals)])
  list(cis = cis, pvals = pvals, sim_reps = sim_reps)
}

.HasObservedProcess <- function(data, k, cens_after_last) {
  eligible <- .MvAtRiskIdx(data, k)
  if (cens_after_last) return(length(eligible) > 0L)
  terminal <- data$status %in% c(0L, 2L) & (is.na(data$event_type) | data$event_type == k)
  any(eligible %in% data$idx[terminal])
}

#' Bootstrap draws for a multivariate comparison
#' @noRd
BootSimMvAug <- function(data, event_types, tau, alpha = 0.05, reps = 2000,
                         cens_after_last = TRUE, covar_cols = NULL) {
  arms <- split(data, data$arm, drop = TRUE)
  draws <- lapply(seq_len(reps), function(i) {
    boot_arms <- lapply(arms, GroupBoot)
    available <- vapply(event_types, function(k) {
      all(vapply(boot_arms, .HasObservedProcess, logical(1L), k = k,
                 cens_after_last = cens_after_last))
    }, logical(1L))

    estimates <- rep(NA_real_, length(event_types))
    # Joint augmentation uses every process when estimating its coefficients.
    if (any(available) && (is.null(covar_cols) || all(available))) {
      fit <- CalcMvAugAUC(do.call(rbind, boot_arms), event_types[available], tau,
                          alpha, cens_after_last, covar_cols)
      estimates[available] <- fit$contrasts$observed
    }
    estimates
  })
  sim <- as.data.frame(do.call(rbind, draws))
  names(sim) <- paste0("boot_diff_", event_types)
  sim
}
