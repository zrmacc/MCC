test_that("weighted univariate augmentation scales with the jump weights", {
  events <- data.frame(
    idx = 1:12,
    arm = rep(0:1, each = 6),
    time = c(1, 1, 2, 3, 3, 4, 1, 2, 2, 2, 2, 4),
    status = 1L,
    x = c(0, 1, 4, 7, 2, 3, 4, 3, 1, 8, 5, 4)
  )
  data <- rbind(events, transform(events, time = 5, status = 0L))
  weights <- rep(c(1, 2, 3), length.out = nrow(data))
  fit <- CompareAUCs(data, covars = data["x"], tau = 4, jump_weights = weights)
  scaled <- CompareAUCs(data, covars = data["x"], tau = 4, jump_weights = 2 * weights)

  expect_gt(abs(fit@CIs$observed[1L]), 0.1)
  expect_equal(scaled@CIs[1L, c("observed", "se")], 2 * fit@CIs[1L, c("observed", "se")])
  expect_equal(scaled@Areas$se, 2 * fit@Areas$se)
})

test_that("multivariate covariate contributions differentiate eligible means", {
  x <- matrix(c(0, 2, 100, -100, 3, 1, -2, -1), ncol = 2L)
  eligible <- cbind(c(TRUE, TRUE, FALSE, FALSE), c(TRUE, FALSE, TRUE, TRUE))
  means <- function(weights) {
    lapply(seq_len(ncol(eligible)), function(k) {
      use <- eligible[, k]
      colSums(x[use, , drop = FALSE] * weights[use]) / sum(weights[use])
    })
  }
  base_weights <- rep(1 / nrow(x), nrow(x))
  resid <- MCC:::.MvStackResid(x, means(base_weights), eligible)
  epsilon <- 1e-6
  derivative <- t(vapply(seq_len(nrow(x)), function(i) {
    mass <- as.numeric(seq_len(nrow(x)) == i)
    (unlist(means(base_weights + epsilon * (mass - base_weights))) -
       unlist(means(base_weights - epsilon * (mass - base_weights)))) / (2 * epsilon)
  }, numeric(ncol(resid))))

  expect_equal(resid, derivative, tolerance = 1e-8)
  expect_equal(resid[, 1L], c(-2, 2, 0, 0))
})

test_that("ineligible covariates do not affect the adjusted estimate for one process", {
  terminal <- data.frame(idx = 1:12, arm = rep(0:1, each = 6), time = 3,
                         status = 0L, event_type = rep(c(rep(1L, 4), NA, NA), 2))
  events <- transform(terminal[c(2, 4, 9, 10), ], time = 1, status = 1L)
  data <- rbind(terminal, events)
  covars <- data.frame(idx = terminal$idx, x = c(0, 1, 3, 4, 7, 8, 1, 2, 4, 5, 9, 10))
  fit <- CompareMvAUCs(data, covars = covars, tau = 3)

  covars$x[is.na(terminal$event_type)] <- c(1e3, -1e3, -500, 500)
  changed <- CompareMvAUCs(data, covars = covars, tau = 3)
  unadjusted <- CompareMvAUCs(data, tau = 3)
  expect_gt(abs(fit@CIs$observed - unadjusted@CIs$observed), 0.1)
  expect_equal(changed@CIs, fit@CIs)
  expect_equal(changed@CovDelta, fit@CovDelta)
})

test_that("disabling automatic censoring requires terminal rows", {
  data <- data.frame(idx = c("open", "closed", "closed"), status = c(1, 1, 0), time = 1:3)
  expect_error(SingleArmAUC(data, tau = 2, cens_after_last = FALSE),
               "Subject open requires a terminal row")
  explicit <- rbind(data, data.frame(idx = "open", status = 0, time = 1))
  expect_equal(SingleArmAUC(data, tau = 2)@MargAreas,
               SingleArmAUC(explicit, tau = 2, cens_after_last = FALSE)@MargAreas)

  typed <- data.frame(idx = c("one", "one", "two", "two"), arm = rep(0:1, each = 2),
                      time = c(1, 3, 1, 3), status = c(1, 0, 1, 0),
                      event_type = c(1L, 2L, 1L, NA))
  expect_error(CompareMvAUCs(typed, cens_after_last = FALSE),
               "Subject one requires a terminal row .*event type 1")
})

test_that("raw curve and area influence functions match their tabulated risk sets", {
  data <- data.frame(idx = c(1, 2, 2), status = c(1, 1, 0), time = 1:3)
  fit <- CalcMCF(data$idx, data$status, data$time)
  expect_equal(fit$nar, c(2, 2, 2))
  expect_equal(fit$mcf[2L], 1)
  expect_equal(fit$se_mcf[2L], 0)
  expect_equal(InfluenceFunction(data, tau = 2, type = "MCF")$psi, c(0, 0))
  expect_equal(VarAUC(data, tau = 3, return_psi = TRUE)$psi, c(0.5, -0.5))
})

test_that("the AUMCF horizon defaults to common arm and stratum follow-up", {
  terminal <- data.frame(idx = 1:8, arm = rep(0:1, each = 4),
                         strata = rep(c("short", "long"), each = 2, times = 2),
                         time = rep(c(2, 5, 4, 6), each = 2), status = 0L)
  data <- rbind(terminal, transform(terminal[c(1, 3, 5, 7), ], time = 1, status = 1L))
  fit <- CompareAUCs(data, strata = data$strata)
  expect_equal(fit@MargAreas$tau, c(2, 2))
  one_arm <- data[data$arm == 0, ]
  expect_equal(SingleArmAUC(one_arm, strata = one_arm$strata)@MargAreas$tau, 2)

  expect_warning(extended <- CompareAUCs(data, strata = data$strata, tau = 4),
                 "beyond common supported follow-up")
  expect_equal(extended@MargAreas$tau, c(4, 4))
  expect_equal(extended@MargAreas$area, c(1.5, 1.5))
  expect_warning(outside <- CompareAUCs(data, strata = data$strata, tau = 7),
                 "beyond the observed follow-up range")
  expect_equal(outside@MargAreas$tau, c(7, 7))
})

test_that("the multivariate horizon uses effective process ends and permits absorption", {
  data <- data.frame(idx = rep(1:2, each = 4), arm = rep(0:1, each = 4),
                     time = c(1, 2, 1, 5, 1, 4, 1, 6), status = rep(c(1, 0, 1, 0), 2),
                     event_type = rep(c(1L, 1L, 2L, NA), 2))
  fit <- CompareMvAUCs(data)
  expect_equal(unique(fit@Areas$tau), 2)
  expect_warning(CompareMvAUCs(data, tau = 3), "beyond common supported follow-up")

  data$status[data$arm == 0 & data$time == 2] <- 2L
  expect_no_warning(absorbed <- CompareMvAUCs(data, tau = 4))
  expect_equal(CompareMvAUCs(data)@Areas, absorbed@Areas)
  expect_equal(unique(absorbed@Areas$tau), 4)

  # With death and censoring tied at the last exit, survival is still positive.
  tied_censor <- data.frame(idx = 3L, arm = 0L, time = 2, status = 0L, event_type = 1L)
  expect_equal(unique(CompareMvAUCs(rbind(data, tied_censor))@Areas$tau), 2)
})

test_that("marginal pointwise errors combine the stratum sampling variances", {
  terminal <- data.frame(idx = 1:10, arm = 0L, strata = rep(1:2, c(4, 6)),
                         time = 3, status = 0L, jump_weights = 1)
  data <- rbind(terminal, transform(terminal[c(1, 5, 6), ], time = 1, status = 1L))
  one <- data[data$strata == 1, ]
  mcf <- CalcMCF(one$idx, one$status, one$time)
  expect_equal(CalcMargMCF(one)$se_mcf, mcf$se_mcf)

  result <- SingleArmAUC(data, strata = data$strata)@MCF
  expected_var <- sum(c(0.4, 0.6)^2 * c(0.25 * 0.75 / 4, (1 / 3) * (2 / 3) / 6))
  expect_equal(result$se_mcf[result$time == 1], sqrt(expected_var))
  expect_equal(result$var_mcf[result$time == 1], 10 * expected_var)
})

test_that("risk counts drop immediately after exits in both plotting paths", {
  data <- data.frame(idx = 1:2, time = c(1, 3), status = c(0L, 2L))
  at <- c(0, 1, 1.5, 3, 3 + 1e-10, 4)
  expected <- c(2, 2, 1, 1, 0, 0)
  expect_equal(NARCurve(data)(at), expected)
  expect_equal(MCC:::.MvNARCurveFromProc(data)(at), expected)
})
