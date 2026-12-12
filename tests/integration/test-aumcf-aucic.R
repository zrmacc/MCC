# With MCC and CICs installed, run from the MCC package root:
# Rscript -e 'testthat::test_file("tests/integration/test-aumcf-aucic.R", stop_on_failure = TRUE)'

first_event_data <- function(time, status) {
  data.frame(idx = seq_along(time), time = time, status = status)
}

as_mcc_first_event <- function(data) {
  # Count each target event and end its risk time at the same visit.
  terminal_rows <- data[data$status == 1L, , drop = FALSE]
  terminal_rows$status <- rep(2L, nrow(terminal_rows))
  rbind(data, terminal_rows)
}

expect_matching_areas <- function(data, tau, expected, integration_tolerance = 1e-12) {
  mcc <- MCC::SingleArmAUC(as_mcc_first_event(data), tau = tau, cens_after_last = FALSE)
  cic <- CICs::CalcCIC(time = data$time, status = data$status)

  # Each CIC jump contributes its height times the remaining time up to tau.
  cic_exact <- sum(diff(c(0, cic$cic_event)) * pmax(tau - cic$time, 0))
  cic_numeric <- CICs::FindStat(data$time, data$status, sum_stat = "AUC", param = tau)

  expect_equal(mcc@MargAreas$area, expected, tolerance = 1e-12)
  expect_equal(cic_exact, mcc@MargAreas$area, tolerance = 1e-12)
  expect_lte(abs(cic_numeric - mcc@MargAreas$area), integration_tolerance)
}

censored_data <- first_event_data(time = 1:4, status = c(1L, 0L, 1L, 0L))
competing_data <- first_event_data(
  time = c(1, 1, 2, 3, 3, 4),
  status = c(1L, 2L, 0L, 1L, 2L, 0L)
)

test_that("AUMCF equals AUCIC with right censoring and no competing events", {
  # The risk set at the second event has two patients and survival is 3/4.
  expect_matching_areas(censored_data, tau = 4, expected = 3 / 4 + 3 / 8)
})

test_that("AUMCF equals AUCIC with censoring and tied competing events", {
  # The target-event jumps at times 1 and 3 are 1/6 and (2/3) / 3.
  expect_matching_areas(competing_data, tau = 4, expected = 3 / 6 + 2 / 9)
})

test_that("AUMCF equals the exact AUCIC with noninteger event times", {
  data <- first_event_data(
    time = c(0.73, 0.73, 1.22, 1.81, 2.35, 2.77, 3.85),
    status = c(1L, 2L, 0L, 1L, 2L, 1L, 0L)
  )
  tau <- 2.58
  expected <- (tau - 0.73) / 7 + (tau - 1.81) * 5 / 28

  # FindStat uses adaptive quadrature on the step curve.
  expect_matching_areas(data, tau, expected, integration_tolerance = 1e-4)
})

test_that("MCC and CICs agree on two-arm area differences and ratios", {
  data <- rbind(
    transform(censored_data, arm = 0L),
    transform(competing_data, idx = idx + nrow(censored_data), arm = 1L)
  )
  mcc <- MCC::CompareAUCs(as_mcc_first_event(data), tau = 4, cens_after_last = FALSE)

  # CompareCICs runs resampling as part of its public comparison API.
  withr::local_seed(47)
  cic <- CICs::CompareCICs(
    time = data$time, status = data$status, arm = data$arm,
    sum_stat = "AUC", param = 4, reps = 10
  )

  expect_equal(mcc@MargAreas$arm, cic@marg_stats$arm)
  expect_equal(mcc@MargAreas$area, cic@marg_stats$est, tolerance = 1e-12)
  expect_equal(mcc@CIs$contrast, cic@cis$contrast)
  expect_equal(mcc@CIs$observed, cic@cis$est, tolerance = 1e-12)
})

test_that("continued follow-up after a first event can change the area", {
  # Keeping the first patient at risk makes the jump at time 3 equal to 1/3.
  later_censoring <- transform(censored_data[c(1, 3), ], time = 4, status = 0L)
  data <- rbind(censored_data, later_censoring)
  mcc <- MCC::SingleArmAUC(data, tau = 4, cens_after_last = FALSE)
  cic <- CICs::FindStat(censored_data$time, censored_data$status, sum_stat = "AUC", param = 4)

  expect_equal(mcc@MargAreas$area, 3 / 4 + 1 / 3, tolerance = 1e-12)
  expect_equal(cic, 9 / 8, tolerance = 1e-12)
  expect_lt(mcc@MargAreas$area, cic)
})
