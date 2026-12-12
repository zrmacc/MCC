test_that("Expect no change in the case of correctly formatted data.", {
  
  # Correctly formatted data.
  data <- data.frame(
    idx = c(1, 1),
    arm = c(1, 1),
    status = c(1, 0),
    time = c(1, 2),
    strata = c(1, 1),
    jump_weights = c(1, 1)
  )
  
  out <- MCC::FormatData(
    data,
    covars = NULL,
    strata = data$strata,
    cens_after_last = TRUE
  )
  
  expect_equal(data, out)
  
})


# -----------------------------------------------------------------------------


test_that("Check addition of censoring time when missing.", {
  
  # Data without censoring time.
  data <- data.frame(
    idx = c(1, 1),
    arm = c(1, 1),
    status = c(1, 1),
    time = c(1, 2),
    strata = c(1, 1),
    jump_weights = c(1, 1)
  )
  
  # Censor after last set to FALSE.
  expect_error(
    MCC::FormatData(
      data,
      covars = NULL,
      strata = data$strata,
      cens_after_last = FALSE
    ),
    "requires a terminal row"
  )
  
  # Censor after last set to TRUE.
  observed <- MCC::FormatData(
      data,
      covars = NULL,
      strata = data$strata,
      cens_after_last = TRUE
  )
  expected <- rbind(data, data[2, ])
  expected$status[3] <- 0
  expect_equal(observed, expected, ignore_attr = TRUE)
})


# -----------------------------------------------------------------------------

test_that("Multiple censoring times triggers an error.", {
  
  data <- data.frame(
    idx = c(1, 1),
    time = c(1, 2),
    status = c(0, 0),
    arm = c(1, 1)
  )
  
  expect_error({
    MCC::FormatData(
      data,
      covars = NULL,
      strata = NULL,
      cens_after_last = TRUE
    )
  })
  
})

# -----------------------------------------------------------------------------

test_that("Character index converted to integer.", {
  
  data <- data.frame(
    idx = c("a", "b"),
    arm = c(1, 1),
    status = c(0, 0),
    time = c(1, 2),
    strata = c(1, 1),
    jump_weights = c(1, 1)
  )
  
  out <- MCC::FormatData(
    data,
    covars = NULL,
    cens_after_last = TRUE
  )
  
  data$idx <- c(1, 2)
  expect_equal(data, out)
  
})



test_that("strata and covariates stay aligned when long-format rows are shuffled", {
  baseline <- data.frame(patient = letters[1:8], arm = rep(0:1, each = 4),
                         strata = rep(c("a", "a", "b", "b"), 2),
                         x = c(1, 4, 3, 2, 8, 6, 7, 5))
  d <- rbind(transform(baseline, time = rep(1:4, 2), status = 1L),
             transform(baseline, time = 5, status = 0L))
  shuffled <- d[c(16, 1, 10, 3, 5, 6, 7, 8, 9, 11, 12, 2, 4, 13, 14, 15), ]
  fit <- CompareAUCs(d, idx_name = "patient", strata = d$strata, tau = 4)
  reordered <- CompareAUCs(shuffled, idx_name = "patient", strata = shuffled$strata, tau = 4)
  expect_equal(reordered@MargAreas, fit@MargAreas)
  expect_equal(reordered@CIs, fit@CIs)

  keyed <- baseline[8:1, c("patient", "x")]
  fit <- CompareAUCs(d, idx_name = "patient", covars = d["x"], tau = 4)
  expect_equal(CompareAUCs(shuffled, idx_name = "patient", covars = shuffled["x"], tau = 4)@CIs,
               fit@CIs)
  expect_equal(CompareAUCs(shuffled, idx_name = "patient", covars = keyed, tau = 4)@CIs,
               fit@CIs)

  d$event_type <- shuffled$event_type <- 1L
  fit_mv <- CompareMvAUCs(d, idx_name = "patient", covars = d["x"], tau = 4)
  expect_equal(CompareMvAUCs(shuffled, idx_name = "patient", covars = shuffled["x"], tau = 4)@CIs,
               fit_mv@CIs)
  expect_equal(CompareMvAUCs(shuffled, idx_name = "patient", covars = keyed, tau = 4)@CIs,
               fit_mv@CIs)
  expect_error(CompareAUCs(d, idx_name = "patient", covars = keyed[-1, ], tau = 4),
               "exactly one row per subject")
  expect_error(CompareAUCs(d, idx_name = "patient", strata = seq_len(nrow(d)), tau = 4),
               "constant within subject")
})

test_that("stratified comparisons require both arms in each observed stratum", {
  d <- data.frame(idx = rep(1:4, each = 2), arm = rep(0:1, each = 4),
                  time = rep(c(1, 2), 4), status = rep(c(1, 0), 4))
  expect_error(CompareAUCs(d, strata = d$arm, tau = 2), "stratum must include subjects from both arms")
})

test_that("univariate histories reject events after censoring or death", {
  d <- data.frame(idx = c(1, 1, 2), time = 1:3, status = c(0, 1, 0))
  expect_error(SingleArmAUC(d, tau = 3), "after the observation terminating time")
  expect_error(CalcMCF(d$idx, d$status, d$time), "after the observation terminating time")
  d$status[1L] <- 2
  expect_error(SingleArmAUC(d, tau = 3), "after the observation terminating time")
  d$time[2L] <- 1
  expect_equal(SingleArmAUC(d, tau = 3)@MargAreas$area, 1)
})

test_that("an earlier global death bounds typed follow-up", {
  d <- data.frame(idx = rep(1:4, each = 3), arm = rep(0:1, each = 6),
                  time = rep(c(1, 2, 4), 4), status = rep(c(1, 2, 0), 4),
                  event_type = rep(c(1L, NA_integer_, 1L), 4))
  fit <- CompareMvAUCs(d, tau = 2)
  expect_equal(fit@MCF$time[fit@MCF$death > 0], c(2, 2))
  expect_equal(fit@MCF$surv[fit@MCF$death > 0], c(0, 0))
  expect_false(any(fit@MCF$time == 4))
  d$time[1L] <- 3
  expect_error(CompareMvAUCs(d, tau = 4), "after the observation terminating time for event type 1")
})
