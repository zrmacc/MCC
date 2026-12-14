test_that("simulation inputs and terminal records are checked", {
  expect_error(GenData(n_event_types = 1.5), "integer")
  expect_error(GenData(censoring_rate = -1), "nonnegative")
  d <- data.frame(idx = c(1, 1, 2, 2), status = c(1, 2, 1, 0), time = c(1, 1, 0, 3))
  expect_equal(FormatData(d, arm_name = NULL)$status, d$status)
  d$status[1] <- 2
  expect_error(FormatData(d, arm_name = NULL), "multiple")
})
