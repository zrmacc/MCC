test_that("two-sided Monte Carlo tails include all ties", {
  expect_equal(CalcP(rep(0, 99), 0), 1)
  expect_equal(CalcP(rep(0, 99), 1), 1 / 100)
  expect_equal(CalcP(c(-2, -1, 0, 1, 2), 2), 3 / 6)
  expect_true(is.na(CalcP(c(0, NA), 1)))
})

test_that("bootstrap ratio tests center on the log scale", {
  expect_equal(.ResamplingP(c(0.8, 1, 3.9), 2, ratio = TRUE, bootstrap = TRUE), 3 / 4)
  expect_true(is.na(.ResamplingP(c(0, 1, 2), 2, ratio = TRUE, bootstrap = TRUE)))
})

test_that("permutation and bootstrap agree at the exact degenerate null", {
  d <- data.frame(idx = rep(1:6, each = 2), arm = rep(0:1, each = 6),
                  time = rep(c(1, 2), 6), status = rep(c(1, 0), 6))
  withr::local_seed(6519)
  fit <- CompareAUCs(d, tau = 2, boot = TRUE, perm = TRUE, reps = 19L)
  expect_equal(fit@Pvals$p, rep(1, 6))
  expect_equal(fit@CIs$lower, fit@CIs$observed)
  expect_equal(fit@CIs$upper, fit@CIs$observed)
  untyped <- CompareMvAUCs(d, tau = 2, reps = 9L)
  expect_equal(untyped@Pvals$p, c(1, 1))
})

test_that("unbalanced allocation uses the absolute permutation tail", {
  event <- c(1, 1, 0, 0, 0)
  # The two target events contribute one time unit to their subjects' AUCs.
  d <- rbind(
    data.frame(idx = 1:5, arm = c(1, rep(0, 4)), time = 2, status = 0L),
    data.frame(idx = 1:2, arm = c(1, 0), time = 1, status = 1L)
  )
  exact <- vapply(seq_along(event), function(i) event[i] - mean(event[-i]), numeric(1L))
  expect_equal(CalcP(exact[-1L], exact[1L]), 0.4)

  withr::local_seed(1)
  fit <- CompareAUCs(d, tau = 2, perm = TRUE, boot = TRUE, reps = 49L)
  draws <- fit@Reps$perm_sim$perm_diff
  p <- fit@Pvals$p[fit@Pvals$method == "permutation" & fit@Pvals$contrast == "A1-A0"]
  expect_equal(p, (1 + sum(abs(draws) >= abs(exact[1L]))) / 50)
  expect_gt(p, 0.15)

  boot <- fit@Reps$boot_sim$boot_diff
  boot_p <- fit@Pvals$p[fit@Pvals$method == "bootstrap" & fit@Pvals$contrast == "A1-A0"]
  expect_equal(boot_p, (1 + sum(abs(boot - exact[1L]) >= abs(exact[1L]))) / 50)
})

test_that("permutations preserve subject histories and within-stratum arm counts", {
  subjects <- data.frame(idx = 1:8, arm = rep(0:1, each = 4), strata = rep(c("a", "b"), 4))
  d <- subjects[rep(seq_len(nrow(subjects)), each = 2L), ]
  withr::local_seed(654)
  perm <- MCC:::PermData(d)
  expect_equal(perm$idx, d$idx)
  expect_true(all(lengths(lapply(split(perm$arm, perm$idx), unique)) == 1L))
  expect_equal(with(unique(perm), table(strata, arm)), with(subjects, table(strata, arm)))
})

test_that("undefined ratios leave difference inference available", {
  d <- data.frame(idx = 1:6, arm = rep(0:1, each = 3), time = 2, status = 0L)
  d <- rbind(d, data.frame(idx = 4:6, arm = 1L, time = 1, status = 1L))
  withr::local_seed(47)
  fit <- CompareAUCs(d, tau = 2, boot = TRUE, perm = TRUE, reps = 15L)
  expect_true(all(is.na(fit@Pvals$p[fit@Pvals$contrast == "A1/A0"])))
  expect_true(all(is.na(fit@CIs$lower[fit@CIs$contrast == "A1/A0"])))
  expect_true(all(is.finite(fit@Pvals$p[fit@Pvals$contrast == "A1-A0"])))
})

test_that("undefined multivariate bootstrap draws preserve available contrasts", {
  d <- data.frame(idx = rep(1:6, each = 2), arm = rep(0:1, each = 6),
                  time = rep(c(1, 3), 6), status = rep(c(1, 0), 6),
                  event_type = rep(c(2, 1, 1, 2, 1, 1), each = 2))
  extra <- d[d$event_type == 2, ]
  extra$event_type <- 1L
  d <- rbind(d, extra)
  withr::local_seed(1)
  expect_warning(fit <- CompareMvAUCs(d, tau = 2, reps = 12L), "undefined for event types 2")
  draws <- fit@Reps$boot_sim
  expect_true(all(is.finite(draws$boot_diff_1)))
  expect_true(anyNA(draws$boot_diff_2))
  boot <- fit@Pvals[fit@Pvals$method == "bootstrap", ]
  expect_equal(boot$p, c(1, NA_real_))
  expect_equal(fit@Pvals$p[fit@Pvals$method == "asymptotic"], c(1, 1))
})
