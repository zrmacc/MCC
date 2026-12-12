test_that("grouped tabulation and scalar influences preserve tied weighted histories", {
  data <- data.frame(
    idx = c(42, 42, 11, 11, 11, 27, 27, 27, 58, 58, 61, 73),
    time = c(1, 1, 0, 1, 2, 1, 1, 4, 2, 4, 2, 1),
    status = c(1, 2, 1, 1, 0, 1, 1, 2, 1, 2, 0, 1),
    weight = c(3, 1, 2, 1, 1, 3, 2, 1, 4, 1, 1, 2)
  )
  data <- data[c(6, 4, 12, 1, 9, 3, 7, 5, 2, 8, 11, 10), ]
  fit <- with(data, CalcMCF(idx, status, time, jump_weights = weight))
  expect_equal(fit$time, c(0, 1, 2, 4))
  expect_equal(fit$nar, c(6, 6, 5, 3))
  expect_equal(fit$events, c(1, 5, 1, 0))
  expect_equal(fit$censor, c(0, 0, 2, 0))
  expect_equal(fit$death, c(0, 1, 0, 2))
  expect_equal(fit$weighted_event_rate, c(2 / 6, 11 / 6, 4 / 5, 0))
  expect_equal(fit$mcf, cumsum(c(2 / 6, 11 / 6, (5 / 6) * (4 / 5), 0)))

  for (i in seq_along(fit$time)) {
    tau <- fit$time[i]
    for (type in c("MCF", "AUC")) {
      combined <- InfluenceFunction(data, tau, type, jump_weights = data$weight)
      separate <- InfluenceFunction(data, tau, type, mcf = fit, jump_weights = data$weight)
      expect_equal(combined, separate, tolerance = 1e-12)
      expect_equal(combined$idx, sort(unique(data$idx)))
      expect_equal(sum(combined$psi), 0, tolerance = 1e-12)
      if (type == "MCF") expect_equal(mean(combined$psi^2), fit$var_mcf[i])
    }
  }
  expect_equal(InfluenceFunction(data, -1, "MCF", jump_weights = data$weight)$psi, rep(0, 6))
  expect_equal(InfluenceFunction(data, 8, "MCF", jump_weights = data$weight),
               InfluenceFunction(data, 4, "MCF", jump_weights = data$weight))
})

test_that("estimate-only stratified resampling reproduces full-fit draws", {
  subjects <- data.frame(idx = 1:12, arm = rep(0:1, c(5, 7)), strata = rep(1:2, 6))
  events <- transform(subjects, time = rep(c(1, 2, 3), 4), status = 1L)
  data <- rbind(events, transform(subjects, time = 4, status = rep(c(0L, 2L), 6)))
  data <- FormatData(data, strata = data$strata, jump_weights = rep(c(0.5, 2), 12))
  arms <- split(data, data$arm)
  reps <- 6L
  expected_boot <- withr::with_seed(12, replicate(reps, {
    draw <- do.call(rbind, lapply(arms, MCC:::StratGroupBoot))
    MCC:::CalcStratAUC(draw, tau = 3)$observed
  }))
  expected_perm <- withr::with_seed(13, replicate(reps, {
    MCC:::CalcStratAUC(MCC:::PermData(data), tau = 3)$observed
  }))
  observed_boot <- withr::with_seed(12, MCC:::BootSimStrat(data, tau = 3, reps = reps))
  observed_perm <- withr::with_seed(13, MCC:::PermSimStrat(data, tau = 3, reps = reps))
  expect_equal(unname(as.matrix(observed_boot)), t(expected_boot))
  expect_equal(unname(as.matrix(observed_perm)), t(expected_perm))

  single_arm <- data[data$arm == 0, ]
  expected_area <- withr::with_seed(14, replicate(reps, {
    draw <- MCC:::StratGroupBoot(single_arm)
    MCC:::CalcStratAUC(draw, tau = 3)$observed
  }))
  observed_area <- withr::with_seed(14, MCC:::BootSimStrat(single_arm, tau = 3, reps = reps))
  expect_equal(observed_area$area, expected_area)
})

test_that("estimate-only adjusted contrasts retain the area influence adjustment", {
  subjects <- data.frame(idx = 1:12, arm = rep(0:1, each = 6),
                         x = c(1, 0, 4, 2, 3, 5, 3, 8, 1, 2, 4, 0))
  events <- transform(subjects, time = c(1, 1, 2, 3, 3, 4, 1, 2, 2, 2, 2, 4), status = 1L)
  data <- rbind(events, transform(subjects, time = 5, status = 0L))
  uni <- FormatData(data, covars = subjects[c("idx", "x")])
  full <- CalcAugAUC(uni, tau = 4)
  expect_equal(MCC:::.CalcAugAUC(uni, tau = 4, alpha = 0.05, estimates_only = TRUE),
               full$observed)

  process_1 <- transform(events, event_type = 1L)
  process_2 <- transform(events[events$idx %% 3 != 0, ], event_type = 2L, time = time / 2)
  terminals <- transform(subjects, time = 5, status = 0L, event_type = NA_integer_)
  multi <- MCC:::FormatMvData(rbind(process_1, process_2, terminals), covars = subjects[c("idx", "x")])
  for (covars in list(NULL, "x")) {
    stats <- MCC:::CalcMvAugAUC(multi$data, multi$event_types, tau = 4, covar_cols = covars)
    only <- MCC:::CalcMvAugAUC(multi$data, multi$event_types, tau = 4, covar_cols = covars,
                               estimates_only = TRUE)
    expect_equal(only, stats$contrasts$observed)
  }
})
