# Differentiate observation masses rather than reimplementing the IF formulas.
.mass_pseudo <- function(data, tau, type, weights = rep(1, nrow(data))) {
  ids <- sort(unique(data$idx))
  grid <- sort(unique(data$time[data$time <= tau]))
  functional <- function(mass) {
    survival <- 1
    value <- 0
    for (t in grid) {
      at_risk <- vapply(ids, function(id) max(data$time[data$idx == id]) >= t, logical(1))
      risk <- sum(mass * at_risk)
      event <- sum(weights * (data$status == 1 & data$time == t) * mass[match(data$idx, ids)])
      death <- sum((data$status == 2 & data$time == t) * mass[match(data$idx, ids)])
      time_weight <- if (type == "AUC") tau - t else 1
      value <- value + survival * event / risk * time_weight
      survival <- survival * (1 - death / risk)
    }
    value
  }
  n <- length(ids)
  mass <- rep(1 / n, n)
  parameter <- functional(mass)
  eps <- 1e-6
  psi <- vapply(seq_len(n), function(i) {
    direction <- as.numeric(seq_len(n) == i) - mass
    (functional(mass + eps * direction) - functional(mass - eps * direction)) / (2 * eps)
  }, numeric(1))
  list(parameter = parameter, psi = psi, pseudo = parameter + psi)
}

test_that("the terminal-jump counterexample uses exact empirical derivatives", {
  data <- data.frame(idx = c(1, 2, 2, 3), time = c(1, 2, 4, 4), status = c(2, 1, 0, 0))
  for (type in c("MCF", "AUC")) {
    expected <- if (type == "MCF") c(0, 1, 0) else c(0, 2, 0)
    expect_equal(GenPseudo(data, tau = 4, type = type)$pseudo, expected, tolerance = 1e-12)
  }
})

test_that("empirical derivatives match mass perturbations with ties and weights", {
  data <- data.frame(
    idx = c(1, 1, 2, 2, 3, 3, 4, 4, 5, 6),
    time = c(1, 1, 1, 1, 1, 2, 2, 4, 4, 4),
    status = c(1, 2, 1, 2, 1, 0, 1, 0, 0, 0)
  )
  for (weights in list(rep(1, nrow(data)), seq_len(nrow(data)) / 3)) {
    for (tau in c(0.5, 1, 1.5, 2, 3.5, 4)) {
      for (type in c("MCF", "AUC")) {
        reference <- .mass_pseudo(data, tau, type, weights)
        observed <- GenPseudo(data, tau = tau, type = type, jump_weights = weights)
        expect_equal(observed$psi, reference$psi, tolerance = 2e-8)
        expect_equal(observed$pseudo, reference$pseudo, tolerance = 2e-8)
        expect_equal(mean(observed$psi), 0, tolerance = 1e-12)
      }
    }
  }
  for (type in c("MCF", "AUC")) {
    reference <- .mass_pseudo(data, 3.5, type)
    subject <- data.frame(idx = 1:6, x = c(0, 1, 0, 1, 0, 1))
    fit <- PseudoReg(~ x, data, tau = 3.5, type = type, covariates = subject)
    expected <- lm(reference$pseudo ~ subject$x)
    expect_equal(unname(coef(fit)), unname(coef(expected)), tolerance = 2e-8)
  }
})

test_that("weighted AUMCF pseudo-values and regression scale with event weights", {
  data <- data.frame(idx = c(1, 1, 2, 3), time = c(1, 4, 4, 4), status = c(1, 0, 0, 0))
  expect_equal(GenPseudo(data, tau = 4, type = "AUC", jump_weights = 2)$pseudo, c(6, 0, 0), tolerance = 1e-12)
  for (type in c("MCF", "AUC")) {
    original <- PseudoReg(~ 1, data, tau = 4, type = type)
    weighted <- PseudoReg(~ 1, data, tau = 4, type = type, jump_weights = 2)
    expect_equal(weighted$pseudo$pseudo, 2 * original$pseudo$pseudo, tolerance = 1e-12)
    expect_equal(coef(weighted), 2 * coef(original), tolerance = 1e-12)
    expect_equal(vcov(weighted), 4 * vcov(original), tolerance = 1e-12)
  }
})

test_that("pointwise MCF variance can decrease to zero", {
  data <- data.frame(idx = rep(1:3, each = 2), time = c(1, 4, 2, 4, 3, 4), status = rep(c(1, 0), 3))
  mcf <- CalcMCF(data$idx, data$status, data$time)
  expect_equal(mcf$var_mcf, c(2/9, 2/9, 0, 0), tolerance = 1e-12)
  expect_equal(mcf$se_mcf^2, mcf$var_mcf / 3, tolerance = 1e-12)
})

test_that("MCF variance matches exact mass derivatives at tied death times", {
  data <- data.frame(idx = c(1, 1, 2, 2, 3, 3, 4),
                     time = c(1, 1, 1, 1, 2, 4, 4),
                     status = c(1, 2, 1, 2, 1, 0, 0))
  weights <- c(2, 1, 3, 1, 4, 1, 1)
  mcf <- CalcMCF(data$idx, data$status, data$time, jump_weights = weights)
  expected <- vapply(mcf$time, function(t) {
    mean(.mass_pseudo(data, t, "MCF", weights)$psi^2)
  }, numeric(1))
  expect_equal(mcf$var_mcf, expected, tolerance = 2e-8)
})

test_that("first derivatives stay finite when the final death exhausts the risk set", {
  data <- data.frame(idx = c(1, 1, 2, 2, 3),
                     time = c(1, 2, 1, 2, 2), status = c(1, 2, 1, 2, 2))
  for (type in c("MCF", "AUC")) {
    observed <- GenPseudo(data, tau = 3, type = type)
    expect_true(all(is.finite(observed$psi)))
    expect_equal(observed$pseudo, .mass_pseudo(data, 3, type)$pseudo, tolerance = 2e-8)
  }
})

test_that("direct first derivatives are invariant to within-subject row order", {
  data <- data.frame(idx = rep(1:3, each = 2), time = c(1, 4, 2, 4, 3, 4), status = rep(c(1, 0), 3))
  weights <- seq_len(nrow(data))
  order <- rev(seq_len(nrow(data)))
  for (type in c("MCF", "AUC")) {
    original <- InfluenceFunction(data, tau = 3.5, type = type, jump_weights = weights)
    reversed <- InfluenceFunction(data[order, ], tau = 3.5, type = type, jump_weights = weights[order])
    expect_equal(reversed, original, tolerance = 1e-12)
  }
})
