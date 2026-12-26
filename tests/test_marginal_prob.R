# From the repository root: Rscript tests/test_marginal_prob.R
library(testthat)
source("R/marginal_prob.R")

# marginal_prob(): the logistic probability averaged over a normal random
# intercept.

test_that("known values hold", {
  eta <- c(-3, -1, 0, 0.5, 2)
  expect_equal(marginal_prob(eta, sd = 0), plogis(eta))
  expect_equal(marginal_prob(0, sd = 3), 0.5)
  expect_equal(marginal_prob(-eta, sd = 1.7), 1 - marginal_prob(eta, sd = 1.7))
})

test_that("averaging pulls the probability toward one half", {
  eta <- c(-2, -0.5, 0.5, 2)
  m1 <- marginal_prob(eta, sd = 1)
  m3 <- marginal_prob(eta, sd = 3)
  expect_true(all(abs(m1 - 0.5) < abs(plogis(eta) - 0.5)))
  expect_true(all(abs(m3 - 0.5) < abs(m1 - 0.5)))
})

test_that("the integral agrees with a direct Monte Carlo average", {
  set.seed(7)
  z <- rnorm(4e5)
  for (case in list(c(1, 1), c(2, 2.5), c(-0.7, 4))) {
    mc <- mean(plogis(case[1] + case[2] * z))
    expect_equal(marginal_prob(case[1], case[2]), mc, tolerance = 2e-3)
  }
})

test_that("the integral is close to the usual closed-form approximation", {
  # plogis(eta / sqrt(1 + c^2 sd^2)) with c = 16 sqrt(3) / (15 pi) is an
  # approximation, so the check is loose: within 0.015 on the probability
  # scale. The Monte Carlo test above is the exact check.
  c2 <- (16 * sqrt(3) / (15 * pi))^2
  eta <- seq(-3, 3, by = 0.5)
  approx <- plogis(eta / sqrt(1 + c2 * 2^2))
  expect_lt(max(abs(marginal_prob(eta, sd = 2) - approx)), 0.015)
})

test_that("inputs are checked and vectors are handled", {
  expect_length(marginal_prob(numeric(0), 1), 0)
  expect_equal(marginal_prob(c(1, NA), 1)[2], NA_real_)
  expect_equal(marginal_prob(c(1, 1), c(0, 2)), c(plogis(1), marginal_prob(1, 2)))
  expect_error(marginal_prob(1, -1))
  expect_error(marginal_prob(1:3, c(1, 2)))
})
