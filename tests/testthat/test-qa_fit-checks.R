# Tests for the weighting, tie, support, level and rank checks in qa_fit().

make_check_data <- function(seed = 7, n = 6000) {
  set.seed(seed)
  X <- rnorm(n)
  y <- exp(1 + 0.8 * X + rnorm(n, sd = 1))
  list(donor  = data.frame(y = y[1:(n / 2)], X = X[1:(n / 2)]),
       target = data.frame(X = X[(n / 2 + 1):n]))
}

test_that("results do not depend on the scale of the weights", {
  d <- make_check_data()
  w <- runif(nrow(d$donor), 0.5, 3)
  a <- qa_fit(d$donor, d$target, "y", "X", donor_weights = w)
  b <- qa_fit(d$donor, d$target, "y", "X", donor_weights = 1000 * w)
  expect_equal(a$eta_target, b$eta_target, tolerance = 1e-12)
  expect_equal(a$y_adjusted, b$y_adjusted, tolerance = 1e-12)
  expect_equal(unname(a$Q_y_d), unname(b$Q_y_d), tolerance = 1e-12)
})

test_that("equal weights reproduce the unweighted fit", {
  d <- make_check_data()
  a <- qa_fit(d$donor, d$target, "y", "X")
  b <- qa_fit(d$donor, d$target, "y", "X", donor_weights = rep(5, nrow(d$donor)))
  expect_equal(a$y_adjusted, b$y_adjusted, tolerance = 1e-12)
})

test_that("tied predictions share the position at the top of their tie", {
  set.seed(11)
  n <- 4000
  g <- sample(1:8, n, replace = TRUE)
  y <- exp(0.3 * g + rnorm(n))
  donor  <- data.frame(y = y[1:(n / 2)], g = factor(g[1:(n / 2)]))
  target <- data.frame(g = factor(g[(n / 2 + 1):n]))
  w <- runif(n / 2, 0.5, 2)
  fit <- qa_fit(donor, target, "y", "g", donor_weights = w)

  # One position per distinct prediction.
  expect_equal(length(unique(fit$p_target)), length(unique(round(fit$y_hat_target, 10))))

  # The position is the weighted share of donor predictions at or below.
  y_hat_d <- log(donor$y) - fit$donor_resid
  for (k in c(1, 10, 100)) {
    v <- fit$y_hat_target[k]
    expect_equal(fit$p_target[k], sum(w[y_hat_d <= v + 1e-12]) / sum(w), tolerance = 1e-10)
  }
  expect_equal(fit$rank_reversals, 0)
})

test_that("a declared but empty donor level is caught", {
  d <- make_check_data()
  d$donor$region  <- factor(sample(c("A", "B"), nrow(d$donor), replace = TRUE),
                            levels = c("A", "B", "C"))  # "C" declared, never observed
  d$target$region <- factor(sample(c("A", "B", "C"), nrow(d$target), replace = TRUE))
  expect_error(qa_fit(d$donor, d$target, "y", c("X", "region")), "not present in donor_data")
})

test_that("positions beyond the grid are recorded without a warning", {
  d <- make_check_data()
  # The donor is its own target, so every prediction is within the donor range.
  expect_no_warning(fit <- qa_fit(d$donor, d$donor, "y", "X", n_grid = 200))
  expect_equal(fit$share_outside_range, 0)
  expect_gt(fit$share_outside_grid, 0)
  expect_lt(fit$share_outside_grid, 0.03)
})

test_that("predictions outside the donor range warn and are recorded", {
  d <- make_check_data()
  target <- d$target
  target$X[1:3] <- c(-10, 10, 12)
  expect_warning(fit <- qa_fit(d$donor, target, "y", "X"), "common support")
  expect_equal(fit$share_outside_range, 3 / nrow(target))
})

test_that("rank reversals in a smooth case are rare and tiny", {
  # The smoothed gap can dip locally, so a few adjacent pairs may swap even
  # when the population map is increasing. They should be rare.
  d <- make_check_data()
  fit <- qa_fit(d$donor, d$target, "y", "X")
  expect_lt(fit$rank_reversals / nrow(d$target), 0.005)
  expect_gt(fit$rank_spearman, 0.999)
})
