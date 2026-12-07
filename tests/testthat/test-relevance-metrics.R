test_that("density relevance does not depend on the unit of y", {
  set.seed(1)
  y <- rexp(200)
  r <- relevance_density(y, h = 0.2)$rel
  expect_equal(relevance_density(y * 100, h = 20)$rel, r, tolerance = 1e-6)
  expect_true(any(r > 0.5) && any(r < 0.5))
  expect_equal(relevance_density(y, y_new = y[1:3], h = 0.2)$rel, r[1:3],
               tolerance = 1e-6)
})

test_that("sigmoid relevance is near zero at the median", {
  y <- c(1:100, 200)
  expect_lt(relevance_sigmoid(y)$rel[y == median(y)], 0.01)
})

test_that("PCHIP is continuous at the control points", {
  y <- c(seq(0, 1, length = 100), 5)
  S <- relevance_PCHIP(y)$rel_model$pars$S_points
  expect_equal(relevance_PCHIP(y, y_new = S[[1]] - 0.01)$rel, 0)
  expect_equal(relevance_PCHIP(y, y_new = S[[3]] + 0.01)$rel, 1)
})

test_that("PCHIP interpolates control points with nonzero derivatives", {
  r <- relevance_PCHIP(0:10, y_new = c(0, 5, 10), S_points = c(0, 5, 10),
                       S_phi = c(1, 0, 1), S_der = c(-0.1, 0, 0.1))$rel
  expect_equal(r, c(1, 0, 1))
})

test_that("utility based metrics are symmetric", {
  set.seed(3)
  y_train <- c(rnorm(200), 6, 7, -6, -7)
  truth <- c(5, 6, -5, -6, 0.3)
  pred <- c(3, 7, -2, -7, 0.1)
  for (f in list(MU, NMU, precisionReg, recallReg, Fbeta)) {
    expect_equal(f(truth, pred, y_train = y_train),
                 f(-truth, -pred, y_train = -y_train))
  }
})

test_that("WMAPE is positive for negative truth", {
  expect_equal(WMAPE(c(-10, -20), c(-5, -10)), 0.5)
})

test_that("lm boosting weights do not change when y is shifted", {
  set.seed(1)
  x <- matrix(rnorm(200), 100)
  y <- x[, 1] + rnorm(100)
  expect_equal(boosted_weights_regression(x, y),
               boosted_weights_regression(x, y + 100))
})

test_that("sigmoid adj_points are in the original scale of y", {
  y <- 101:200
  r <- relevance_sigmoid(y, y_new = c(110, 190), adj_points = c(110, 190))
  expect_equal(r$rel, c(0.5, 0.5))
  m <- relevance_sigmoid(y)
  expect_equal(relevance_sigmoid(y, adj_points = m$rel_model$pars$adj_points)$rel,
               m$rel)
})
