methods_all <- list(SMOTER = SMOTER, SMOGN = SMOGN, GNOR = GNOR,
                    GSMOTER = GSMOTER, ROUS = ROUS, RAHyRL = RAHyRL,
                    WERCS = function(...) WERCS(..., thresh_rel = 0.5))

make_data <- function(seed) {
  set.seed(seed)
  x <- matrix(rnorm(400), 200)
  list(x = x, y = x[, 1]^2 + rnorm(200))
}

test_that("generators create the requested number of samples", {
  set.seed(1)
  rare <- matrix(rnorm(60), 20)
  notRare <- matrix(rnorm(300, 3), 100)
  for (perc in c(1.5, 2, 3.3)) {
    n_syn <- round((perc - 1) * 20)
    expect_equal(nrow(generator_GNOR(rare, perc)), n_syn)
    expect_equal(nrow(generator_SMOGN(rare, perc, k = 5)), n_syn)
    expect_equal(nrow(generator_SMOTER(rare, perc, k = 5)), n_syn)
    expect_equal(nrow(generator_GSMOTER(rare, notRare, perc, 5, "combined",
                                        0.5, 0.5)), n_syn)
  }
})

test_that("a single rare sample works", {
  set.seed(1)
  x <- matrix(rnorm(200), 100)
  y <- c(seq(-1, 1, length = 99), 11)
  for (nm in names(methods_all)) {
    r <- suppressWarnings(methods_all[[nm]](x, y))
    expect_equal(sum(r$groups_new == "upperRare"), 1, info = nm)
    expect_equal(sum(r$groups_new == "upperSyn"), 49, info = nm)
    expect_false(anyNA(r$x_new), info = nm)
    expect_false(anyNA(r$y_new), info = nm)
  }
  for (a in c("minority", "majority")) {
    expect_false(anyNA(GSMOTER(x, y, alpha_sel = a)$x_new))
  }
})

test_that("RAHyRL finishes when all rare samples are bad", {
  rare <- matrix(rnorm(60), 20)
  notRare <- matrix(rnorm(300, 3), 100)
  expect_warning(
    s <- generator_RAHyRL(rare, notRare, 2, 5, 50, rep("noise", 20), rep("notNoise", 100),
           "upperRare", "notRare", rep(1, 20)),
    "replicated"
  )
  expect_equal(nrow(s), 20)
  d <- make_data(16)
  expect_warning(RAHyRL(d$x, d$y), "replicated")
})

test_that("RAHyRL neighbor probabilities use relevance of the neighbor", {
  ### sample 1 is noise, so rows of data_notNoise are shifted by one
  rare <- rbind(c(0, 0, 10), c(1, 0, 20), c(0, 2, 30))
  notRare <- cbind(100 + 1:10, 0, 0)
  set.seed(1)
  s <- generator_RAHyRL(rare, notRare, 51, 2, 50, c("noise", "notNoise", "notNoise"),
         rep("notNoise", 10), "upperRare", "notRare", c(1, 0, 1))
  ### sample 2 has zero relevance, so sample 1 should go towards sample 3
  expect_gt(sum(s[, 1] == 0 & s[, 2] > 0), 30)
  expect_equal(sum(s[, 1] > 0 & s[, 2] == 0), 0)
})

test_that("GSMOTER uses the nearest not rare neighbor", {
  ### with full deformation, samples lie on the line to the selected neighbor
  rare <- rbind(c(0, 0, 0), c(0.1, 0, 0))
  notRare <- rbind(c(1, 0, 0), c(0, 2, 0), c(0, 3, 0))
  set.seed(1)
  s <- generator_GSMOTER(rare, notRare, 11, 1, "majority", 1, 1)
  expect_equal(max(abs(s[, 2])), 0)
})

test_that("no sample is lost and phi_original matches y_original", {
  d <- make_data(1)
  x <- d$x[-1, ]
  y <- d$y[-1]
  phi <- relevance_PCHIP(y)$rel
  phi[y == median(y)] <- 1
  for (nm in names(methods_all)) {
    r <- suppressWarnings(methods_all[[nm]](x, y, phi = phi))
    expect_length(r$y_original, length(y))
    expect_equal(unname(r$phi_original),
                 phi[match(unname(r$y_original), y)], info = nm)
  }
  r <- analyzeImbalance(x, y, phi = phi)
  expect_length(r$y_original, length(y))
  expect_equal(r$phi, phi)
  expect_equal(r$phi_original, phi[match(unname(r$y_original), y)])
})

test_that("relevance settings are passed by all methods", {
  d <- make_data(1)
  for (nm in names(methods_all)) {
    r <- suppressWarnings(methods_all[[nm]](d$x, d$y, coef = 1))
    expect_equal(r$rel_model$pars$coef, 1, info = nm)
  }
})

test_that("SMOGN safe distance is half of the median feature distance", {
  ### nearly equal distances: neighbors are closer than the median but never
  ### closer than half of it, so only noise is added
  rare <- cbind(diag(c(1, 1.1, 1.2, 1.3)), 0)
  set.seed(1)
  s <- generator_SMOGN(rare, 6, k = 3)
  d <- apply(s[, 1:4], 1, function(m) min(sqrt(colSums((t(rare[, 1:4]) - m)^2))))
  expect_lt(max(d), 0.1)
})

test_that("WERCS samples with relevance weights in the whole data", {
  n <- 20000
  v <- c(0, 0.2, 0.6, 1)
  phi <- rep(v, n / 4)
  y <- seq_len(n) ### identifies the sample
  set.seed(1)
  m <- WERCS(y, y, phi = phi)
  expect_length(m$y_syn, n / 2)
  share <- as.vector(table(factor(phi[m$y_syn], v))) / (n / 2)
  expect_equal(share, v / sum(v), tolerance = 0.03)
  kept <- m$y_new[seq_len(length(m$y_new) - n / 2)]
  p_kept <- as.vector(table(factor(phi[kept], v))) / (n / 4)
  expect_equal(p_kept, exp(-2 * (1 - v) / sum(1 - v)), tolerance = 0.03)
  expect_equal(m$x_new, m$y_new)
  expect_warning(m <- WERCS(y, y, phi = 0 * phi), "not changed")
  expect_equal(sort(unname(m$y_new)), y)
})

test_that("WERCS with a threshold replicates with relevance weights", {
  set.seed(1)
  s <- generator_WERCS(cbind(1:2, 1:2), 5001, c(0.6, 0.9))
  expect_equal(mean(s[, 1] == 2), 0.6, tolerance = 0.03)
})
