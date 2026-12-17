# norm.constant only rescales the weights. Before 0.3-1 it also rescaled the
# meaning of constraint.tolerance, so norm.constant = 1 could report
# convergence without balancing anything.

.nc_data <- function(n = 300) {
  set.seed(11)
  x1 <- rnorm(n); x2 <- rbinom(n, 1, 0.4)
  list(t = rbinom(n, 1, plogis(-0.5 + 0.6 * x1 + 0.5 * x2)),
       X = cbind(x1 = x1, x2 = x2))
}

test_that("norm.constant does not affect balance", {
  d <- .nc_data()
  for (est in c("ATT", "ATC")) {
    ref <- ebalance(d$t, d$X, estimand = est)
    expect_lt(max(abs(balance_table(ref)$std_diff_post)), 0.01)
    for (nc in c(1, 0.01, 1e5)) {
      fit <- ebalance(d$t, d$X, estimand = est, norm.constant = nc)
      expect_true(fit$converged)
      expect_equal(sum(fit$w), nc, tolerance = 1e-2)
      expect_equal(fit$w / nc, ref$w / ref$norm.constant, tolerance = 1e-10)
      expect_equal(balance_table(fit), balance_table(ref), tolerance = 1e-10)
      # documented relations between the returned fields
      expect_equal(as.numeric(fit$base.weight * exp(fit$co.xdata %*% fit$coefs)),
                   fit$w, tolerance = 1e-10)
      expect_equal(unname(fit$target.margins),
                   nc * c(1, unname(colMeans(d$X[d$t == (est == "ATT"), ]))),
                   tolerance = 1e-10)
    }
  }
})

test_that("starting coefs are read on the scale of norm.constant", {
  d <- .nc_data()
  fit <- ebalance(d$t, d$X, norm.constant = 1, constraint.tolerance = 1e-6)
  again <- ebalance(d$t, d$X, norm.constant = 1, constraint.tolerance = 1e-5,
                    coefs = fit$coefs, max.iterations = 1)
  expect_true(again$converged)
  expect_equal(again$w, fit$w, tolerance = 1e-10)
})

test_that("ebalance.trim keeps balance for any norm.constant", {
  d <- .nc_data()
  ref <- ebalance.trim(ebalance(d$t, d$X), max.weight = 2)
  fit <- ebalance.trim(ebalance(d$t, d$X, norm.constant = 1), max.weight = 2)
  expect_true(fit$trim.feasible)
  expect_equal(fit$w, ref$w / ref$norm.constant, tolerance = 1e-8)
  expect_lt(max(abs(balance_table(fit)$std_diff_post)), 0.01)
  auto <- ebalance.trim(ebalance(d$t, d$X, norm.constant = 1))
  expect_lt(max(abs(balance_table(auto)$std_diff_post)), 0.01)
})
