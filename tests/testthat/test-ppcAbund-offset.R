# ppcAbund() expected values must include the offset. mu.samples is stored
# without it, so (mu, offset) and (mu / 4, offset * 4) describe the same model
# and must give identical fit statistics.
skip_on_cran()

expect_offset_invariant <- function(fit, groups) {
  rescaled <- fit
  rescaled$mu.samples <- fit$mu.samples / 4
  rescaled$offset <- fit$offset * 4
  for (fs in c('freeman-tukey', 'chi-squared')) {
    for (g in groups) {
      set.seed(10)
      a <- suppressMessages(ppcAbund(fit, fit.stat = fs, group = g))
      set.seed(10)
      b <- suppressMessages(ppcAbund(rescaled, fit.stat = fs, group = g))
      expect_equal(a$fit.y, b$fit.y)
      expect_equal(a$fit.y.rep, b$fit.y.rep)
    }
  }
}

set.seed(1)
J <- 30
n.sp <- 3
dist.breaks <- c(0, .025, .05, .075, .1)
offset <- runif(J, .1, 2)
x <- rnorm(J)
covs <- data.frame(x = x)
y.ds <- array(rpois(n.sp * J * 4, 1), dim = c(n.sp, J, 4))
y.nmix <- array(rpois(n.sp * J * 3, 2), dim = c(n.sp, J, 3))

test_that("ppcAbund uses the offset for DS", {
  fit <- DS(~ x, ~ 1, data = list(y = y.ds[1, , ], covs = covs, offset = offset,
            dist.breaks = dist.breaks), inits = list(alpha = log(.05)),
            n.batch = 4, batch.length = 25, transect = 'point', verbose = FALSE)
  expect_offset_invariant(fit, 0:1)
})

test_that("ppcAbund uses the offset for msDS", {
  fit <- msDS(~ x, ~ 1, data = list(y = y.ds, covs = covs, offset = offset,
              dist.breaks = dist.breaks), inits = list(alpha = log(.05)),
              n.batch = 4, batch.length = 25, transect = 'point', verbose = FALSE)
  expect_offset_invariant(fit, 0:1)
})

test_that("ppcAbund uses the offset for NMix", {
  fit <- NMix(~ x, ~ 1, data = list(y = y.nmix[1, , ], abund.covs = covs, offset = offset),
              n.batch = 4, batch.length = 25, verbose = FALSE)
  expect_offset_invariant(fit, 0:2)
})

test_that("ppcAbund uses the offset for msNMix", {
  fit <- msNMix(~ x, ~ 1, data = list(y = y.nmix, abund.covs = covs, offset = offset),
                n.batch = 4, batch.length = 25, verbose = FALSE)
  expect_offset_invariant(fit, 0:2)
})
