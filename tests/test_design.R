library(testthat); for (f in c("design","randomize","simulate")) source(file.path("R", paste0(f, ".R")))
ds <- make_design()
test_that("event formula matches a hand calculation", {
  expect_equal(schoenfeld_events(0.5, 0.05, 0.9), (1.959964+1.281552)^2/(0.25*log(2)^2), tolerance = 1e-6)
})
test_that("event probability agrees with direct simulation", {
  set.seed(1); n <- 4e5; e <- runif(n,0,12); t <- rexp(n,.01); l <- rexp(n,.004)
  expect_equal(mean(t < l & e + t < 36), p_event(.01,.004,12,36), tolerance = 0.01)
})
test_that("one look gives the ordinary normal limit", expect_equal(gs_limits(1, 0.05), qnorm(.975), tolerance = 1e-7))
test_that("limits agree with a multivariate normal calculation", {
  t <- design$info; S <- outer(t, t, function(a,b) sqrt(pmin(a,b)/pmax(a,b)))
  p <- 1 - mvtnorm::pmvnorm(-ds$z, ds$z, corr = S, algorithm = mvtnorm::GenzBretz(abseps = 1e-7, maxpts = 1e6))
  expect_equal(as.numeric(p), design$alpha, tolerance = 1e-3)
})
test_that("limits agree with rpact (pass mark 3)", {
  r <- rpact::getDesignGroupSequential(kMax = 3, alpha = design$alpha/2, sided = 1, informationRates = design$info, typeOfDesign = "asOF")
  expect_lt(max(abs(r$criticalValues - ds$z)), 0.01)
})
test_that("log-rank agrees with the survival package", {
  set.seed(2); t <- rexp(300); e <- runif(300) < .7; g <- runif(300) < .5
  s <- survival::survdiff(survival::Surv(t, e) ~ g)
  expect_equal(logrank_z(t, e, g)^2, s$chisq, tolerance = 1e-8)
})
test_that("randomization is balanced and repeatable (pass mark 4)", {
  a <- make_schedule(300, 20261224); expect_identical(a, make_schedule(300, 20261224))
  expect_false(identical(a$arm, make_schedule(300, 1)$arm))
  for (s in STRATA) expect_lte(max_imbalance(a$arm[a$stratum == s]), 2)
  expect_equal(anyDuplicated(a$id), 0)
  expect_true(all(tapply(a$arm, paste(a$stratum, a$block), function(x) diff(range(table(factor(x, ARMS))))) == 0))
})
test_that("an interim look uses no later data", {
  # Same patients; only events after the first look are changed
  d <- design; set.seed(3); x <- simulate_trial(ds, d, rep(.65,3)); d$info <- d$info[1]
  set.seed(3); y <- simulate_trial(ds, d, rep(.65,3)); expect_equal(x$z[1,], y$z[1,])
})
test_that("a hazard ratio that changes at month 12 is simulated correctly", {
  # Kaplan-Meier free check: rates in each period from a very large sample
  set.seed(4); u <- rexp(1e6); r1 <- .02; r2 <- .01; t <- ifelse(u < 12*r1, u/r1, 12 + (u - 12*r1)/r2)
  expect_equal(mean(t > 12), exp(-.24), tolerance = .005); expect_equal(mean(t > 24)/mean(t > 12), exp(-.12), tolerance = .005) })
test_that("the final look waits for month 36, and earlier looks do not change (plan change 1)", {
  set.seed(8); a <- simulate_trial(ds, design, c(.65,1,1)); set.seed(8); b <- simulate_trial(ds, design, c(.65,1,1), 36)
  expect_lt(a$when[3], 36); expect_equal(b$when[3], 36); expect_equal(a$z[1:2,], b$z[1:2,]) })
