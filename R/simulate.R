# Simulate the complete design: accrual, loss, blinded pooled looks, three comparisons
logrank_z <- function(time, event, trt) {               # trt: TRUE for active. Z < 0 means benefit
  o <- order(time); e <- event[o]; g <- trt[o]; n <- length(o)
  r <- n:1; r1 <- rev(cumsum(rev(g))); p <- r1/r         # continuous times: no ties
  sum((g - p)[e]) / sqrt(sum((p*(1-p))[e]))
}
# min_final: earliest month for the final look (0 = pooled event count only, as planned)
simulate_trial <- function(ds, d, hr, min_final = 0, hr_late = hr) {   # hr: three active arms
  n <- ds$n_arm; arm <- rep(0:3, each = n); N <- length(arm)
  entry <- runif(N, 0, d$accrual)
  r1 <- ds$rate0 * c(1, hr)[arm + 1]; r2 <- ds$rate0 * c(1, hr_late)[arm + 1]
  u <- rexp(N); ev <- ifelse(u < 12*r1, u/r1, 12 + (u - 12*r1)/r2)   # hazard ratio can change at month 12
  lo <- rexp(N, ds$loss)
  seen <- ev < lo; cal <- sort((entry + ev)[seen])
  target <- ceiling(d$info * ds$events_total)
  z <- matrix(NA, length(target), 3); when <- numeric(length(target))
  for (k in seq_along(target)) {
    cut <- cal[min(target[k], length(cal))]
    if (k == length(target)) cut <- max(cut, min_final)
    when[k] <- cut
    x <- pmin(ev, lo, cut - entry); e <- seen & (entry + ev <= cut); keep <- entry < cut
    for (a in 1:3) { i <- keep & (arm == 0 | arm == a); z[k, a] <- logrank_z(x[i], e[i], arm[i] == a) }
  }
  list(z = z, when = when)
}
run_scenario <- function(ds, d, hr, n_sim, seed, min_final = 0, hr_late = hr) {
  set.seed(seed)
  r <- lapply(seq_len(n_sim), function(i) simulate_trial(ds, d, hr, min_final, hr_late))
  K <- length(d$info)
  benefit <- vapply(r, function(x) apply(x$z < -ds$z, 2, any), logical(3))
  cross <- vapply(r, function(x) apply(abs(x$z) > ds$z, 2, any), logical(3))
  early <- vapply(r, function(x) apply(x$z[-K, , drop = FALSE] < -ds$z[-K], 2, any), logical(3))
  list(benefit = rowMeans(benefit), any_cross = mean(apply(cross, 2, any)),
       any_false = if (any(hr == 1)) mean(apply(cross[hr == 1, , drop = FALSE], 2, any)) else NA,
       all_three = mean(apply(benefit, 2, all)), early = rowMeans(early),
       months = rowMeans(vapply(r, function(x) x$when, numeric(K))))
}
