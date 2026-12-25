# Sample size and monitoring limits. No patient data is used here.
design <- list(alpha_family = 0.05, n_comp = 3, power = 0.80, hr = 0.65,
               p_control_3y = 0.30, accrual = 12, total = 36, loss_year = 0.05,
               info = c(1/3, 2/3, 1), arms = 4,
               min_final_month = 36)      # plan version 1.1, change 1
design$alpha <- design$alpha_family / design$n_comp

# Schoenfeld: events needed in the two arms together (1:1 allocation)
schoenfeld_events <- function(hr, alpha, power)
  (qnorm(1 - alpha/2) + qnorm(power))^2 / (0.25 * log(hr)^2)

# Probability that a patient has an observed event: exponential event and loss
# rates per month, uniform accrual, analysis at month `total`
p_event <- function(rate, loss, accrual, total) {
  h <- rate + loss
  rate/h * (1 - (exp(-h*(total - accrual)) - exp(-h*total)) / (h*accrual))
}

# Lan-DeMets spending, O'Brien-Fleming type. The one-sided function is used on
# each side with alpha/2 (standard convention); the result is the two-sided total.
spend_of <- function(t, alpha) 2 * 2 * pnorm(qnorm(1 - alpha/4) / sqrt(t), lower.tail = FALSE)

# Two-sided symmetric limits by recursive integration (Armitage-McPherson-Rowe).
# The score S(t) has independent normal increments with variance = information.
# drift: expected Z at full information. Returns limits and crossing probabilities.
gs_limits <- function(info, alpha, n_grid = 2001) {
  target <- diff(c(0, spend_of(info, alpha))); K <- length(info)
  z <- numeric(K); z[1] <- qnorm(1 - target[1]/2)
  if (K > 1) for (k in 2:K)
    z[k] <- uniroot(function(c) gs_cross(info, c(z[seq_len(k-1)], c), 0, n_grid)[k] - target[k],
                    c(1, 8), tol = 1e-9)$root
  z
}
gs_cross <- function(info, z, drift = 0, n_grid = 2001) {
  K <- length(z); info <- info[seq_len(K)]; b <- z * sqrt(info); out <- numeric(K)
  out[1] <- pnorm(-b[1], drift*info[1], sqrt(info[1])) + pnorm(b[1], drift*info[1], sqrt(info[1]), lower.tail = FALSE)
  if (K == 1) return(out)
  simpson <- function(b) { h <- 2*b/(n_grid-1); h/3 * c(1, rep(c(4, 2), length.out = n_grid-2), 1) }
  s <- seq(-b[1], b[1], length.out = n_grid)
  f <- dnorm(s, drift*info[1], sqrt(info[1])) * simpson(b[1])
  for (k in 2:K) {
    d <- info[k] - info[k-1]; m <- s + drift*d
    out[k] <- sum(f * (pnorm(-b[k], m, sqrt(d)) + pnorm(b[k], m, sqrt(d), lower.tail = FALSE)))
    if (k < K) {
      s2 <- seq(-b[k], b[k], length.out = n_grid)
      f <- vapply(s2, function(x) sum(f * dnorm(x, m, sqrt(d))), 0) * simpson(b[k]); s <- s2
    }
  }
  out
}

# Full design: inflate the fixed-design events so that power holds with interim looks
make_design <- function(d = design) {
  z <- gs_limits(d$info, d$alpha)
  drift <- uniroot(function(x) sum(gs_cross(d$info, z, x)) - d$power, c(2, 6), tol = 1e-9)$root
  fixed <- schoenfeld_events(d$hr, d$alpha, d$power)
  pair <- drift^2 / (0.25 * log(d$hr)^2)
  rate0 <- -log(1 - d$p_control_3y)/36; loss <- -log(1 - d$loss_year)/12
  p0 <- p_event(rate0, loss, d$accrual, d$total); p1 <- p_event(rate0*d$hr, loss, d$accrual, d$total)
  n_arm <- 8 * ceiling(pair / (p0 + p1) / 8)          # multiple of 8: a multiple of the largest block
  list(z = z, drift = drift, events_fixed = fixed, events_pair = ceiling(pair),
       inflation = pair/fixed, p0 = p0, p1 = p1, n_arm = n_arm, n_total = n_arm*d$arms,
       events_total = ceiling(n_arm * (p0 + 3*p1)), rate0 = rate0, loss = loss)
}
