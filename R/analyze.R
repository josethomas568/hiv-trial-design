# Data checks, monitoring replay and final analysis. Written before the data was downloaded.
library(survival)
check_data <- function(x) {
  need <- c("pidnum","arms","strat","days","cens","cd40","cd420","cd80","age","wtkg","karnof","gender","race","symptom","offtrt")
  stopifnot("missing column" = all(need %in% names(x)), "row count" = nrow(x) == 2139, "duplicate patient" = !anyDuplicated(x$pidnum),
    "missing value" = !anyNA(x[need]), "arm codes" = setequal(x$arms, 0:3), "stratum codes" = setequal(x$strat, 1:3),
    "event codes" = setequal(x$cens, 0:1), "time" = all(x$days > 0)); invisible(TRUE)
}
cut_at <- function(x, day) { x$cens <- ifelse(x$days <= day, x$cens, 0); x$days <- pmin(x$days, day); x }
signed_z <- function(x, a) {                             # stratified log-rank; Z < 0 means benefit
  y <- x[x$arms %in% c(0, a), ]; s <- survdiff(Surv(days, cens) ~ arms + strata(strat), y)
  o <- rowSums(as.matrix(s$obs)); e <- rowSums(as.matrix(s$exp)); sign(o[2] - e[2]) * sqrt(s$chisq)
}
replay <- function(x, targets, limits) {
  ev <- sort(x$days[x$cens == 1])
  do.call(rbind, lapply(seq_along(targets), function(k) {
    short <- length(ev) < targets[k]
    day <- if (k == length(targets) || short) max(x$days) else ev[targets[k]]
    y <- cut_at(x, day)
    do.call(rbind, lapply(1:3, function(a) { z <- unname(signed_z(y, a))
      data.frame(look = k, day = day, arm = a, pooled_events = sum(y$cens), planned = targets[k], short = short,
        events_control = sum(y$cens[y$arms == 0]), events_active = sum(y$cens[y$arms == a]), z = z, limit = limits[k],
        decision = if (z < -limits[k]) "limit crossed: benefit" else if (z > limits[k]) "limit crossed: harm" else "continue") }))
  }))
}
final_analysis <- function(x) {
  out <- do.call(rbind, lapply(1:3, function(a) {
    y <- x[x$arms %in% c(0, a), ]; y$trt <- as.integer(y$arms == a)
    m <- coxph(Surv(days, cens) ~ trt + strata(strat), y); ci <- exp(confint(m)); z <- unname(signed_z(x, a))
    data.frame(arm = a, n = sum(y$trt), events = sum(y$cens[y$trt == 1]), hr = unname(exp(coef(m))), low = ci[1], high = ci[2], z = z,
      p = 2*pnorm(-abs(z)), p_unstratified = survdiff(Surv(days, cens) ~ trt, y)$pvalue, ph_test_p = cox.zph(m)$table["trt", "p"]) }))
  out$p_holm <- p.adjust(out$p, "holm"); out
}
