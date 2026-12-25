# Figures and the monitoring report
library(ggplot2)
ARM_NAME <- c("Zidovudine", "Zidovudine + didanosine", "Zidovudine + zalcitabine", "Didanosine")
fmt_ms <- function(v) sprintf("%.0f (%.0f)", mean(v), sd(v)); pct <- function(v) sprintf("%.0f%%", 100*mean(v))
md_table <- function(d) c(paste0("| ", paste(names(d), collapse=" | "), " |"), paste0("|", strrep("---|", ncol(d))),
                          apply(d, 1, function(r) paste0("| ", paste(trimws(r), collapse=" | "), " |")))
baseline <- function(x) { g <- split(x, x$arms); row <- function(n, f) data.frame(Item = n, t(sapply(g, f)))
  d <- rbind(row("Patients", nrow), row("Age, years, mean (SD)", function(y) fmt_ms(y$age)), row("Weight, kg, mean (SD)", function(y) fmt_ms(y$wtkg)),
    row("Male", function(y) pct(y$gender==1)), row("Non-white", function(y) pct(y$race==1)), row("Symptoms", function(y) pct(y$symptom==1)),
    row("CD4 count, mean (SD)", function(y) fmt_ms(y$cd40)), row("CD8 count, mean (SD)", function(y) fmt_ms(y$cd80)),
    row("Karnofsky score, mean (SD)", function(y) fmt_ms(y$karnof)),
    row("No previous therapy", function(y) pct(y$strat==1)), row("1 to 52 weeks", function(y) pct(y$strat==2)), row("More than 52 weeks", function(y) pct(y$strat==3)))
  names(d) <- c("Item", ARM_NAME); d }
# Uses only facts known on follow-up day `day`: later events and `offtrt` are not used
monitoring_report <- function(x, r, k) {
  day <- r$day[r$look == k][1]; y <- cut_at(x, day); q <- r[r$look == k, ]
  ev <- data.frame(Arm = ARM_NAME, Patients = as.integer(table(y$arms)), Events = as.integer(tapply(y$cens, y$arms, sum)),
    Censored = as.integer(tapply(x$days < day & x$cens == 0, x$arms, sum)), check.names = FALSE)
  ev[["Still in follow-up"]] <- ev$Patients - ev$Events - ev$Censored
  ev[["Patient-years"]] <- sprintf("%.0f", tapply(y$days, y$arms, sum)/365.25)
  ev[["Events per 100 patient-years"]] <- sprintf("%.1f", 100*ev$Events/(tapply(y$days, y$arms, sum)/365.25))
  li <- data.frame(Comparison = paste(ARM_NAME[2:4], "against zidovudine"), Z = sprintf("%.2f", q$z), Limit = sprintf("±%.2f", q$limit), Result = q$decision)
  cd <- data.frame(Arm = ARM_NAME, a = tapply(y$cd40, y$arms, fmt_ms), b = tapply(y$cd420, y$arms, fmt_ms), c = sprintf("%+.0f", tapply(y$cd420 - y$cd40, y$arms, mean)))
  names(cd) <- c("Arm", "At entry, mean (SD)", "Week 20, mean (SD)", "Mean change")
  c(sprintf("# Monitoring report: look %d of 3", k), "",
    "**Demonstration with historical data. Not a report from the real ACTG 175 monitoring board.** Closed report: it shows results by arm.", "",
    sprintf("**Data as of:** follow-up day %.0f, with %d pooled events (planned: %d).", day, q$pooled_events[1], q$planned[1]), "",
    sprintf("**Main result:** %d of 3 comparisons crossed the limit for benefit; %d crossed the limit for harm.", sum(grepl("benefit", q$decision)), sum(grepl("harm", q$decision))), "",
    "## 1. Events and follow-up", "", md_table(ev), "", "## 2. Monitoring limits", "", "Stratified log-rank Z. Below zero means fewer events in the active arm.", "", md_table(li), "",
    "## 3. CD4 count", "", md_table(cd), "", "## 4. Patients at entry", "", md_table(baseline(x)), "",
    "## 5. What this report cannot show", "",
    "- **Safety:** the public file has no adverse events. A real board would not decide without them.",
    "- **Enrollment by date:** the file has no enrollment dates. All patients are counted from their day of entry, as if they entered on one day.",
    "- **Treatment stops:** the file records them only for the full period to week 96, so they are not shown at this look.",
    "- **Week-20 CD4 counts** have no missing value in the public file. This suggests that patients without the count were left out of it.", "",
    "## 6. Questions for the board", "", "1. For each limit that was crossed: stop that comparison, or continue to learn about long-term benefit?", "2. Is it still right to give zidovudine alone to the control group?")
}
theme_t <- function() theme_minimal(base_size = 12) + theme(text = element_text(colour = "#0b0b0b"), axis.text = element_text(colour = "#52514e"),
  panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), panel.grid.major = element_line(colour = "#e1e0d9", linewidth = .3),
  plot.background = element_rect(fill = "#fcfcfb", colour = NA), plot.title = element_text(face = "bold"), plot.title.position = "plot", legend.position = "top", legend.justification = "left")
COL <- c("#2a78d6", "#1baf7a", "#eda100", "#008300")
fig_km <- function(x) {
  s <- survfit(Surv(days, cens) ~ arms, x); a <- rep(0:3, s$strata)
  d <- rbind(data.frame(day = 0, surv = 1, arm = 0:3), data.frame(day = s$time, surv = s$surv, arm = a)); d$arm <- factor(ARM_NAME[d$arm+1], ARM_NAME)
  t <- seq(0, 1000, 250); n <- expand.grid(day = t, arm = 0:3); n$n <- mapply(function(d, a) sum(x$days >= d & x$arms == a), n$day, n$arm)
  n$y <- .53 - .035*n$arm
  ggplot(d[d$day <= 1100, ], aes(day, surv, colour = arm)) + geom_step(linewidth = .8) +
    geom_text(data = n, aes(day, y, label = n), inherit.aes = FALSE, size = 3, colour = "#52514e") +
    geom_text(data = data.frame(arm = 0:3), aes(-45, .53 - .035*arm, label = ARM_NAME[arm+1]), inherit.aes = FALSE, hjust = 1, size = 3, colour = "#52514e") +
    annotate("text", x = -45, y = .565, label = "Patients at risk", hjust = 1, size = 3, fontface = "bold", colour = "#0b0b0b") +
    scale_colour_manual(values = COL) + scale_x_continuous(breaks = t) + scale_y_continuous(breaks = seq(.6, 1, .1), labels = function(v) paste0(100*v, "%")) +
    coord_cartesian(xlim = c(0, 1100), ylim = c(.42, 1), clip = "off") + theme_t() + theme(plot.margin = margin(10, 14, 8, 130)) +
    labs(title = "Zidovudine alone had the most disease progression", subtitle = "Patients without a 50% CD4 decline, AIDS or death. The axis does not start at zero.", x = "Days since entry", y = NULL, colour = NULL) }
fig_limits <- function(r) {
  r$name <- factor(ARM_NAME[r$arm+1], ARM_NAME); L <- unique(r[c("look","limit")])
  ggplot(r, aes(look, z)) + geom_hline(yintercept = 0, colour = "#c3c2b7") +
    geom_line(data = L, aes(look, -limit), linetype = 2, colour = "#52514e") + geom_line(data = L, aes(look, limit), linetype = 2, colour = "#52514e") +
    geom_line(aes(colour = name), linewidth = .8) + geom_point(aes(colour = name), size = 3) + facet_wrap(~name) + scale_colour_manual(values = COL[-1], guide = "none") +
    scale_x_continuous(breaks = 1:3, labels = tapply(r$pooled_events, r$look, max), expand = expansion(add = .25)) + theme_t() +
    labs(title = "All three comparisons crossed the limit for benefit by look 2", subtitle = "Dashed lines: monitoring limits. Below the lower line: benefit.", x = "Pooled events at each look", y = "Log-rank Z") }
