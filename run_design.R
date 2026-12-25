# Rscript run_design.R [number of simulated trials]
for (f in c("design","randomize","simulate")) source(file.path("R", paste0(f, ".R")))
n <- as.integer(c(commandArgs(TRUE), 10000)[1]); ds <- make_design(); d <- design
cat(sprintf("Events per comparison: %d (fixed design %.1f, inflation %.3f)\nPatients: %d per arm, %d total\nPooled events: %d\nLimits |Z|: %s\n",
  ds$events_pair, ds$events_fixed, ds$inflation, ds$n_arm, ds$n_total, ds$events_total, paste(sprintf("%.3f", ds$z), collapse = ", ")))
sc <- list("No effect" = c(1,1,1), "All 0.65 (design)" = rep(.65,3), "All 0.75" = rep(.75,3), "One 0.65, two none" = c(.65,1,1))
res <- parallel::mclapply(seq_along(sc), function(i) run_scenario(ds, d, sc[[i]], n, 20261224 + i, d$min_final_month), mc.cores = 2)
tab <- do.call(rbind, lapply(seq_along(sc), function(i) with(res[[i]], data.frame(scenario = names(sc)[i],
  benefit1 = benefit[1], benefit2 = benefit[2], benefit3 = benefit[3], any_limit_crossed = any_cross, any_false_positive = any_false,
  all_three = all_three, early1 = early[1], look1_month = months[1], look2_month = months[2], final_month = months[3]))))
tab[-1] <- round(tab[-1], 4); print(t(tab), quote = FALSE)
write.csv(tab, "output/operating_characteristics.csv", row.names = FALSE)
write.csv(data.frame(look = 1:3, information = round(d$info,3), pooled_events = ceiling(d$info*ds$events_total), z_limit = round(ds$z,4),
  nominal_p = signif(2*pnorm(-ds$z),3), alpha_spent = signif(spend_of(d$info,d$alpha),3)), "output/monitoring_limits.csv", row.names = FALSE)
s <- make_schedule(ceiling(ds$n_total/3), 20261224); write.csv(s, "output/randomization_schedule_demo.csv", row.names = FALSE)
cat("Schedule rows:", nrow(s), " largest imbalance:", max(tapply(s$arm, s$stratum, max_imbalance)), "\n")
