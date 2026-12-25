# Not planned in version 1.0; the reason for change 1 in version 1.1: when only one drug
# works, the pooled count fills fast and the final look comes too early.
# Option: the final look also waits until month 36.
for (f in c("design","randomize","simulate")) source(file.path("R", paste0(f, ".R")))
ds <- make_design(); d <- design; g <- expand.grid(rule = c(0, 36), sc = 1:3)
sc <- list("No effect" = c(1,1,1), "One 0.65, two none" = c(.65,1,1), "All 0.65" = rep(.65,3))
r <- parallel::mclapply(seq_len(nrow(g)), function(i) run_scenario(ds, d, sc[[g$sc[i]]], 10000, 777 + g$sc[i], g$rule[i]), mc.cores = 2)
tab <- data.frame(scenario = names(sc)[g$sc], final_look = c("pooled events", "pooled events and month 36")[1 + (g$rule > 0)],
  power_drug1 = sapply(r, function(x) x$benefit[1]), any_false_positive = sapply(r, function(x) x$any_false), final_month = round(sapply(r, function(x) x$months[3]), 1))
print(tab); write.csv(tab, "output/final_look_rule_not_planned.csv", row.names = FALSE)
