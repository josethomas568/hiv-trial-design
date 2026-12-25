# NOT PLANNED (Dec 24, 2026): the design assumes a constant hazard ratio. What if it changes at month 12?
for (f in c("design","randomize","simulate")) source(file.path("R", paste0(f, ".R")))
ds <- make_design(); d <- design
sc <- list("Constant 0.65" = c(.65,.65), "Fades: 0.50 then 0.80" = c(.5,.8), "Starts late: 1.00 then 0.50" = c(1,.5))
r <- parallel::mclapply(seq_along(sc), function(i) run_scenario(ds, d, rep(sc[[i]][1],3), 10000, 990 + i, d$min_final_month, rep(sc[[i]][2],3)), mc.cores = 2)
tab <- data.frame(scenario = names(sc), power = sapply(r, function(x) round(mean(x$benefit), 4)), stopped_early = sapply(r, function(x) round(mean(x$early), 4)))
print(tab); write.csv(tab, "output/changing_effect_not_planned.csv", row.names = FALSE)
