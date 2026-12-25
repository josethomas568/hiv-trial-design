library(testthat); source("R/analyze.R")
fake <- function(n = 2139, hr = c(1,.5,.6,.7), seed = 5) { set.seed(seed)   # SIMULATED, for tests only
  a <- sample(0:3, n, TRUE); s <- sample(1:3, n, TRUE); t <- rexp(n, 3e-4*hr[a+1]*c(.8,1,1.3)[s]); c <- runif(n, 600, 1200)
  data.frame(pidnum = 1:n, arms = a, strat = s, days = ceiling(pmin(t, c)), cens = as.integer(t <= c), cd40=1, cd420=1, cd80=1,
             age=1, wtkg=1, karnof=1, gender=1, race=1, symptom=1, offtrt=0) }
x <- fake()
test_that("data checks accept good data and stop on bad data", {
  expect_true(check_data(x)); expect_error(check_data(x[-1,]), "row count")
  y <- x; y$strat[3] <- NA; expect_error(check_data(y), "missing value"); y <- x; y$pidnum[2] <- 1L; expect_error(check_data(y), "duplicate")
})
test_that("direction: a protective arm gives Z below zero and a hazard ratio near the truth", {
  f <- final_analysis(x); expect_true(all(f$z < 0)); expect_true(all(abs(log(f$hr) - log(c(.5,.6,.7))) < .35)) })
test_that("no future data: results after a look do not change that look", {
  tg <- c(100, 200, 300); a <- replay(x, tg, c(4,3,2)); day <- a$day[1]; y <- x; late <- y$days > day
  y$cens[late] <- 1L - y$cens[late]; y$days[late] <- y$days[late] + 50
  expect_equal(replay(y, tg, c(4,3,2))[1:3, c("day","z")], a[1:3, c("day","z")]) })
test_that("too few events is reported, not hidden", expect_true(all(replay(x, c(100,200,1e5), c(4,3,2))$short[7:9])))
test_that("separate Python code gives the same hazard ratios", {
  f <- tempfile(); write.csv(x, f, row.names = FALSE); p <- read.table(text = system2("python3", c("check_hr.py", f), stdout = TRUE))
  expect_lt(max(abs(p$V2 - final_analysis(x)$hr)), 0.001) })
test_that("every look stops at the planned event count, the last one too", {
  r <- replay(x, c(100, 200, 300), c(4,3,2)); n <- r$pooled_events[r$arm == 1]
  expect_true(all(n >= c(100,200,300) & n <= c(105,205,305))) })
test_that("early and later periods use every event one time", {
  y <- cut_at(x, 365); expect_equal(sum(y$cens) + sum(x$cens[x$days > 365]), sum(x$cens)) })
source("R/report.R")
test_that("a monitoring report does not change when later data changes", {
  tg <- c(100,200,300); L <- c(4,3,2); r <- replay(x, tg, L); y <- x; late <- y$days > r$day[1]
  y$cens[late] <- 1L - y$cens[late]; y$days[late] <- y$days[late] + 50; y$offtrt <- 1
  expect_identical(monitoring_report(y, replay(y, tg, L), 1), monitoring_report(x, r, 1)) })
