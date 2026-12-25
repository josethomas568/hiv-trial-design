# Stratified permuted blocks, blocks of 4 and 8 in random order
ARMS <- c("ZDV", "ZDV+ddI", "ZDV+ddC", "ddI")
STRATA <- c("naive", "1-52 weeks", ">52 weeks")

make_schedule <- function(n_per_stratum, seed, blocks = c(4, 8), strata = STRATA) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()))
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  do.call(rbind, lapply(seq_along(strata), function(s) {
    arm <- character(); block <- integer(); b <- 0
    while (length(arm) < n_per_stratum) {
      size <- blocks[sample.int(length(blocks), 1)]; b <- b + 1
      arm <- c(arm, sample(rep(ARMS, size/length(ARMS)))); block <- c(block, rep(b, size))
    }                                                   # the last block is kept complete
    data.frame(stratum = strata[s], sequence = seq_along(arm), block = block,
               id = sprintf("%d-%04d", s, seq_along(arm)), arm = arm)
  }))
}

# Largest difference between arms at any time while a stratum fills
max_imbalance <- function(arm) {
  n <- sapply(ARMS, function(a) cumsum(arm == a)); max(apply(n, 1, function(x) diff(range(x))))
}
