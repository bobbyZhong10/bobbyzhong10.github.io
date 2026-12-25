# ------------------------------------------------------------------
# est_seeds.R -- the estimation seeds of chapter 24, in one place (the
# data-generating seeds are block_seeds in 01_dgp.R). Sourced by 03, 04, 05,
# 05b, 05c and 06. Each seed fixes one random step (a bootstrap, a set of orderings, a search
# start, a random assignment), so every result in numbers.json is reproducible; changing a
# value here changes the numbers that step produces and nothing else.
# ------------------------------------------------------------------
est_seeds <- c(
  s1_scpi           = 22106,   # 03: scpi simulations (sims = 200)
  s2_pen_orderings  = 22201,   # 04: the 20 random donor orderings (uniqueness check)
  s3_fits           = 1,       # 05: fect, CS, multisynth and SDID-by-cohort bootstraps on the stored draw
  s3_screen         = 1,       # 05b: the same recipes on gen_S3(1..24)
  s3_scpi           = 22301,   # 05c: scpi simulations on the stored draw (sims = 200)
  s4_search_starts  = 22401,   # 06: the 100 random starts of the design search
  s4_random_draws   = 22402    # 06: the random 5-metro assignments, one per replicate
)
