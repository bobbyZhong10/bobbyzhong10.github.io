# tests/test_numbers_added_fresh.R
# numbers_added.json must not be older than the .rds files: recompute the registry with
# collect_numbers17_added() (numbers_def_added.R) and compare it with the file
# 06_summary_added.R wrote. Run from the code directory:  Rscript tests/test_numbers_added_fresh.R

## ---- Part 1: recomputed registry equals the file -------------------------------------
source("numbers_def_added.R"); j <- jsonlite::read_json("numbers_added.json"); n <- collect_numbers17_added()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))

## ---- Part 2: guards -------------------------------------------------------------------
stopifnot(length(n) > 60, all(vapply(n, function(v) is.numeric(v) && length(v) == 1L && is.finite(v), logical(1))),
          length(unlist(j[names(n)])) == length(n))
stopifnot(all(grepl("^(tm_|legacy_)", names(n))))                 # key prefixes
stopifnot(all(grepl("^tm_.*", names(n)[!grepl("^legacy_", names(n))])))
# every Monte Carlo mean carries its standard error key, every simulated share too
mc_means <- grep("^tm_mc_.*_mean$", names(n), value = TRUE)
stopifnot(length(mc_means) >= 3, all(sub("_mean$", "_mcse", mc_means) %in% names(n)))
cat("test_numbers_added_fresh: OK\n")
