# tests/test_numbers_fresh.R
# numbers.json must not be older than the .rds files: recompute the number registry with
# collect_numbers16() (numbers_def.R) and compare it with the file 09_summary.R wrote, as
# code/23_regression_discontinuity/tests/test_numbers_fresh.R does.
# Run from the code directory:  Rscript tests/test_numbers_fresh.R
#
# Part 1 is the brief's check (agreement to 1e-12). Part 2 adds guards.

## ---- Part 1: the brief ------------------------------------------------------------
source("numbers_def.R"); j <- jsonlite::read_json("numbers.json"); n <- collect_numbers16()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))

## ---- Part 2: guards ---------------------------------------------------------------
# the registry is not empty, every value is one finite number, and the inherited block is in it
stopifnot(length(n) > 40, all(vapply(n, function(v) is.numeric(v) && length(v) == 1L && is.finite(v), logical(1))),
          length(unlist(j[names(n)])) == length(n), sum(startsWith(names(n), "legacy_")) >= 10)

# keys added in fix round 1
stopifnot(all(c("mag_implied_se", "mag_implied_lo", "mag_implied_hi", "mag_truth_effect_users_sample", "obs_ess_control",
                "obs_ratio_naive_to_att", "obs_truth_ate", "obs_wonly_est", "obs_wonly_se") %in% names(n)))

cat("test_numbers_fresh: OK\n")
