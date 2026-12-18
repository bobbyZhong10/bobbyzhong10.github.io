# tests/test_numbers_added_fresh.R
# numbers_added.json must not be older than the .rds files: recompute the registry with
# collect_numbers18_added() (numbers_def_added.R) and compare it with the file 13_summary_added.R
# wrote. Run from the code directory:  Rscript tests/test_numbers_added_fresh.R

## ---- Part 1: recomputed registry equals the file -------------------------------------
source("numbers_def_added.R"); j <- jsonlite::read_json("numbers_added.json"); n <- collect_numbers18_added()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))

## ---- Part 2: guards -------------------------------------------------------------------
stopifnot(length(n) > 400, all(vapply(n, function(v) is.numeric(v) && length(v) == 1L && is.finite(v), logical(1))),
          length(unlist(j[names(n)])) == length(n))
stopifnot(all(grepl("^(cov_|ineq_|diag_|ss_|legacy_)", names(n))))           # key prefixes
# every Monte Carlo mean or rate carries its standard error key
mc <- grep("_(mean|rate)$", names(n), value = TRUE)
stopifnot(length(mc) >= 6, all(sub("_(mean|rate)$", "_mcse", mc) %in% names(n)))
# the three recomputed adoption shares are registered
stopifnot(all(c("legacy_adopt_z0", "legacy_adopt_z1", "legacy_never_sample") %in% names(n)))
cat("test_numbers_added_fresh: OK\n")
