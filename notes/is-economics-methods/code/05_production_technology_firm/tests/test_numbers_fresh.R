# ------------------------------------------------------------------
# tests/test_numbers_fresh.R -- numbers.json must not be older than the .rds files: its keys and values equal
# collect_numbers36() to 1e-12 (as chapter 1's test). Run from the chapter code directory.
# ------------------------------------------------------------------
source("numbers_def.R"); j <- jsonlite::read_json("numbers.json"); n <- collect_numbers36()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))
# fix round 1: every key of this task built on a conventional OLS standard error carries the _conv marker (the
# text quotes replication sd and ranges as precision); a range whose denominator crosses zero is not registered
nm <- names(n); t12 <- grepl("^(f1|f2|f3)_", nm)
stopifnot(!any(t12 & grepl("(_se|_ci)(_|$)", nm) & !grepl("_conv", nm)),
          !any(grepl("^f3_b_over_oracle_range", nm)))
