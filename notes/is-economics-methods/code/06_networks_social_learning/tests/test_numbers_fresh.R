# ------------------------------------------------------------------
# tests/test_numbers_fresh.R -- numbers.json must not be older than the .rds files: its keys and values equal
# collect_numbers37() to 1e-12 (as chapter 5's test). Run from the chapter code directory.
# Task 27: every key of blocks dgp, N1 and N2 built on a conventional OLS standard error carries the _conv marker
# (the text quotes replication sd and ranges as precision, never a _conv key).
# ------------------------------------------------------------------
source("numbers_def.R"); j <- jsonlite::read_json("numbers.json"); n <- collect_numbers37()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))
nm <- names(n); t27 <- grepl("^(dgp|n1|n2)_", nm)
stopifnot(sum(t27) >= 100, sum(grepl("^n[034]_", nm)) >= 60,
          !any(t27 & grepl("_se(_|$)", nm) & !grepl("_conv", nm)),
          !any(t27 & grepl("_ci_", nm) & !grepl("_conv", nm)))
