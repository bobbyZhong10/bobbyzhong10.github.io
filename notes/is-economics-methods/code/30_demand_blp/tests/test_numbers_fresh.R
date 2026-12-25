# ------------------------------------------------------------------
# tests/test_numbers_fresh.R -- numbers.json equals collect_numbers30() (numbers_def.R), recomputed from the
# stored result files, to 1e-12. Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
source("numbers_def.R", local = TRUE); j <- jsonlite::read_json("numbers.json"); n <- collect_numbers30()
stopifnot(length(n) > 90, setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12),
          all(grepl("^(dgp|logit|blp|search|div|ch29)_", names(n))))
