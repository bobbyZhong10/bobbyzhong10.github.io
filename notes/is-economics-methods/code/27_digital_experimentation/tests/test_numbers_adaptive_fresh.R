# tests/test_numbers_adaptive_fresh.R
# numbers_adaptive.json must not be older than the .rds files: recompute the registry with collect_numbers_adaptive()
# (numbers_def_adaptive.R) and compare it with the file 16_summary_adaptive.R wrote. Run from the code directory:
#   Rscript tests/test_numbers_adaptive_fresh.R
source("numbers_def_adaptive.R"); j <- jsonlite::read_json("numbers_adaptive.json"); n <- collect_numbers_adaptive()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))
stopifnot(length(n) >= 150, all(vapply(n, function(v) is.numeric(v) && length(v) == 1L && is.finite(v), logical(1))),
          all(grepl("^(ab_|op_)", names(n))))
# every Monte Carlo mean or rate carries its standard error key
mc <- grep("_(mean|rate)$", names(n), value = TRUE); mc <- setdiff(mc, c("op_good_run_w_mean", "op_poor_run_w_mean"))
stopifnot(length(mc) >= 30, all(sub("_(mean|rate)$", "_mcse", mc) %in% names(n)))
# no key of this registry is a key of the chapter's other registry
stopifnot(!any(names(n) %in% names(jsonlite::read_json("numbers_added.json"))))
cat("test_numbers_adaptive_fresh: OK\n")
