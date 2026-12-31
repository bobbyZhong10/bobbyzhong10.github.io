# tests/test_numbers_surrogate_fresh.R
# numbers_surrogate.json must not be older than res_surrogate.rds: recompute the registry with collect_numbers_surrogate()
# (numbers_def_surrogate.R) and compare it with the file 12_summary_surrogate.R wrote. Run from the code directory:
#   Rscript tests/test_numbers_surrogate_fresh.R
source("numbers_def_surrogate.R"); j <- jsonlite::read_json("numbers_surrogate.json"); n <- collect_numbers_surrogate()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))
stopifnot(length(n) >= 150, all(vapply(n, function(v) is.numeric(v) && length(v) == 1L && is.finite(v), logical(1))), all(startsWith(names(n), "sur_")))
# every Monte Carlo quantity carries its standard error key; no key is shared with the chapter's other registry
mc <- grep("^sur_mc_.*_(bias|sd|cover|cover_limit)$", names(n), value = TRUE)
stopifnot(length(mc) >= 100, all(paste0(mc, "_mcse") %in% names(n)), !any(names(n) %in% names(jsonlite::read_json("numbers.json"))))
# the seeds registered are the ones named in the header of 09
src <- readLines("09_surrogate.R", warn = FALSE)
stopifnot(any(grepl("^SEED_BASE <- 263031L", src)), n$sur_seed_base == 263031, n$sur_seed_mc == 263040, n$sur_seed_boot == 263035)
cat("test_numbers_surrogate_fresh: OK\n")
