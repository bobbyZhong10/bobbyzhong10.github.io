# tests/test_numbers_added_fresh.R
# numbers_added.json must not be older than the .rds files: recompute the registry with collect_numbers_added()
# (numbers_def_added.R) and compare it with the file 12_summary_added.R wrote. Run from the code directory:
#   Rscript tests/test_numbers_added_fresh.R

## ---- Part 1: recomputed registry equals the file -------------------------------------------------------------
source("numbers_def_added.R"); j <- jsonlite::read_json("numbers_added.json"); n <- collect_numbers_added()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))

## ---- Part 2: guards -------------------------------------------------------------------------------------------
stopifnot(length(n) >= 150, all(vapply(n, function(v) is.numeric(v) && length(v) == 1L && is.finite(v), logical(1))),
          length(unlist(j[names(n)])) == length(n))
stopifnot(all(grepl("^(rr_|st_|adj_|nc_|ri_|legacy_)", names(n))))               # key prefixes
for (pre in c("rr_", "st_", "adj_", "nc_", "ri_", "legacy_")) stopifnot(any(startsWith(names(n), pre)))
# every Monte Carlo mean or rate carries its standard error key
mc <- grep("_(mean|rate)$", names(n), value = TRUE)
stopifnot(length(mc) >= 30, all(sub("_(mean|rate)$", "_mcse", mc) %in% names(n)))
# every simulated variance ratio and every Monte Carlo variance carries its standard error key
vr <- grep("_(var_ratio(_[a-z0-9]+)?|var_(cr|strat|unadj|lin|cuped|lin_all|poststrat))$", names(n), value = TRUE)
vr <- vr[!grepl("_(theory|mcse)$", vr)]                                   # the mcse keys themselves are not ratios
stopifnot(length(vr) >= 10, all(paste0(vr, "_mcse") %in% names(n)))
# the registered seeds of the four blocks
stopifnot(n$rr_seed_sample == 253001, n$st_seed_run == 253011, n$nc_seed_run == 253021, n$ri_seed_run == 253031)
# the legacy_ keys equal the stored results of scripts 03 and 05
cu <- readRDS("res_cuped.rds"); it <- readRDS("res_interf.rds")
stopifnot(n$legacy_plain_est == unname(cu$plain["est"]), n$legacy_cuped_est == unname(cu$cuped["est"]),
          n$legacy_cuped_theta == unname(cu$cuped["theta"]), n$legacy_vr_emp == cu$vr_emp,
          n$legacy_userab_mean == unname(it$userAB["mean"]), n$legacy_true_ate == it$true_ate)
cat("test_numbers_added_fresh: OK\n")
