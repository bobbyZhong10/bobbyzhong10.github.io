# tests/test_numbers_fresh.R
# numbers.json must not be older than the .rds files: recompute the number registry with
# collect_numbers() (numbers_def.R) and compare it with the file 08_summary.R wrote, as
# code/18_research_design_architecture/tests/test_numbers_fresh.R does.
# Run from the code directory:  Rscript tests/test_numbers_fresh.R
#
# Part 1 checks the keys and the values (agreement to 1e-12). Part 2 adds guards.

## ---- Part 1 ---------------------------------------------------------------------------
source("numbers_def.R"); j <- jsonlite::read_json("numbers.json"); n <- collect_numbers()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))

## ---- Part 2: guards -------------------------------------------------------------------
# not empty, one finite number per key, the four key prefixes of numbers_def.R and nothing else
stopifnot(length(n) > 150, all(vapply(n, function(v) is.numeric(v) && length(v) == 1L && is.finite(v), logical(1))),
          length(unlist(j[names(n)])) == length(n),
          all(grepl("^(legacy|lvl|exp|sw)_", names(n))), sum(startsWith(names(n), "legacy_")) >= 15,
          sum(startsWith(names(n), "lvl_")) >= 30, sum(startsWith(names(n), "exp_")) >= 30, sum(startsWith(names(n), "sw_")) >= 30)
# every Monte Carlo standard error (keys ending in _mcse) belongs to a registered quantity
mc <- grep("_mcse$", names(n), value = TRUE)
stopifnot(length(mc) >= 20, all(sub("_mcse$", "", mc) %in% names(n)))
# the legacy_ numbers the chapter prints: 0.101, 0.044, 0.043 with their SEs; 0.100, -0.030, 0.040;
# the constants -0.060, 0.12, 0.45 of 01_dgp.R and the derived 0.066, 6.2, 2.5
chk <- c(legacy_individual_est = 0.101, legacy_cluster_est = 0.044, legacy_switchback_est = 0.043,
         legacy_individual_se = 0.002, legacy_cluster_se = 0.005, legacy_switchback_se = 0.005,
         legacy_truth_direct = 0.100, legacy_truth_spillover = -0.030, legacy_truth_overall = 0.040,
         legacy_dgp_congestion = -0.060, legacy_dgp_sd_shock = 0.12, legacy_dgp_sd_noise = 0.45)
stopifnot(all(abs(unlist(n[names(chk)]) - chk) < 5e-4), round(n$legacy_icc, 3) == 0.066,
          round(n$legacy_design_effect, 1) == 6.2, round(n$legacy_sqrt_design_effect, 1) == 2.5)
# the registered seeds are the ones named in the headers of 01 and 04 to 06
stopifnot(n$lvl_seed == 263001, n$exp_seed == 263011, n$exp_redraw_seed_base == 263100, n$sw_seed == 263021,
          n$legacy_seed == 1818)

cat("test_numbers_fresh: OK\n")
