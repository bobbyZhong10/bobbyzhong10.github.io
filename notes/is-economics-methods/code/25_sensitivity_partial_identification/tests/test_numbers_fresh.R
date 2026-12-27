# tests/test_numbers_fresh.R
# numbers.json must not be older than the .rds files: recompute the number registry with
# collect_numbers() (numbers_def.R) and compare it with the file 10_summary.R wrote, as
# code/18_research_design_architecture/tests/test_numbers_fresh.R does.
# Run from the code directory:  Rscript tests/test_numbers_fresh.R

## ---- Part 1: agreement ------------------------------------------------------------------
source("numbers_def.R"); j <- jsonlite::read_json("numbers.json"); n <- collect_numbers()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))

## ---- Part 2: guards ---------------------------------------------------------------------
# the registry is not empty, every value is one finite number, every block of the chapter is there,
# the results of 01 to 03 (legacy_) have their keys, and every Monte Carlo proportion or mean has its _mcse
stopifnot(length(n) > 150, all(vapply(n, function(v) is.numeric(v) && length(v) == 1L && is.finite(v), logical(1))),
          length(unlist(j[names(n)])) == length(n), sum(startsWith(names(n), "legacy_")) >= 10)
pre <- c("legacy_", "sm_", "bm_", "fal_", "lee_", "ros_", "ost_", "con_", "ifr_")
for (p in pre) stopifnot(any(startsWith(names(n), p)))
stopifnot(all(Reduce(`|`, lapply(pre, function(p) startsWith(names(n), p)))))      # no key outside the prefixes
mc <- grep("_mc_", names(n), value = TRUE); mc <- mc[!grepl("(_mcse|_mc_r)$", mc)]
stopifnot(length(mc) > 10, all(paste0(mc, "_mcse") %in% names(n)))
# the legacy_ keys that the chapter prints
stopifnot(all(c("legacy_naive_est", "legacy_naive_se", "legacy_oracle_est", "legacy_oracle_se", "legacy_nc_est", "legacy_nc_se",
                "legacy_rv", "legacy_truth", "legacy_breakdown_truth", "legacy_region_lower_at_max") %in% names(n)))

cat("test_numbers_fresh: OK\n")
