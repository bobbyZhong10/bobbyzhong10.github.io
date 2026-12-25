# ------------------------------------------------------------------
# tests/test_reproduce.R -- the static block P1 (set.seed(737))
# reproduces its registered estimates and Hausman statistic (02_static_fe_re.R stores the
# statistic as haus_stat).
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
r <- readRDS("res_static.rds")
stopifnot(abs(r$pool - 0.9511) < 5e-5, abs(r$re - 0.7390) < 5e-5, abs(r$fe - 0.5063) < 5e-5, abs(r$haus_stat - 3362.02) < 0.01)
