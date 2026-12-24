# ------------------------------------------------------------------
# tests/test_numbers_added_fresh.R -- numbers_added.json equals collect_numbers34_added() to 1e-12, and the
# legacy_ keys are the old block's stored values and print as the frozen chapter text prints them (assertion (d)).
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
source("numbers_def_added.R"); j <- jsonlite::read_json("numbers_added.json"); n <- collect_numbers34_added()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))
stopifnot(all(grepl("^(h34_|q34_|legacy_|cited_)", names(n))))

## ---- (d) legacy_ keys equal res26_collusion.rds (read here independently) ----
old <- readRDS("res26_collusion.rds")
stopifnot(identical(n$legacy_pnash, old$pNash), identical(n$legacy_pmon, old$pMon),
          identical(unname(unlist(n[paste0("legacy_pbar_", 1:6)])), old$pbars),
          identical(unname(unlist(n[paste0("legacy_delta_", 1:6)])), old$Delta_vec),
          identical(n$legacy_delta_mean, old$Delta_mean),
          identical(n$legacy_delta_min, min(old$Delta_vec)), identical(n$legacy_delta_max, max(old$Delta_vec)),
          identical(n$legacy_delta_mean_pct, 100 * old$Delta_mean),
          n$legacy_n_sessions == length(old$pbars), n$legacy_n_supra == sum(old$Delta_vec > 0.1),
          n$legacy_m == old$m, n$legacy_tmax == old$Tmax)
gr <- readRDS("res26_genreg.rds")
stopifnot(identical(n$legacy_genreg_se_eiv, gr$se_eiv), n$legacy_genreg_boot_draws == gr$B,
          identical(n$legacy_genreg_se_ratio, gr$se_eiv / gr$se_naive))

## ---- (d) rounded, they are the values printed in the frozen chapter (partI_gates/legacy/34_ai_algorithms_data.zh.md;
##      the English copy has the same numbers on the same lines) ----
printed <- read.table(text = "
key                   digits text   line
legacy_pnash          3      1.473  L364,L375
legacy_pmon           3      1.925  L365
legacy_m              0      11     L368
legacy_n_sessions     0      6      L375
legacy_pbar_1         3      1.775  L375
legacy_pbar_2         3      1.791  L375
legacy_pbar_3         3      1.764  L375
legacy_pbar_4         3      1.657  L375
legacy_pbar_5         3      1.764  L375
legacy_pbar_6         3      1.829  L375
legacy_delta_1        3      0.668  L375
legacy_delta_2        3      0.703  L375
legacy_delta_3        3      0.645  L375
legacy_delta_4        3      0.407  L375
legacy_delta_5        3      0.643  L375
legacy_delta_6        3      0.787  L375
legacy_delta_mean     3      0.642  L375
legacy_delta_mean_pct 0      64     L375
legacy_n_supra        0      6      L375
legacy_delta_mean     2      0.64   L381,L403
legacy_delta_min      2      0.41   L381
legacy_delta_max      2      0.79   L381
", header = TRUE, colClasses = c("character", "integer", "character", "character"))
for (i in seq_len(nrow(printed)))
  stopifnot(sprintf(paste0("%.", printed$digits[i], "f"), n[[printed$key[i]]]) == printed$text[i])
stopifnot(n$legacy_tmax == 1e6)                                    # L368, L381: 一百万期
