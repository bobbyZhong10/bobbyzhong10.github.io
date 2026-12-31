# ------------------------------------------------------------------
# tests/test_numbers_added_fresh.R -- numbers_added.json equals collect_numbers_added() to 1e-12, and the
# legacy_ keys are the stored results of scripts 01, 02 and 04 and round to the values that the chapter prints.
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
source("numbers_def_added.R"); j <- jsonlite::read_json("numbers_added.json"); n <- collect_numbers_added()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))
stopifnot(all(grepl("^(h34_|q34_|legacy_|cited_)", names(n))))

## ---- the legacy_ keys equal the stored results (read here independently) ----
old <- readRDS("res_collusion.rds")
stopifnot(identical(n$legacy_pnash, old$pNash), identical(n$legacy_pmon, old$pMon),
          identical(unname(unlist(n[paste0("legacy_pbar_", 1:6)])), old$pbars),
          identical(unname(unlist(n[paste0("legacy_delta_", 1:6)])), old$Delta_vec),
          identical(n$legacy_delta_mean, old$Delta_mean),
          identical(n$legacy_delta_min, min(old$Delta_vec)), identical(n$legacy_delta_max, max(old$Delta_vec)),
          identical(n$legacy_delta_mean_pct, 100 * old$Delta_mean),
          n$legacy_n_sessions == length(old$pbars), n$legacy_n_supra == sum(old$Delta_vec > 0.1),
          n$legacy_m == old$m, n$legacy_tmax == old$Tmax, identical(n$legacy_mu, old$params$mu))
gr <- readRDS("res_genreg.rds")
stopifnot(identical(n$legacy_genreg_se_eiv, gr$se_eiv), n$legacy_genreg_boot_draws == gr$B,
          identical(n$legacy_genreg_se_ratio, gr$se_eiv / gr$se_naive))
for (k in c("b_naive", "se_naive", "b_gold", "se_gold", "reliab_hat", "b_eiv"))
  stopifnot(identical(n[[paste0("legacy_genreg_", k)]], unname(gr[[k]])))
stopifnot(abs(n$legacy_genreg_b_eiv - n$legacy_genreg_b_naive / n$legacy_genreg_reliab_hat) < 1e-12)
cm <- readRDS("res_complements.rds")
refit <- summary(lm(log_productivity ~ ai_access * workflow_training + baseline_skill, cm$data))$coefficients
ia <- "ai_access:workflow_training"
stopifnot(abs(n$legacy_compl_ai_without - refit["ai_access", "Estimate"]) < 1e-12,
          abs(n$legacy_compl_ai_with - refit["ai_access", "Estimate"] - refit[ia, "Estimate"]) < 1e-12,
          abs(n$legacy_compl_interaction - refit[ia, "Estimate"]) < 1e-12,
          abs(n$legacy_compl_interaction_se - refit[ia, "Std. Error"]) < 1e-12)
# the DGP's error standard deviation, against the residual standard error of the stored sample
stopifnot(n$legacy_compl_error_sd == 0.55,
          abs(sigma(cm$fit) - n$legacy_compl_error_sd) < 3 * n$legacy_compl_error_sd / sqrt(2 * nrow(cm$data)))

## ---- what the chapter concludes from them ----
truth <- gr$b1
stopifnot(n$legacy_genreg_b_naive + 1.96 * n$legacy_genreg_se_naive < truth,           # naive interval misses the truth
          abs(n$legacy_genreg_b_eiv - truth) < n$legacy_genreg_se_eiv,                 # corrected: within one SE
          n$legacy_genreg_se_naive < n$legacy_genreg_se_gold,                          # the corrected estimate has
          n$legacy_genreg_se_gold < n$legacy_genreg_se_eiv,                            # the widest interval
          n$legacy_compl_ai_with > n$legacy_compl_ai_without,                          # training raises the AI effect
          n$legacy_compl_interaction > 1.96 * n$legacy_compl_interaction_se)

## ---- rounded, they are the values that the chapter prints (last column: a section that prints the value) ----
printed <- read.table(text = "
key                         digits text    section
legacy_pnash                3      1.473   6.2
legacy_pmon                 3      1.925   6.2
legacy_m                    0      11      6.2
legacy_n_sessions           0      6       6.2
legacy_pbar_1               3      1.775   6.2
legacy_pbar_2               3      1.791   6.2
legacy_pbar_3               3      1.764   6.2
legacy_pbar_4               3      1.657   6.2
legacy_pbar_5               3      1.764   6.2
legacy_pbar_6               3      1.829   6.2
legacy_delta_1              3      0.668   6.2
legacy_delta_2              3      0.703   6.2
legacy_delta_3              3      0.645   6.2
legacy_delta_4              3      0.407   6.2
legacy_delta_5              3      0.643   6.2
legacy_delta_6              3      0.787   6.2
legacy_delta_mean           3      0.642   6.2
legacy_delta_mean_pct       0      64      6.2
legacy_n_supra              0      6       6.2
legacy_delta_mean           2      0.64    6.2,6.4
legacy_delta_min            2      0.41    6.2
legacy_delta_max            2      0.79    6.2
legacy_mu                   2      0.25    6.2
legacy_genreg_b_naive       3      0.998   6.1
legacy_genreg_se_naive      3      0.023   6.1
legacy_genreg_b_gold        3      1.984   6.1
legacy_genreg_se_gold       3      0.080   6.1
legacy_genreg_reliab_hat    3      0.482   6.1
legacy_genreg_b_eiv         3      2.068   6.1
legacy_genreg_b_eiv         2      2.07    6.1
legacy_genreg_se_eiv        3      0.108   6.1
legacy_compl_ai_without     3      0.073   6.3
legacy_compl_ai_with        3      0.237   6.3
legacy_compl_interaction    3      0.164   6.3
legacy_compl_interaction_se 3      0.028   6.3
legacy_compl_error_sd       2      0.55    6.3
", header = TRUE, colClasses = c("character", "integer", "character", "character"))
for (i in seq_len(nrow(printed)))
  stopifnot(sprintf(paste0("%.", printed$digits[i], "f"), n[[printed$key[i]]]) == printed$text[i])
stopifnot(n$legacy_tmax == 1e6)                                    # one million periods (section 6.2)
