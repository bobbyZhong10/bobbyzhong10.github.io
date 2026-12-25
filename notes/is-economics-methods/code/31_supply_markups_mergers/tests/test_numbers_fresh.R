# tests/test_numbers_fresh.R -- numbers.json equals collect_numbers31() recomputed from the stored results, and the
# registered values print as the chapter prints them. Run from the code directory:  Rscript tests/test_numbers_fresh.R
source("numbers_def.R"); j <- jsonlite::read_json("numbers.json"); n <- collect_numbers31()
stopifnot(length(n) > 40, setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) <= 1e-12 * pmax(1, abs(unlist(n)))))
stopifnot(all(grepl("^(data|div12|logit|mc|gmm|rv|merger|eff)_", names(n))))

# key, factor (100 for a printed percent), decimals, printed text
printed <- read.table(text = "
mc_coll_median                  1   2 -7.89
mc_coll_share_nonpos            100 1 99.8
mc_bert_median                  1   2 5.94
data_mc_median                  1   2 5.81
data_lerner_median              1   2 0.23
data_markup_median              1   2 1.65
data_own_elasticity_median      1   1 -4.3
data_share_median               100 0 10
div12_true                      1   3 0.271
div12_blp                       1   3 0.278
div12_logit                     1   3 0.192
logit_mc_median                 1   2 5.28
rv_diff                         1   3 -0.351
rv_se_cluster                   1   3 0.206
rv_stat_cluster                 1   2 -1.70
rv_stat_indep                   1   2 -3.70
rv_crit_5pct                    1   2 1.96
rv_iv_bert_t                    1   2 0.71
rv_iv_coll_t                    1   2 3.42
rv_half_t_coll                  1   2 1.71
merger_true_rise_brand1         100 1 5.2
merger_true_rise_brand2         100 1 7.8
merger_true_rise_rivals         100 1 0.3
merger_true_cs_loss             1   2 0.22
merger_blp_rise_brand1          100 1 4.8
merger_blp_rise_brand2          100 1 7.3
merger_blp_rise_rivals          100 1 0.3
merger_blp_cs_loss              1   2 0.21
merger_logit_rise_brand1        100 1 3.8
merger_logit_rise_brand2        100 1 5.8
merger_logit_rise_rivals        100 1 0.2
merger_logit_cs_loss            1   2 0.16
merger_blp_guppi_brand1         1   3 0.049
merger_blp_guppi_brand2         1   3 0.074
merger_true_guppi_brand2        1   3 0.078
merger_logit_guppi_brand2       1   3 0.068
merger_logit_short_cs_loss      100 0 27
eff_cut                         100 1 14.4
", col.names = c("key", "factor", "digits", "text"), colClasses = c("character", "numeric", "integer", "character"))
got <- sprintf(paste0("%.", printed$digits, "f"), printed$factor * unlist(n[printed$key]))
if (any(got != printed$text)) stop("printed and registered values differ: ", paste(printed$key[got != printed$text], collapse = ", "))
stopifnot(round(n$gmm_q_ratio / 1e4, 1) == 1.4, n$data_n_markets == 300, n$data_n_obs == 1800, n$mc_bert_share_nonpos == 0)
cat("test_numbers_fresh: OK\n")
