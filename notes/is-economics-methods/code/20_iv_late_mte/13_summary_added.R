# =====================================================================
# 20_iv_late_mte / 13_summary_added.R
# Write the number registry and the session record of the added blocks, and print a summary:
#   numbers_added.json  write_numbers_json(collect_numbers_added(), ".", file = "numbers_added.json")
#   sessionInfo.txt     write_session_info() after attaching every package the added scripts and tests use
# Run LAST (after 08 to 12), from this directory:  Rscript 13_summary_added.R
# =====================================================================
# Rscript writes spaces in --file= as "~+~"; decode them so paths with spaces work.
here <- dirname(gsub("~+~", " ", sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))
if (length(here) == 0 || here == "") here <- "."
source(file.path(here, "..", "..", "tools", "R", "chapter_kit.R"))
source(file.path(here, "numbers_def_added.R"))

nums <- collect_numbers_added(here)
write_numbers_json(nums, here, file = "numbers_added.json")
write_session_info(here, c("fixest", "ivreg", "sandwich", "jsonlite"))

n <- nums; f3 <- function(v) sprintf("%.3f", v)
cat("\n######################  CHAPTER 20 ADDED BLOCKS SUMMARY  ######################\n")
cat(sprintf("numbers_added.json: %d keys; sessionInfo.txt written\n", length(n)))
cat("covariates: cell LATEs", f3(n$cov_late_true_1), f3(n$cov_late_true_2), f3(n$cov_late_true_3),
    "| linear-tier 2SLS", f3(n$cov_unsat_est), "(", f3(n$cov_unsat_se), ") pop", f3(n$cov_unsat_pop),
    "| saturated", f3(n$cov_sat_est), "(", f3(n$cov_sat_se), ") target", f3(n$cov_sat_target),
    "| kappa", f3(n$cov_kappa_est), "(", f3(n$cov_kappa_se), ") LATE", f3(n$cov_late_pop), "\n")
cat("inequality test: valid p", f3(n$ineq_valid_p), "[", f3(n$ineq_valid_p_lo), f3(n$ineq_valid_p_hi), "] violation p",
    f3(n$ineq_viol_p), "[", f3(n$ineq_viol_p_lo), f3(n$ineq_viol_p_hi), "] | MC rejection valid", f3(n$ineq_mc_valid_rate),
    "(", f3(n$ineq_mc_valid_mcse), ") violation", f3(n$ineq_mc_viol_rate), "(", f3(n$ineq_mc_viol_mcse), ") half",
    f3(n$ineq_mc_half_rate), "\n")
cat("diagnostics: balance p", f3(n$diag_bal_p_joint), "| first-stage F IID", sprintf("%.1f", n$diag_F_iid), "HC1",
    sprintf("%.1f", n$diag_F_hc1), "\n")
cat("shift-share: exo", f3(n$ss_exo_mean), "| nonrandom", f3(n$ss_nonrandom_mean), "| recentred", f3(n$ss_rc_mean),
    "| truth", n$ss_beta, "\n")
cat("main design: adoption", f3(n$legacy_adopt_z0), "->", f3(n$legacy_adopt_z1), "| never", f3(n$legacy_never_sample), "\n")
