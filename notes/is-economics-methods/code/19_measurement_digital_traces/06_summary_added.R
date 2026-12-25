# =====================================================================
# 19_measurement_digital_traces / 06_summary_added.R
# Write the number registry of the chapter and the session record, and print a summary:
#   numbers_added.json  write_numbers_json(collect_numbers_added(), ".", file = "numbers_added.json")
#   sessionInfo.txt     write_session_info() after attaching every package that scripts 04 to 06 use
# Run LAST (after 04 and 05), from this directory:  Rscript 06_summary_added.R
# =====================================================================
# Rscript writes spaces in --file= as "~+~"; decode them so paths with spaces work.
here <- dirname(gsub("~+~", " ", sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))
if (length(here) == 0 || here == "") here <- "."
source(file.path(here, "..", "..", "tools", "R", "chapter_kit.R"))
source(file.path(here, "numbers_def_added.R"))

nums <- collect_numbers_added(here)
write_numbers_json(nums, here, file = "numbers_added.json")
write_session_info(here, c("jsonlite"))

n <- nums; f3 <- function(v) sprintf("%.3f", v)
cat("\n########################  CHAPTER 19 ADDED BLOCK SUMMARY  ########################\n")
cat(sprintf("numbers_added.json: %d keys; sessionInfo.txt written\n", length(n)))
cat("true slope", n$tm_beta, "| lambda", f3(n$tm_lambda), "| plim OLS", f3(n$tm_plim_ols), "| plim IV corr", f3(n$tm_plim_ivc), "\n")
cat("OLS", f3(n$tm_ols_est), "(", f3(n$tm_ols_se), ") | IV", f3(n$tm_iv_est), "(", f3(n$tm_iv_se), ") | IV corr",
    f3(n$tm_ivc_est), "(", f3(n$tm_ivc_se), ")\n")
cat("lambda_hat", f3(n$tm_lamhat_est), "(delta se", f3(n$tm_lamhat_se), ") | first-stage F", sprintf("%.0f", n$tm_fs_F),
    "| cor(m1, m2)", f3(n$tm_fs_cor), "\n")
cat(sprintf("Monte Carlo (%d reps): OLS %.3f (%.3f) cover %.3f | IV %.3f (%.3f) cover %.3f | IV corr %.3f (%.3f) cover %.3f\n",
            n$tm_mc_reps, n$tm_mc_ols_mean, n$tm_mc_ols_mcse, n$tm_mc_ols_cover, n$tm_mc_iv_mean, n$tm_mc_iv_mcse,
            n$tm_mc_iv_cover, n$tm_mc_ivc_mean, n$tm_mc_ivc_mcse, n$tm_mc_ivc_cover))
cat("scripts 01 and 02: control error", f3(n$legacy_llm_err_control), "| treatment error", f3(n$legacy_llm_err_treatment), "\n")
