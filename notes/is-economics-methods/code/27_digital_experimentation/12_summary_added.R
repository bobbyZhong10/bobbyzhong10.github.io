# =====================================================================
# 27_digital_experimentation / 12_summary_added.R
# Write the number registry and the session record of scripts 07 to 11, and print a summary:
#   numbers_added.json  write_numbers_json(collect_numbers_added(), ".", file = "numbers_added.json")
#   sessionInfo.txt     write_session_info() after attaching every package that 07 to 11 and the tests use
# Run LAST (after 07 to 11), from this directory:  Rscript 12_summary_added.R
# =====================================================================
# Rscript writes spaces in --file= as "~+~"; decode them so paths with spaces work.
here <- dirname(gsub("~+~", " ", sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))
if (length(here) == 0 || here == "") here <- "."
source(file.path(here, "..", "..", "tools", "R", "chapter_kit.R"))
source(file.path(here, "numbers_def_added.R"))

nums <- collect_numbers_added(here)
write_numbers_json(nums, here, file = "numbers_added.json")
write_session_info(here, c("jsonlite", "estimatr", "ivreg", "sandwich"))

n <- nums; f3 <- function(v) sprintf("%.3f", v); f4 <- function(v) sprintf("%.4f", v)
cat("\n######################  CHAPTER 27 SUMMARY, SCRIPTS 07 TO 10  ######################\n")
cat(sprintf("numbers_added.json: %d keys; sessionInfo.txt written\n", length(n)))
cat("rerandomization: p_a", f3(n$rr_pa), "acceptance", f4(n$rr_acc_rate), "| covariate ratio", f4(n$rr_var_ratio_x), "theory",
    f4(n$rr_var_ratio_x_theory), "| outcome ratio", f4(n$rr_var_ratio_y), "theory", f4(n$rr_var_ratio_y_theory),
    "| coverage Neyman", f3(n$rr_cover_neyman_rate), "RI", f3(n$rr_cover_ri_rate), "\n")
cat("failure case: acceptance", f4(n$rr_fail_acc_rate), "| x1 ratio", f4(n$rr_fail_var_ratio_x1), "v_a", f4(n$rr_fail_va), "\n")
cat("stratification / adjustment, ratio to DIM: stratified", f3(n$st_var_ratio), "post-strat", f3(n$st_var_ratio_poststrat),
    "Lin", f3(n$adj_var_ratio_lin), "CUPED", f3(n$adj_var_ratio_cuped), "Lin all", f3(n$adj_var_ratio_linall),
    "| Lin-CUPED gap", sprintf("%.1e", n$adj_lin_cuped_gap), "\n")
cat("non-compliance: ITT", f4(n$nc_itt_est), "FS", f4(n$nc_fs_est), "Wald", f4(n$nc_cace_est), "(", f4(n$nc_cace_se), ") truth",
    f4(n$nc_truth_cace), "| MC PP", f3(n$nc_mc_pp_mean), "AT", f3(n$nc_mc_at_mean), "\n")
cat("stratified RI: p within", f4(n$ri_run_p_within), "across", f4(n$ri_run_p_across), "| size within", f3(n$ri_size_within_rate),
    "across (DIM)", f3(n$ri_size_across_dim_rate), "\n")
