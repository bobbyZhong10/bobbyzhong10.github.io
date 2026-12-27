# =====================================================================
# 24_synthetic_control_factor_models / 12_summary_added.R
# Write numbers_added.json (collect_numbers_added() of numbers_def_added.R) and sessionInfo_added.txt for
# scripts 09 to 11 of chapter 24, and print a summary. numbers.json, numbers_cited.json and sessionInfo.txt
# belong to 08_summary.R and are not touched.
# Run LAST (after 09 to 11), from this directory:  Rscript 12_summary_added.R.  Seeds: none.
# =====================================================================
source("../../tools/R/chapter_kit.R")
source("numbers_def_added.R")
nums <- collect_numbers_added()
write_numbers_json(nums, ".", file = "numbers_added.json")
# write_session_info() writes a file named sessionInfo.txt: write it in a temporary folder and copy it here.
# 09 sources sc_fns.R, which calls quadprog through :: only.
tmp <- tempfile("si_"); dir.create(tmp)
write_session_info(tmp, c("parallel", "ggplot2", "svglite", "patchwork", "jsonlite", "quadprog"))
stopifnot(file.copy(file.path(tmp, "sessionInfo.txt"), "sessionInfo_added.txt", overwrite = TRUE))
unlink(tmp, recursive = TRUE)
n <- nums; f2 <- function(k) sprintf("%.2f", n[[k]])
cat(sprintf("numbers_added.json: %d keys; sessionInfo_added.txt written\n", length(n)))
for (w in c("spread", "shared"))
  cat(sprintf("%-7s CAR[-1,1]: market model %s (cross-sectional se %s, portfolio se %s, exact sd %s) | adjusted %s | constant mean %s | raw %s | truth %s\n", w,
              f2(paste0("s5_", w, "_est_market")), f2(paste0("s5_", w, "_se_market")), f2(paste0("s5_", w, "_se_ts")), f2(paste0("s5_", w, "_sdx_market")),
              f2(paste0("s5_", w, "_est_adjusted")), f2(paste0("s5_", w, "_est_mean")), f2(paste0("s5_", w, "_raw")), f2("s5_tau")))
ts <- c("cs", "patell", "bmp", "rank", "ts", "kp", "rank_ts")
cat("rejection rates at 5% under no effect,", format(n$s5_mc_reps, big.mark = ",", scientific = FALSE), "replications\n")
print(sapply(c(spread = "spread", variance = "variance", shared = "shared"), function(w) sapply(setNames(ts, ts), function(t) round(n[[paste0("s5_mc_", w, "_rej_", t)]], 4))))
