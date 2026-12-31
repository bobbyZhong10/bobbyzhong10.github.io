# =====================================================================
# 28_interference_marketplace_experiments / 12_summary_surrogate.R
# Write the number registry of 09_surrogate.R and print a summary:
#   numbers_surrogate.json  write_numbers_json(collect_numbers_surrogate(), ".", file = "numbers_surrogate.json")
# numbers.json and sessionInfo.txt belong to 08_summary.R and are not touched (09 to 12 use base R and jsonlite only).
# Seeds: none.  Run after 09, from this directory:  Rscript 12_summary_surrogate.R
# =====================================================================
source("../../tools/R/chapter_kit.R")
source("numbers_def_surrogate.R")
n <- collect_numbers_surrogate(".")
write_numbers_json(n, ".", file = "numbers_surrogate.json")
f2 <- function(key) sprintf("%.2f", n[[key]])
cat(sprintf("numbers_surrogate.json: %d keys\n", length(n)))
for (k in 1:4) {
  p <- paste0("sur_case", k, "_")
  cat(sprintf("case %d: truth %s | bias (sd) index on spend %s (%s), on spend and satisfaction %s (%s), corrected 0 (%s), twelve weeks 0 (%s)\n", k, f2(paste0(p, "truth")),
              f2(paste0(p, "w1_bias")), f2(paste0(p, "w1_sd")), f2(paste0(p, "w12_bias")), f2(paste0(p, "w12_sd")), f2(paste0(p, "w1_sd_corrected")), f2(paste0(p, "sd_direct"))))
}
