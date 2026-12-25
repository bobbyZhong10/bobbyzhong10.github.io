# ------------------------------------------------------------------
# 08_summary.R -- numbers.json and sessionInfo.txt for chapter 6.
# Run LAST, after 01 to 07: numbers.json = collect_numbers() (numbers_def.R: the Linnet data and blocks N0 to N4),
# written by chapter_kit.R's write_numbers_json (full precision, keys sorted); sessionInfo.txt lists every package the
# chapter's scripts and tests use.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("../../tools/R/chapter_kit.R")
source("numbers_def.R")

nums <- collect_numbers(".")
write_numbers_json(nums, ".")
cat(sprintf("Saved numbers.json (%d numbers)\n", length(nums)))

# stats: lm.fit, quantile, cor, rbinom, optimize (network_fns.R, 01 to 06, tests); igraph: sample_smallworld,
# sample_gnm, make_lattice, mean_distance, transitivity (02, 03, 04, tests); ggplot2 + svglite: figures (07);
# jsonlite: numbers.json (chapter_kit, tests); numDeriv: tests/test_fns.R
write_session_info(".", c("stats", "igraph", "ggplot2", "svglite", "jsonlite", "numDeriv"))
cat("Saved sessionInfo.txt\n")
