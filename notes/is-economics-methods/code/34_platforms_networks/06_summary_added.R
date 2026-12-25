# ------------------------------------------------------------------
# 06_summary_added.R -- numbers_added.json and added/sessionInfo.txt for the duopoly block of chapter 34 (2.3),
# the tipping illustration (2.2) and the state-dependence example (sections 1, 3, 4 and 6).
# Run after 01_dgp.R, 02_estimate.R, 03_figures.R, 04_twosided.R and 05_twosided_duopoly.R: numbers_added.json = collect_numbers_added() (numbers_def_added.R), written by
# chapter_kit.R's write_numbers_json with file = "numbers_added.json" (full precision, keys sorted). The session
# information goes to added/sessionInfo.txt. The chapter has no numbers.json, and no result
# file or figure is written.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("../../tools/R/chapter_kit.R")
source("numbers_def_added.R")

nums <- collect_numbers_added(".")
write_numbers_json(nums, ".", file = "numbers_added.json")
cat(sprintf("Saved numbers_added.json (%d numbers)\n", length(nums)))

# stats: optim, integrate (duopoly_fns.R, 01_dgp.R); nleqslv: FOC solves and polishes; jsonlite: numbers_added.json;
# data.table: the panel (01_dgp.R); lme4: glmer, sandwich: vcovCL (02_estimate.R)
dir.create("added", showWarnings = FALSE)
write_session_info("added", c("stats", "nleqslv", "jsonlite", "data.table", "lme4", "sandwich"))
cat("Saved added/sessionInfo.txt\n")
