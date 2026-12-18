# ------------------------------------------------------------------
# 07_summary_added.R -- numbers_added.json and added/sessionInfo.txt for the chapter-36 insertions (Task 54).
# Run after 05_hand_examples.R and 06_algo_sync.R: numbers_added.json = collect_numbers34_added()
# (numbers_def_added.R), written by chapter_kit.R's write_numbers_json with file = "numbers_added.json" (full
# precision, keys sorted). The session information goes to added/sessionInfo.txt. The chapter's old files
# (scripts 00 to 04, res26_*.rds, its figures) are not touched; the chapter has no numbers.json.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("../../tools/R/chapter_kit.R")
source("numbers_def_added.R")

nums <- collect_numbers34_added(".")
write_numbers_json(nums, ".", file = "numbers_added.json")
cat(sprintf("Saved numbers_added.json (%d numbers)\n", length(nums)))

# stats: optimize, uniroot, quantile, sd in added_fns.R and 05 to 06; jsonlite: numbers_added.json (chapter_kit, tests)
dir.create("added", showWarnings = FALSE)
write_session_info("added", c("stats", "jsonlite"))
cat("Saved added/sessionInfo.txt\n")
