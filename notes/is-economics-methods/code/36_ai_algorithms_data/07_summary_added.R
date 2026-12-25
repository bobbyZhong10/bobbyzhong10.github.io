# ------------------------------------------------------------------
# 07_summary_added.R -- the registered numbers of chapter 36 (numbers_added.json) and added/sessionInfo.txt.
# Run after 01, 02, 04, 05 and 06, whose result files it reads: numbers_added.json = collect_numbers_added()
# (numbers_def_added.R), written by chapter_kit.R's write_numbers_json with file = "numbers_added.json" (full
# precision, keys sorted). The session information goes to added/sessionInfo.txt. No result file or figure
# is written; the chapter has no numbers.json.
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

# stats: optimize, uniroot, quantile, sd in added_fns.R and 05 to 06; jsonlite: numbers_added.json (chapter_kit, tests)
dir.create("added", showWarnings = FALSE)
write_session_info("added", c("stats", "jsonlite"))
cat("Saved added/sessionInfo.txt\n")
