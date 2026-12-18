# ------------------------------------------------------------------
# 09_summary_added.R -- numbers_added.json and added/sessionInfo.txt for block V5 of chapter 3.
# Run after 08_discrimination.R: numbers_added.json = collect_numbers03_added() (numbers_def_added.R), written by
# chapter_kit.R's write_numbers_json with file = "numbers_added.json" (full precision, keys sorted). The session
# information goes to added/sessionInfo.txt; the chapter's numbers.json and sessionInfo.txt are not touched.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("../../tools/R/chapter_kit.R")
source("numbers_def_added.R")

nums <- collect_numbers03_added(".")
write_numbers_json(nums, ".", file = "numbers_added.json")
cat(sprintf("Saved numbers_added.json (%d numbers)\n", length(nums)))

# stats: dnorm, pnorm, integrate (disc_fns.R); jsonlite: numbers_added.json (chapter_kit, tests)
dir.create("added", showWarnings = FALSE)
write_session_info("added", c("stats", "jsonlite"))
cat("Saved added/sessionInfo.txt\n")
