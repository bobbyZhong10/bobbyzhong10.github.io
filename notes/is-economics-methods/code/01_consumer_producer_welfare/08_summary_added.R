# ------------------------------------------------------------------
# 08_summary_added.R -- numbers_added.json and added/sessionInfo.txt for block W4 of chapter 1.
# Run after 07_behavioral.R: numbers_added.json = collect_numbers01_added() (numbers_def_added.R), written by
# chapter_kit.R's write_numbers_json with file = "numbers_added.json" (full precision, keys sorted). The session
# information goes to added/sessionInfo.txt; the chapter's numbers.json and sessionInfo.txt are not touched.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("../../tools/R/chapter_kit.R")
source("numbers_def_added.R")

nums <- collect_numbers01_added(".")
write_numbers_json(nums, ".", file = "numbers_added.json")
cat(sprintf("Saved numbers_added.json (%d numbers)\n", length(nums)))

# stats: base functions of behavioral_fns.R and 07_behavioral.R; jsonlite: numbers_added.json (chapter_kit, tests)
dir.create("added", showWarnings = FALSE)
write_session_info("added", c("stats", "jsonlite"))
cat("Saved added/sessionInfo.txt\n")
