# ------------------------------------------------------------------
# 09_summary_added.R -- numbers_added.json and added/sessionInfo.txt for the C0 extension of chapter 4.
# Run after 08_c0_extension.R: numbers_added.json = collect_numbers04_added() (numbers_def_added.R), written by
# chapter_kit.R's write_numbers_json with file = "numbers_added.json" (full precision, keys sorted). The session
# information goes to added/sessionInfo.txt; the chapter's numbers.json and sessionInfo.txt are not touched.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("../../tools/R/chapter_kit.R")
source("numbers_def_added.R")

nums <- collect_numbers04_added(".")
write_numbers_json(nums, ".", file = "numbers_added.json")
cat(sprintf("Saved numbers_added.json (%d numbers)\n", length(nums)))

# stats: uniroot, optimize, integrate (c0x_fns.R, 08, tests); numDeriv: grad (tests/test_c0x_fns.R);
# jsonlite: numbers_added.json (chapter_kit, tests)
dir.create("added", showWarnings = FALSE)
write_session_info("added", c("stats", "numDeriv", "jsonlite"))
cat("Saved added/sessionInfo.txt\n")
