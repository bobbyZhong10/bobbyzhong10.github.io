# ------------------------------------------------------------------
# 04_summary.R -- the registered numbers of chapter 29 (numbers.json).
# Run after 01, 02 and 03, whose result files it reads: numbers.json = collect_numbers29() (numbers_def.R),
# written by write_numbers_json() of chapter_kit.R (full precision, keys sorted). Nothing is estimated or drawn
# here, and no result file or figure is written. Numbers read in papers are in numbers_cited.json.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("../../tools/R/chapter_kit.R")
source("numbers_def.R")

nums <- collect_numbers29(".")
write_numbers_json(nums, ".")
cat(sprintf("Saved numbers.json (%d numbers)\n", length(nums)))
