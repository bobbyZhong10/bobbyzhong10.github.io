# ------------------------------------------------------------------
# 06_summary_experiment.R -- the registered numbers of the choice experiment of chapter 29 (numbers_experiment.json).
# Run after 05_choice_experiment.R, whose result file it reads: numbers_experiment.json = collect_experiment29()
# (numbers_def_experiment.R), written by write_numbers_json() of chapter_kit.R (full precision, keys sorted). Nothing is
# estimated here. numbers.json, the registry of the other sections, is written by 04_summary.R and is not touched.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("../../tools/R/chapter_kit.R")
source("numbers_def_experiment.R")

nums <- collect_experiment29(".")
write_numbers_json(nums, ".", file = "numbers_experiment.json")
cat(sprintf("Saved numbers_experiment.json (%d numbers)\n", length(nums)))
