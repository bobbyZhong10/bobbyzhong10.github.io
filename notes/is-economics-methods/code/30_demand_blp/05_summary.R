# ------------------------------------------------------------------
# Chapter 30 - number registry: numbers.json = collect_numbers30() (numbers_def.R), written by chapter_kit.R's
# write_numbers_json (full precision, keys sorted). Run last, after 01 to 04, from this directory.
# ------------------------------------------------------------------
source("../../tools/R/chapter_kit.R")
source("numbers_def.R")

nums <- collect_numbers30(".")
write_numbers_json(nums, ".")
cat(sprintf("Saved numbers.json (%d numbers)\n", length(nums)))
