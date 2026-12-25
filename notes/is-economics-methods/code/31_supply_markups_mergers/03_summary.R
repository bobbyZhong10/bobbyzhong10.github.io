# ------------------------------------------------------------------
# 03_summary.R -- write numbers.json, the registry of the computed numbers that chapter 31 prints:
# collect_numbers31() (numbers_def.R), written at full precision by write_numbers_json() of chapter_kit.R.
# Run after 01_merger.R and 02_conduct_welfare_fig.R, from this directory:  Rscript 03_summary.R
# ------------------------------------------------------------------
source("../../tools/R/chapter_kit.R")
source("numbers_def.R")
nums <- collect_numbers31()
write_numbers_json(nums, ".")
cat(sprintf("Saved numbers.json (%d numbers)\n", length(nums)))
