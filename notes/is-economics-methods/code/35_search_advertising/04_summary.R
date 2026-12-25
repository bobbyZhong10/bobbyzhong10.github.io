# ------------------------------------------------------------------
# 04_summary.R -- write numbers.json, the registry of the numbers of
# Chapter 35: collect_numbers35() of numbers_def.R at full precision, keys
# sorted; and sessionInfo.txt, the versions of R and of the packages that the
# scripts use. Run after 01_dgp.R and 02_estimate.R.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("../../tools/R/chapter_kit.R")
source("numbers_def.R")
nums <- collect_numbers35(".")
write_numbers_json(nums, ".")
cat(sprintf("Saved numbers.json (%d numbers)\n", length(nums)))
write_session_info(".", c("data.table", "survival", "ggplot2", "svglite", "jsonlite"))
