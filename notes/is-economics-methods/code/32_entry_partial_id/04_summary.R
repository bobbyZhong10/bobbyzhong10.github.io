# ============================================================
# Chapter 32 - number registry: writes numbers.json, the printed numbers of the chapter, from the
# stored results dgp.rds (script 01) and ct.rds (script 02). Nothing is simulated here.
# Run after scripts 01 and 02, from this folder:  Rscript 04_summary.R
# ============================================================
source("numbers_def.R")
nums <- collect_numbers32()
jsonlite::write_json(nums, "numbers.json", auto_unbox = TRUE, digits = NA, pretty = TRUE)
cat("wrote numbers.json:", length(unlist(nums)), "numbers\n")
