# ==================================================================================================
# 26_causal_ml_dml / 11_summary_added.R  --  write numbers_added.json (collect_numbers24_added() from
#   numbers_def_added.R) and sessionInfo.txt (R 4.6.1) for the Task 35 additions. Chapter 26 has no
#   numbers.json and no earlier sessionInfo.txt: its old numbers live only in the stored .rds (R 4.5.3, G27).
# Seeds: none.
# ==================================================================================================
source("../../tools/R/chapter_kit.R")
source("numbers_def_added.R")
nums <- collect_numbers24_added()
write_numbers_json(nums, ".", file = "numbers_added.json")
# every package the added scripts (07 to 11) and their tests attach or call
write_session_info(".", c("ranger", "xgboost", "glmnet", "SuperLearner", "nnls", "DRDID", "DoubleML", "mlr3",
                          "mlr3learners", "sandwich", "parallel", "ggplot2", "svglite", "jsonlite"))
cat(sprintf("numbers_added.json: %d numbers; sessionInfo.txt written (%s)\n", length(nums), R.version.string))
