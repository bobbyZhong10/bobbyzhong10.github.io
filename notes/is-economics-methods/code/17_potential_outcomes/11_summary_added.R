# ============================================================================
# 11_summary_added.R  —  write numbers_added.json (collect_numbers15_added() from
#   numbers_def_added.R) and sessionInfo.txt for the chapter 17 additions. An inserted
#   chapter keeps no numbers.json; the old numbers stay in the frozen .rds files.
# Seeds: none.
# ============================================================================
source("../../tools/R/chapter_kit.R")
source("numbers_def_added.R")
nums <- collect_numbers15_added()
write_numbers_json(nums, ".", file = "numbers_added.json")
# every package the added scripts (07 to 11) and their tests attach or call
write_session_info(".", c("MatchIt", "ebal", "sandwich", "ggplot2", "svglite", "jsonlite", "Matching", "rgenoud"))
cat(sprintf("numbers_added.json: %d numbers; sessionInfo.txt written\n", length(nums)))
