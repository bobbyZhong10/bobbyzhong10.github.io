# ============================================================================
# 11_summary_added.R  —  write numbers_added.json (collect_numbers_added() from
#   numbers_def_added.R) and sessionInfo.txt for chapter 17. The chapter has no
#   numbers.json: numbers_added.json is its registry.
# Seeds: none.
# ============================================================================
source("../../tools/R/chapter_kit.R")
source("numbers_def_added.R")
nums <- collect_numbers_added()
write_numbers_json(nums, ".", file = "numbers_added.json")
# every package that scripts 07 to 12 and the tests attach or call
write_session_info(".", c("MatchIt", "ebal", "sandwich", "ggplot2", "svglite", "jsonlite", "Matching", "rgenoud"))
cat(sprintf("numbers_added.json: %d numbers; sessionInfo.txt written\n", length(nums)))
