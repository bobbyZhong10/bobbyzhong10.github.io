# ==================================================================================================
# 21_did_event_studies / 14_summary_added.R  --  write numbers_added.json (collect_numbers19_added() from
#   numbers_def_added.R) and sessionInfo_added.txt for the chapter 21 additions. The old numbers.json,
#   numbers_cited.json and sessionInfo.txt are frozen and not touched.
# Seeds: none.
# ==================================================================================================
source("../../tools/R/chapter_kit.R")
source("numbers_def_added.R")
nums <- collect_numbers19_added()
write_numbers_json(nums, ".", file = "numbers_added.json")
# write_session_info() writes a file named sessionInfo.txt: write it in a temporary folder and copy it
# here as sessionInfo_added.txt. Every package the added scripts (10 to 14) and their tests attach or call.
tmp <- tempfile("si_"); dir.create(tmp)
write_session_info(tmp, c("data.table", "did", "BMisc", "DRDID", "PanelMatch", "parallel", "ggplot2", "svglite", "jsonlite"))
stopifnot(file.copy(file.path(tmp, "sessionInfo.txt"), "sessionInfo_added.txt", overwrite = TRUE))
unlink(tmp, recursive = TRUE)
cat(sprintf("numbers_added.json: %d numbers; sessionInfo_added.txt written\n", length(nums)))
