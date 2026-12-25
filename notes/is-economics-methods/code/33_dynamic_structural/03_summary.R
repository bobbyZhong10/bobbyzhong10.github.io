# ------------------------------------------------------------------
# 03_summary.R -- numbers.json and sessionInfo.txt for chapter 33.
# Run after 01_dgp_nfxp.R and 02_ccp_counterfactual_fig.R: numbers.json = collect_numbers33() (numbers_def.R),
# written by chapter_kit.R's write_numbers_json (full precision, keys sorted); sessionInfo.txt lists the
# packages the chapter's scripts and tests use. numbers_cited.json holds the numbers read in cited papers
# (source, year and page in the key) and is not written here.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("../../tools/R/chapter_kit.R")
source("numbers_def.R")

nums <- collect_numbers33(".")
write_numbers_json(nums, ".")
cat(sprintf("Saved numbers.json (%d numbers)\n", length(nums)))

# stats: optim, lm (01, 02); data.table: the panel (01, 02); svglite: figures (02); jsonlite: numbers.json
write_session_info(".", c("stats", "data.table", "svglite", "jsonlite"))
cat("Saved sessionInfo.txt\n")
