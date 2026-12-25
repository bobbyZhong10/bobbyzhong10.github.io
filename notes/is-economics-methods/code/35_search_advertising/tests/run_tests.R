# ------------------------------------------------------------------
# tests/run_tests.R -- run every test of Chapter 35.
#
#   Rscript tests/run_tests.R      (from the chapter's code directory)
#
# The script moves to the code directory itself, so it also works when called
# with a full path. Each test file is a sequence of stopifnot() calls and
# passes when it runs to the end. The runner prints PASS or FAIL per file and
# exits with status 1 when a file fails or is missing. test_reproduce.R runs
# 01_dgp.R and 02_estimate.R again and takes about a minute.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE)))))
})
source("../../tools/R/chapter_kit.R")

known <- c("test_expected_moments.R", "test_smm_se.R", "test_conclusions.R", "test_numbers_fresh.R", "test_reproduce.R")
found <- sort(list.files("tests", pattern = "^test_.*\\.R$"))
files <- c(intersect(known, found), setdiff(found, known))
missing <- setdiff(known, found)

ok <- setNames(logical(length(files)), files)
for (tf in files) {
  t0 <- proc.time()[["elapsed"]]
  res <- tryCatch({
    source(file.path("tests", tf), local = new.env(parent = globalenv()))
    NULL
  }, error = function(e) conditionMessage(e))
  ok[[tf]] <- is.null(res)
  cat(sprintf("%-28s %s  (%.1f s)%s\n", tf, if (ok[[tf]]) "PASS" else "FAIL",
              proc.time()[["elapsed"]] - t0, if (ok[[tf]]) "" else paste0("\n    ", res)))
}
for (m in missing) cat(sprintf("%-28s MISSING\n", m))
cat(sprintf("%d of %d test files passed\n", sum(ok), length(known) + length(setdiff(found, known))))
if (!all(ok) || length(missing)) quit(status = 1)
