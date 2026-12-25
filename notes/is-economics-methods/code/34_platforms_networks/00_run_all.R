# Run scripts 01 to 04 of Chapter 34 (03 last: it draws the results of 02); 00_run_added.R runs 05, 06 and the tests.
# Rscript writes spaces in --file= as "~+~"; decode them so paths with spaces work.
d <- dirname(normalizePath(gsub("~+~", " ", sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)))
setwd(d)
for (f in c("01_dgp.R", "02_estimate.R", "04_twosided.R", "03_figures.R"))
  system2("Rscript", f)
