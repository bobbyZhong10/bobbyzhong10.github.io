# Run all Chapter 35 scripts in order (from this directory).
# Rscript writes spaces in --file= as "~+~"; decode them so paths with spaces work.
d <- dirname(normalizePath(gsub("~+~", " ", sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)))
for (f in c("01_dgp.R", "02_estimate.R", "03_figures.R", "04_summary.R"))
  system(paste("Rscript", shQuote(file.path(d, f))))
