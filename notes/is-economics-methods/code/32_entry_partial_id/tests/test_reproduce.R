# tests/test_reproduce.R
# The stored results are what the scripts produce. Script 01 is run in full in a temporary folder.
# Script 02 is run up to the two simulated likelihoods, which take one million draws per market: the
# number of equilibria, the criterion and the estimated sets are reproduced here, the likelihoods and
# the Monte Carlo over new data sets are not.
# Run from the code directory:  Rscript tests/test_reproduce.R
s01 <- normalizePath("01_dgp_bresnahan_reiss.R"); s02 <- normalizePath("02_multiplicity_ciliberto_tamer.R")
D <- readRDS("dgp.rds"); CT <- readRDS("ct.rds")
same <- function(a, b) isTRUE(all.equal(a, b, tolerance = 1e-10, check.attributes = FALSE))
tmp <- tempfile("ch32_"); dir.create(tmp); old <- setwd(tmp)

## ---- script 01 ----
invisible(capture.output(source(s01, local = new.env(parent = globalenv()))))
D1 <- readRDS("dgp.rds")
stopifnot(setequal(names(D1), names(D)))
for (k in names(D)) if (!same(D1[[k]], D[[k]])) stop("dgp.rds: ", k, " differs from the output of script 01")

## ---- script 02, every statement before the one that sets the draws of the likelihoods ----
ex <- parse(s02)
stop_at <- which(vapply(ex, function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("S_nll")), logical(1)))
stopifnot(length(stop_at) == 1L)
env <- new.env(parent = globalenv())
invisible(capture.output(for (i in seq_len(stop_at - 1L)) eval(ex[[i]], env)))
for (k in c("mult", "freq", "grid", "Q", "S", "tol", "inset", "inset05"))
  if (!same(env[[k]], CT[[k]])) stop("ct.rds: ", k, " differs from the output of script 02")

setwd(old); unlink(tmp, recursive = TRUE)
cat("test_reproduce: OK\n")
