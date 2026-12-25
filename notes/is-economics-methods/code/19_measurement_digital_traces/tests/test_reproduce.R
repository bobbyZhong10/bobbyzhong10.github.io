# tests/test_reproduce.R
# The numbers that chapter 19 prints from scripts 01 and 02, read from lyra_results.rds and
# lyra_labels.rds, against the printed values (difference < 5e-4).
# Run from the code directory:  Rscript tests/test_reproduce.R
out <- readRDS("lyra_results.rds")
stopifnot(abs(out$treatment[1] - 0.419) < 5e-4, abs(out$se[1] - 0.012) < 5e-4,   # oracle
          abs(out$treatment[2] - 0.724) < 5e-4, abs(out$se[2] - 0.014) < 5e-4,   # naive LLM label
          abs(out$treatment[3] - 0.422) < 5e-4, abs(out$se[3] - 0.047) < 5e-4,   # gold only
          abs(out$treatment[4] - 0.418) < 5e-4, abs(out$se[4] - 0.033) < 5e-4)   # PPI rectified
# mean LLM label error by arm: 01_dgp.R prints it and stores no summary, so recomputed
dat <- readRDS("lyra_labels.rds")
err <- dat$llm_satisfaction - dat$true_satisfaction
stopifnot(abs(mean(err[dat$treatment == 0]) - 0.038) < 5e-4, abs(mean(err[dat$treatment == 1]) - 0.251) < 5e-4)
# the same means over the audited conversations, and the share of conversations logged
g <- dat$gold == 1
stopifnot(abs(mean(err[g & dat$treatment == 0]) - 0.056) < 5e-4, abs(mean(err[g & dat$treatment == 1]) - 0.274) < 5e-4,
          abs(mean(dat$logged) - 0.242) < 5e-4)
cat("test_reproduce: OK\n")
