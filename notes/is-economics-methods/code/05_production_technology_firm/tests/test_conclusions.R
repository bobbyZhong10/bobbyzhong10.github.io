# ------------------------------------------------------------------
# tests/test_conclusions.R -- the chapter's qualitative conclusions for blocks F1, F2 and F3, with direction.
# Run from the chapter code directory (tests/run_tests.R does this; covers() comes from chapter_kit.R).
# The first block is the Task 12 brief's, with the names elas_it and elas_it_longrun (Ruling C11: the brief's
# theta_it and theta_it_longrun); added checks follow the marked line.
# ------------------------------------------------------------------
tr <- readRDS("truth36.rds"); pr <- readRDS("res_prod.rds"); hd <- readRDS("res_hedonic.rds"); mv <- readRDS("res_value.rds"); b <- pr$diff$b_it
stopifnot(pr$levels$b_it > 2 * tr$share_it)                                            # the puzzle of section 1: the levels OLS coefficient is several times the factor share
stopifnot(abs(b[["1"]] - tr$elas_it) < abs(pr$levels$b_it - tr$elas_it))               # the one-year difference is closer to the direct elasticity
stopifnot(all(diff(b[c("1", "3", "5", "7")]) > 0))                                     # the coefficient rises with the length of the difference
stopifnot(covers(c(tr$elas_it, tr$elas_it_longrun), b[["7"]]))                         # the seven-year difference lies between the direct and the long-run total elasticity
stopifnot(covers(pr$cf$range, tr$cf_target), !covers(pr$levels_c$range, tr$cf_target)) # the control function recovers its target; the levels OLS on the same data does not
stopifnot(pr$cf$reps >= 200, pr$diff$reps >= 200)
stopifnot(abs(hd$adj_decline) > abs(hd$matched_decline), covers(hd$adj_ci, tr$price_decline))
stopifnot(abs(sum(hd$ga$contrib) + hd$ga$residual - hd$ga$dy) < 1e-10, hd$ga$it_contrib_hedonic > hd$ga$it_contrib_unadjusted)
stopifnot(mv$b_it > 3, abs(mv$oracle_b_it - 1) < abs(mv$b_it - 1))                     # the market-value "iceberg"; with organisation capital included the coefficient returns near 1

## ---- added checks --------------------------------------------------------------------------
# the replication distributions agree with the single-sample conclusions (no conclusion rests on one draw)
stopifnot(pr$levels$range[1] > 2 * tr$share_it)                                        # the puzzle holds in 97.5% of replications
stopifnot(all(diff(sapply(c("1", "3", "5", "7"), function(l) pr$diff$mean[[l]])) > 0))  # rise with length, replication means
stopifnot(covers(c(tr$elas_it, tr$elas_it_longrun), pr$diff$range[["7"]]))             # whole 7-year range inside the two targets
stopifnot(pr$diff$share_increasing >= 0.95)                                            # b(1) < b(3) < b(5) < b(7) in at least 95% of replications
stopifnot(pr$levels_c$range[1] > tr$cf_target, pr$cf$cover_share >= 0.90)              # levels OLS on F1c is above the target in 97.5% of replications
stopifnot(hd$mc$adj_range[2] < hd$mc$matched_range[1])                                 # hedonic falls faster than matched-model in 95% of replications
stopifnot(hd$mc$ci_cover_share >= 0.90, hd$mc$reps >= 200, mv$mc$reps >= 200, pr$levels$reps >= 200)
stopifnot(mv$mc$range[1] > 3, covers(mv$mc$oracle_range, 1))
# growth accounting identities under both deflators
stopifnot(abs(sum(hd$ga$contrib_unadjusted) + hd$ga$residual_unadjusted - hd$ga$dy) < 1e-10,
          abs(hd$ga$contrib[["IT"]] - hd$ga$it_contrib_hedonic) < 1e-15,
          abs(hd$ga$contrib_unadjusted[["IT"]] - hd$ga$it_contrib_unadjusted) < 1e-15,
          hd$ga$residual < hd$ga$residual_unadjusted)

## ---- fix round 1 (written before the code it tests) -------------------------------------------
dl <- pr$decomp
# F1 levels: exact Frisch-Waugh split of the IT coefficient; organisation capital is the larger omitted part
stopifnot(abs(dl$levels$direct + dl$levels$org + dl$levels$prod + dl$levels$noise - pr$levels$b_it) < 1e-10,
          abs(dl$levels$direct - tr$elas_it) < 1e-15,
          dl$levels_mc$org > dl$levels_mc$prod, dl$levels_mc$prod > 0)
# F1 differences: exact split at every length; the organisation part rises with length; productivity adds
# nothing at one year and something at seven
for (l in c("1", "3", "5", "7")) stopifnot(abs(tr$elas_it + dl$diff$org[[l]] + dl$diff$prod[[l]] + dl$diff$noise[[l]] - b[[l]]) < 1e-10)
stopifnot(all(diff(unlist(dl$diff_mc$org[c("1", "3", "5", "7")])) > 0),
          abs(dl$diff_mc$prod[["1"]]) < 0.005, dl$diff_mc$prod[["7"]] > 0,
          abs(dl$rise_share_org + dl$rise_share_prod + dl$rise_share_noise - 1) < 1e-10)
# the control function on the main panel does not recover the direct elasticity (organisation capital remains)
stopifnot(pr$cf_main$reps >= 200, pr$cf_main$range[1] > tr$cf_target)
# measurement-error variant (report only): attenuation by construction -- every replication mean is below the
# true 0.05, rises with the length of the difference, and is lower for the larger error at every length
me <- pr$me
stopifnot(me$reps >= 200)
for (s in names(me$mean)) stopifnot(all(unlist(me$mean[[s]]) < tr$elas_it), all(diff(unlist(me$mean[[s]][c("1", "3", "5", "7")])) > 0))
stopifnot(all(unlist(me$mean[[2]]) < unlist(me$mean[[1]])), me$sd_me[2] > me$sd_me[1])
# F3: the DGP-implied coefficient on the registered stocks is inside the conditional range; the unconditional
# Monte Carlo redraws the panel too
stopifnot(mv$implied_b_it > 3, covers(mv$mc$range, mv$implied_b_it), mv$uncond$reps >= 200,
          covers(mv$uncond$range, mv$b_it), covers(mv$mc$oracle_range, 1))
# F2 (redesigned): entrants are cheaper per unit of quality than continuing models; the matched-model index falls
# at the incumbents' rate, which the simulation range covers
stopifnot(hd$resid_entrants < 0, hd$resid_continuing > 0, covers(hd$mc$matched_range, tr$matched_expected),
          tr$matched_expected > tr$price_decline)

## ---- fix round 2 (Ruling (F2, second); written before the code it tests) ------------------------
# "hedonic" (hd$adj_decline, hd$adj_ci) is now the brief's regression on models in their year of entry; the brief's
# assertions above keep their meaning. The ladder of indexes on the registered sample, most negative first:
# entrant hedonic < all-model hedonic < matched model < unit value
stopifnot(hd$unit_value_change > hd$matched_decline,                                    # the unadjusted index falls less than the matched-model index
          hd$all$adj_decline > hd$adj_decline, hd$all$adj_decline < hd$matched_decline)  # all-model hedonic strictly between
# vintage premium as residuals of the ALL-model regression: entrants below, continuing models above
stopifnot(hd$resid_entrants < 0, hd$resid_continuing > 0)
# the same ladder in the replication means; the entrant regression's interval coverage; growth-accounting ladder
stopifnot(hd$mc$adj$mean < hd$mc$all$mean, hd$mc$all$mean < hd$mc$matched$mean, hd$mc$matched$mean < hd$mc$unit$mean,
          hd$mc$ci_cover_share >= 0.90, hd$ga$it_contrib_unadjusted > hd$ga$it_contrib_unitvalue,
          covers(hd$mc$age$range, tr$price_decline))                                     # all-model with age (report only) recovers the truth
