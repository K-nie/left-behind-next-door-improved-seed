# Supplementary tables S53-S56 as CSV files, from 48 and 49. Run after 48 and 49: Rscript code/R/50_supp_tables_more.R
suppressPackageStartupMessages(library(dplyr))
tb <- function(f) read.csv(file.path("output/tables", paste0(f, ".csv")))
od <- "submission/supplementary_tables"
sig <- function(d) { d[] <- lapply(d, function(v) if (is.numeric(v) && any(abs(v - round(v)) > 1e-9, na.rm = TRUE)) signif(v, 4) else v); d }
out <- function(d, f) write.csv(sig(d), file.path(od, f), row.names = FALSE, na = "")
tr <- c(D = "Improved seed", Dfem = "Improved seed x women's unit", Dpoor = "Improved seed x poorest 40%", Dw = "Improved seed x survey weight")
a <- tb("yield_area_checks"); w <- tb("yield_weight_test"); cr <- tb("yield_by_crop"); lc <- tb("yield_lag1_coverage")
out(bind_rows(transmute(a, Check = check, Term = unname(tr[term]), `Estimate (log points)` = est, SE = se, p = p, Units = units, `Switching units` = switching_units),
              transmute(w, Check = "DuMouchel-Duncan test of survey weights", Term = unname(tr[term]), `Estimate (log points)` = est, SE = se, p = p, Units = units, `Switching units` = switching_units)),
    "Table_S53a_yield_area_and_weights.csv")
out(transmute(cr, Crop = tools::toTitleCase(tolower(crop)), `Gain (log points)` = est, SE = se, p = p, Units = units, `Switching units` = switching_units), "Table_S53b_yield_by_crop.csv")
out(transmute(lc, Country = country, Joiners = joiners, `Seen in the next wave` = seen_next_wave, `Still improved in the next wave` = stayed_improved), "Table_S53c_yield_lag1_coverage.csv")
ic <- tb("village_icc_linear")
out(transmute(ic, Sample = sample, `Share of variance between EAs (linear)` = icc, Plots = plots, EAs = eas), "Table_S54_village_share_linear.csv")
by <- tb("dna_pooled_bayes"); cw <- tb("eth_dna_calibrated_weights")
gl <- c(poor = "Poorest 40%", female = "Women", poorest40 = "Poorest 40%", female_mgr = "Female manager")
ml <- c("DNA" = "DNA", "Self-report" = "Farmer report", "Self-report minus DNA" = "Farmer report minus DNA", "Farmer report" = "Farmer report")
out(transmute(by, Group = unname(gl[group]), Measure = unname(ml[measure]), `Posterior mean (pp)` = 100 * mean, `95% lower` = 100 * lo, `95% upper` = 100 * hi,
              `Posterior median of tau (pp)` = 100 * tau_median), "Table_S55a_dna_pooled_bayes.csv")
out(transmute(cw, Group = unname(gl[group]), Measure = unname(ml[measure]), `Gap (pp)` = 100 * estimate, `95% lower` = 100 * lo, `95% upper` = 100 * hi, Plots = n, EAs = eas),
    "Table_S55b_ethiopia_dna_calibrated_weights.csv")
tj <- tb("tanzania_2019_joint_gaps"); ts <- tb("tanzania_2019_joint_shares")
out(transmute(ts, `Plot decision-makers` = type, Plots = plots, `Share with improved seed` = improved), "Table_S56a_tanzania_2019_decision_makers.csv")
out(transmute(tj, Model = model, `Plot decision-makers (against one man)` = term, `Gap (pp)` = 100 * est, `95% lower` = 100 * lo, `95% upper` = 100 * hi, p = p, Plots = plots, EAs = eas),
    "Table_S56b_tanzania_2019_decision_maker_gaps.csv")
