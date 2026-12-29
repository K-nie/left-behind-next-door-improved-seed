# Supplementary tables S42-S46 (S47-S53 are written by 47_supp_tables_rev.R) as CSV files: Ethiopian three-crop DNA gaps, pooled DNA gaps, and the within-household
# yield estimates. Run from the SOCIAL_JUSTICE folder after 04c, 36, 37 and 38: Rscript code/R/39_supp_tables_fp.R
suppressPackageStartupMessages(library(dplyr))
tb <- function(f) read.csv(file.path("output/tables", paste0(sub("[.]csv$", "", f), ".csv")))
od <- "submission/supplementary_tables"
sig <- function(d) { d[] <- lapply(d, function(v) if (is.numeric(v) && any(abs(v - round(v)) > 1e-9, na.rm = TRUE)) signif(v, 4) else v); d }
out <- function(d, f) write.csv(sig(d), file.path(od, f), row.names = FALSE, na = "")
pp <- function(v) 100 * v
gl <- c(poorest40 = "Poorest 40%", female_mgr = "Female manager", female_head = "Female household head", poor = "Poorest 40%", female = "Women")
ml <- c("DNA" = "DNA", "Self-report" = "Farmer report", "Self-report minus DNA" = "Farmer report minus DNA")
cv <- tb("eth_dna_three_crops_coverage")
out(transmute(cv, Crop = tools::toTitleCase(crop), Samples = samples, `With farmer report` = with_selfreport, `With manager sex` = with_manager_sex,
              `With poverty rank` = with_poverty, `Share improved by DNA (main)` = dna95, `Share improved, unnamed improved references counted` = dna95_any,
              `Share improved by farmer report` = selfreport, `Share female-managed` = female_mgr, `Share poorest 40%` = poor), "Table_S42a_ethiopia_three_crops_coverage.csv")
g3 <- tb("eth_dna_three_crops_gaps")
out(transmute(g3, Sample = sample, Specification = recode(check, main = "Main", "national poverty rule (check on 04)" = "National poverty rule", "unidentified improved counted" = "Unnamed improved references counted",
                                     "female household head" = "Female household head", "asset-index wealth" = "Poorest 40% by asset index"),
              Group = unname(gl[group]), Measure = unname(ml[measure]), `Gap (pp)` = pp(estimate), `95% lower` = pp(lo), `95% upper` = pp(hi),
              SE = pp(se), p = p, `Minimum detectable difference (pp)` = pp(mdd80), Plots = n, EAs = clusters), "Table_S42b_ethiopia_three_crops_gaps.csv")
pin <- tb("dna_pooled_inputs"); po <- tb("dna_pooled")
out(transmute(pin, Sample = sample, Group = unname(gl[group]), Measure = unname(ml[measure]), `Gap (pp)` = pp(estimate), SE = pp(se),
              `Equivalence p (5 pp)` = p_equiv_5pt, `Plots or households` = n, EAs = clusters), "Table_S43a_dna_pooled_inputs.csv")
out(transmute(po, Specification = recode(spec, main = "Main", "female household head in both" = "Female household head in both samples",
                                         "asset-index wealth in both" = "Asset-index wealth in both samples",
                                         "Nigeria non-roster coded local" = "Nigerian non-roster households coded local",
                                         "Nigeria non-roster coded improved" = "Nigerian non-roster households coded improved"),
              Group = unname(gl[group]), Measure = unname(ml[measure]), `Pooled gap (pp)` = pp(fe), `95% lower` = pp(fe_lo), `95% upper` = pp(fe_hi), `90% lower` = pp(fe_lo90), `90% upper` = pp(fe_hi90), p = fe_p,
              `Smallest equivalence margin passed (pp)` = pp(min_margin_passed),
              `Minimum detectable difference (pp)` = pp(mdd80), `Equivalence p (3 pp)` = p_equiv_3pt, `Equivalence p (5 pp)` = p_equiv_5pt,
              `Random-effects gap (pp)` = pp(re), `Random-effects 95% lower` = pp(re_lo), `Random-effects 95% upper` = pp(re_hi),
              `Hartung-Knapp 95% lower` = pp(hk_lo), `Hartung-Knapp 95% upper` = pp(hk_hi),
              `Cochran's Q p` = Q_p, I2 = I2, `Weight of Nigeria` = weight_nigeria), "Table_S43b_dna_pooled.csv")
tw <- tb("yield_panel_twfe")
out(transmute(tw, Model = recode(model, main = "Improved seed and log area", interact = "With group interactions", inputs = "With interactions, fertiliser and irrigation"),
              Country = country, Term = recode(term, D = "Improved seed", Dfem = "Improved seed x women's unit", Dpoor = "Improved seed x poorest 40%",
                                               la = "Log area", fert = "Inorganic fertiliser", irr = "Irrigation"),
              `Estimate (log points)` = est, SE = se, p = p, Units = units, `Switching units` = switching_units, Observations = obs, EAs = clusters),
    "Table_S44_yield_within_household.csv")
dm <- tb("yield_panel_didm"); cs <- tb("yield_panel_crosssection") |> filter(term == "D"); gd <- tb("yield_panel_didm_groupdiff")
out(bind_rows(
  transmute(filter(dm, !is.na(est)), Estimator = "Switchers only", Country = sample, Group = group, `Gain (log points)` = est, SE = se, `95% lower` = lo, `95% upper` = hi, p = p,
            Switchers = switchers, `Placebo (log points)` = placebo, `Placebo p` = placebo_p),
  transmute(gd, Estimator = "Switchers only, group difference", Country = "Pooled", Group = recode(contrast, "Female minus Male" = "Women minus men", "Poor minus Non-poor" = "Poorest 40% minus rest"),
            `Gain (log points)` = est, SE = se, `95% lower` = lo, `95% upper` = hi, p = p),
  transmute(cs, Estimator = "Across households", Country = country, Group = "All", `Gain (log points)` = est, SE = se, `95% lower` = est - 1.96 * se,
            `95% upper` = est + 1.96 * se, p = p)), "Table_S45_yield_switchers_and_crosssection.csv")
eq <- tb("yield_panel_equivalence"); wt <- tb("yield_panel_twfe_weights"); mr <- tb("yield_panel_misreporting")
out(transmute(eq, Estimator = estimator, Difference = ifelse(is.na(term), contrast, term) |> recode(Dfem = "Women minus men", Dpoor = "Poorest 40% minus rest",
              "Female minus Male" = "Women minus men", "Poor minus Non-poor" = "Poorest 40% minus rest"),
              `Estimate (log points)` = est, SE = se, `Equivalence p (0.10)` = p_equiv_0.10, `Equivalence p (0.15)` = p_equiv_0.15), "Table_S46a_yield_equivalence.csv")
out(transmute(wt, `Treated observations` = treated_obs, `Share with negative weight` = share_negative, `Sum of negative weights` = sum_negative), "Table_S46b_yield_twfe_weights.csv")
out(transmute(mr, Plots = plots, EAs = eas, `Gain by DNA (log points)` = gain_dna, `DNA 95% lower` = gain_dna_lo, `DNA 95% upper` = gain_dna_hi,
              `Gain by farmer report (log points)` = gain_report, `Report 95% lower` = gain_report_lo, `Report 95% upper` = gain_report_hi,
              `Report minus DNA` = report_minus_dna, `Difference 95% lower` = diff_lo, `Difference 95% upper` = diff_hi), "Table_S46c_yield_report_against_dna.csv")
