# Supplementary tables S47-S53 and main-text Tables 1 and 2 as CSV files, from the tables written by 40 to 46.
# Run from the SOCIAL_JUSTICE folder after 37, 40-46, 36 and 38: Rscript code/R/47_supp_tables_rev.R
suppressPackageStartupMessages(library(dplyr))
tb <- function(f) read.csv(file.path("output/tables", paste0(sub("[.]csv$", "", f), ".csv")))
od <- "submission/supplementary_tables"; om <- "submission/main_tables"; dir.create(om, showWarnings = FALSE)
sig <- function(d) { d[] <- lapply(d, function(v) if (is.numeric(v) && any(abs(v - round(v)) > 1e-9, na.rm = TRUE)) signif(v, 4) else v); d }
out <- function(d, f, dir = od) write.csv(sig(d), file.path(dir, f), row.names = FALSE, na = "")
pp <- function(v) 100 * v
tl <- c(poorest40 = "Poorest 40%", female_mgr = "Female manager", youth_mgr = "Manager under 35", remote = "Remote plot",
        coupon_any = "Household received any coupon", coupon_seed = "Household received a seed coupon",
        impmaize_coupon = "Household used coupon seed for improved maize", seed_seller = "Hybrid seed seller in village",
        poorest40_x_seed_seller = "Poorest 40% x seed seller", female_mgr_x_seed_seller = "Female manager x seed seller",
        cooperative = "Cooperative in kebele", weekly_market = "Weekly market in community",
        poorest40_x_cooperative = "Poorest 40% x cooperative", female_mgr_x_cooperative = "Female manager x cooperative",
        poorest40_x_weekly_market = "Poorest 40% x weekly market", female_mgr_x_weekly_market = "Female manager x weekly market")
# S47 vouchers
v <- tb("malawi_vouchers_gaps") |> filter(term %in% names(tl), !term %in% c("youth_mgr", "remote"))
out(transmute(v, Outcome = outcome, Plots = sample, Model = model, Term = unname(tl[term]), `Estimate (pp)` = pp(est), `95% lower` = pp(lo), `95% upper` = pp(hi), p = p,
              N = n, EAs = eas), "Table_S47a_malawi_vouchers_gaps.csv")
vs <- tb("malawi_vouchers_shares")
out(transmute(vs, Group = group, Plots = plots, `Share in households with any coupon` = coupon_any, `Share in households with a seed coupon` = coupon_seed,
              `Share with improved seed` = improved), "Table_S47b_malawi_vouchers_shares.csv")
vr <- tb("malawi_vouchers_recipients")
out(transmute(vr, `Coupons with a named recipient` = coupons, `Share received by women` = to_women, `Seed coupons` = seed_coupons,
              `Share of seed coupons received by women` = seed_to_women), "Table_S47c_malawi_vouchers_recipients.csv")
# S48 seed supply
se <- tb("seed_supply_ea") |> filter(measure != "extension_agent", !is.na(supply_present))
ml <- c(seed_seller = "Hybrid maize seed seller in village", cooperative = "Cooperative in kebele", weekly_market = "Weekly market in community",
        seed_source_private = "Private dealers are the main seed source")
out(transmute(se, Country = country, Measure = unname(ml[measure]), Present = ifelse(supply_present == 1, "Yes", "No"), EAs = eas,
              `Share of EAs with any use` = share_eas_any_use, `Mean EA use` = mean_use), "Table_S48a_seed_supply_villages.csv")
sg <- tb("seed_supply_gaps") |> filter(term %in% names(tl), !term %in% c("youth_mgr", "remote"))
out(transmute(sg, Country = country, Model = model, Term = unname(tl[term]), `Estimate (pp)` = pp(est), `95% lower` = pp(lo), `95% upper` = pp(hi), p = p,
              Plots = n, EAs = eas), "Table_S48b_seed_supply_gaps.csv")
# S49 misclassification
mc <- tb("dna_misclassification")
gl <- c("poor yes" = "Poorest 40%", "poor no" = "Other 60%", "poor yes minus no" = "Poorest 40% minus other",
        "female yes" = "Women", "female no" = "Men", "female yes minus no" = "Women minus men")
sl <- c(dna_share = "Share improved by DNA", report_share = "Share improved by report", sensitivity = "Sensitivity", specificity = "Specificity")
out(transmute(mc, Sample = sample, Group = unname(gl[level]), Statistic = unname(sl[stat]), Estimate = estimate, `95% lower` = lo, `95% upper` = hi,
              `DNA local, report local` = dna0_report0, `DNA local, report improved` = dna0_report1,
              `DNA improved, report local` = dna1_report0, `DNA improved, report improved` = dna1_report1), "Table_S49_dna_misclassification.csv")
# S50 weighting schemes
ws <- tb("gaps_weighting_schemes")
out(transmute(ws, Countries = sample, Weighting = scheme, Group = unname(tl[term]), `Gap (pp)` = pp(ame), `95% lower` = pp(lo), `95% upper` = pp(hi), p = p, Plots = plots),
    "Table_S50_survey_gaps_weighting.csv")
# S51 further yield checks
pc <- tb("yield_panel_placebo_coverage"); y2 <- tb("yield_panel_weighting"); y3 <- tb("yield_panel_single_switch"); y4 <- tb("yield_panel_women_men")
y5 <- tb("yield_panel_misreport_bound"); y6 <- tb("yield_panel_selection_share")
out(transmute(pc, Country = country, Joiners = joiners, `Joiners seen in the two earlier waves` = joiners_two_prior_waves, `Placebo (log points)` = placebo,
              `Placebo SE` = placebo_se, `Placebo p` = placebo_p), "Table_S51a_yield_placebo_coverage.csv")
out(transmute(y2, Check = check, `Gain (log points)` = est, SE = se, `95% lower` = lo, `95% upper` = hi, p = p, `Switching units` = units), "Table_S51b_yield_weighting.csv")
tr <- c(D = "Improved seed", Dfem = "Improved seed x women's unit", Dpoor = "Improved seed x poorest 40%")
out(bind_rows(transmute(y3, Check = check, Term = unname(tr[term]), `Estimate (log points)` = est, SE = se, p = p, `Switching units` = switching_units),
              transmute(y4, Check = check, Term = unname(tr[term]), `Estimate (log points)` = est, SE = se, p = p, `Switching units` = units)),
    "Table_S51c_yield_switch_and_women_men.csv")
out(transmute(y5, `Sensitivity and specificity` = label, Sensitivity = sensitivity, Specificity = specificity,
              `Within-unit variance of improved seed` = observed_within, `Variance from independent misreporting` = noise_within,
              Reliability = reliability, `Gain divided by reliability (log points)` = corrected_gain), "Table_S51d_yield_misreport_bound.csv")
out(transmute(y6, Country = country, `Within units (log points)` = within, `Across households (log points)` = across, `Share removed by unit fixed effects` = selection_share),
    "Table_S51e_yield_selection_share.csv")
# S52 purity
pu <- tb("eth_maize_purity_continuous")
pl <- c(poor = "Poorest 40% (purity points)", female = "Female manager (purity points)", mean_purity = "Mean purity (%)",
        saved_poor = "Seed saved from last season, poorest 40%", saved_other = "Seed saved from last season, other 60%",
        bought_poor = "Seed bought, poorest 40%", bought_other = "Seed bought, other 60%", received_poor = "Seed received, poorest 40%", received_other = "Seed received, other 60%")
out(transmute(pu, Statistic = unname(pl[stat]), Estimate = estimate, `95% lower` = lo, `95% upper` = hi, Plots = n, EAs = eas), "Table_S52_ethiopia_maize_purity.csv")
# Table 1
t1 <- tb("table1_use_rates")
out(transmute(t1, Sample = ifelse(source == "DNA", country, paste(country, c(Ethiopia = "2021/22", Malawi = "2019", Mali = "2017", Niger = "2011/12", Nigeria = "2018/19", Tanzania = "2012/13")[country])),
              Measure = measure, Plots = plots, Households = households, EAs = eas, Wealth = wealth,
              `All (%)` = pp(all), `Poorest 40% (%)` = pp(poor), `Other 60% (%)` = pp(other), `Women (%)` = pp(female), `Men (%)` = pp(male)),
    "Table1_use_rates.csv", om)
# Table 2
po <- tb("dna_pooled"); pin <- tb("dna_pooled_inputs"); ws <- tb("gaps_weighting_schemes"); wv <- tb("within_village_gaps")
tw <- tb("yield_panel_twfe"); dm <- tb("yield_panel_didm"); gd <- tb("yield_panel_didm_groupdiff"); xs <- tb("yield_panel_crosssection")
r <- function(sec, row, e, lo, hi, n = "") data.frame(Section = sec, Estimate = row, Value = e, `95% lower` = lo, `95% upper` = hi, check.names = FALSE)
g <- function(sp, grp, ms) po[po$spec == sp & po$group == grp & po$measure == ms, ]
i <- function(s, grp, ms) pin[pin$sample == s & pin$group == grp & pin$measure == ms, ]
w <- function(sm, sc, tm) ws[ws$sample == sm & ws$scheme == sc & ws$term == tm, ]
t2 <- bind_rows(
  r("DNA gap, poorest 40% (pp)", "Nigeria", pp(i("Nigeria cassava", "poor", "DNA")$estimate), NA, NA),
  r("DNA gap, poorest 40% (pp)", "Ethiopia", pp(i("Ethiopia three crops", "poor", "DNA")$estimate), NA, NA),
  r("DNA gap, poorest 40% (pp)", "Pooled", pp(g("main", "poor", "DNA")$fe), pp(g("main", "poor", "DNA")$fe_lo), pp(g("main", "poor", "DNA")$fe_hi)),
  r("DNA gap, poorest 40% (pp)", "Pooled, asset index in both", pp(g("asset-index wealth in both", "poor", "DNA")$fe), pp(g("asset-index wealth in both", "poor", "DNA")$fe_lo), pp(g("asset-index wealth in both", "poor", "DNA")$fe_hi)),
  r("Report minus DNA, poorest 40% (pp)", "Pooled (90% interval)", pp(g("main", "poor", "Self-report minus DNA")$fe), pp(g("main", "poor", "Self-report minus DNA")$fe_lo90), pp(g("main", "poor", "Self-report minus DNA")$fe_hi90)),
  r("DNA gap, women (pp)", "Pooled", pp(g("main", "female", "DNA")$fe), pp(g("main", "female", "DNA")$fe_lo), pp(g("main", "female", "DNA")$fe_hi)),
  r("Survey gap, poorest 40% (pp)", "Equal country weights", pp(w("six countries", "equal country weights", "poorest40")$ame), pp(w("six countries", "equal country weights", "poorest40")$lo), pp(w("six countries", "equal country weights", "poorest40")$hi)),
  r("Survey gap, poorest 40% (pp)", "Population weights", pp(w("six countries", "population weights", "poorest40")$ame), pp(w("six countries", "population weights", "poorest40")$lo), pp(w("six countries", "population weights", "poorest40")$hi)),
  r("Survey gap, poorest 40% (pp)", "Inverse variance", pp(w("six countries", "inverse variance", "poorest40")$ame), pp(w("six countries", "inverse variance", "poorest40")$lo), pp(w("six countries", "inverse variance", "poorest40")$hi)),
  r("Survey gap, female manager (pp)", "Equal country weights", pp(w("six countries", "equal country weights", "female_mgr")$ame), pp(w("six countries", "equal country weights", "female_mgr")$lo), pp(w("six countries", "equal country weights", "female_mgr")$hi)),
  r("Survey gap, female manager (pp)", "Population weights", pp(w("six countries", "population weights", "female_mgr")$ame), pp(w("six countries", "population weights", "female_mgr")$lo), pp(w("six countries", "population weights", "female_mgr")$hi)),
  r("Survey gap, female manager (pp)", "Inverse variance", pp(w("six countries", "inverse variance", "female_mgr")$ame), pp(w("six countries", "inverse variance", "female_mgr")$lo), pp(w("six countries", "inverse variance", "female_mgr")$hi)),
  r("Yield gain (log points)", "Across households", xs$est[xs$country == "Pooled" & xs$term == "D"], xs$est[xs$country == "Pooled" & xs$term == "D"] - 1.96 * xs$se[xs$country == "Pooled" & xs$term == "D"], xs$est[xs$country == "Pooled" & xs$term == "D"] + 1.96 * xs$se[xs$country == "Pooled" & xs$term == "D"]),
  r("Yield gain (log points)", "Within units", tw$est[tw$model == "main" & tw$country == "Pooled" & tw$term == "D"], tw$est[tw$model == "main" & tw$country == "Pooled" & tw$term == "D"] - 1.96 * tw$se[tw$model == "main" & tw$country == "Pooled" & tw$term == "D"], tw$est[tw$model == "main" & tw$country == "Pooled" & tw$term == "D"] + 1.96 * tw$se[tw$model == "main" & tw$country == "Pooled" & tw$term == "D"]),
  r("Yield gain (log points)", "Switchers only", dm$est[dm$sample == "Pooled" & dm$group == "All"], dm$lo[dm$sample == "Pooled" & dm$group == "All"], dm$hi[dm$sample == "Pooled" & dm$group == "All"]),
  r("Difference in yield gain (log points)", "Poorest 40%, within units", tw$est[tw$model == "interact" & tw$country == "Pooled" & tw$term == "Dpoor"], tw$est[tw$model == "interact" & tw$country == "Pooled" & tw$term == "Dpoor"] - 1.96 * tw$se[tw$model == "interact" & tw$country == "Pooled" & tw$term == "Dpoor"], tw$est[tw$model == "interact" & tw$country == "Pooled" & tw$term == "Dpoor"] + 1.96 * tw$se[tw$model == "interact" & tw$country == "Pooled" & tw$term == "Dpoor"]),
  r("Difference in yield gain (log points)", "Women's units, within units", tw$est[tw$model == "interact" & tw$country == "Pooled" & tw$term == "Dfem"], tw$est[tw$model == "interact" & tw$country == "Pooled" & tw$term == "Dfem"] - 1.96 * tw$se[tw$model == "interact" & tw$country == "Pooled" & tw$term == "Dfem"], tw$est[tw$model == "interact" & tw$country == "Pooled" & tw$term == "Dfem"] + 1.96 * tw$se[tw$model == "interact" & tw$country == "Pooled" & tw$term == "Dfem"]),
  r("Difference in yield gain (log points)", "Poorest 40%, switchers only", gd$est[gd$contrast == "Poor minus Non-poor"], gd$lo[gd$contrast == "Poor minus Non-poor"], gd$hi[gd$contrast == "Poor minus Non-poor"]),
  r("Difference in yield gain (log points)", "Women's units, switchers only", gd$est[gd$contrast == "Female minus Male"], gd$lo[gd$contrast == "Female minus Male"], gd$hi[gd$contrast == "Female minus Male"]))
# country DNA intervals from the bootstrap tables
e3 <- tb("eth_dna_three_crops_gaps") |> filter(sample == "Ethiopia three crops", check == "main", group == "poorest40", measure == "DNA")
ng <- tb("dna_gaps") |> filter(sample == "Nigeria cassava", check == "main", group == "poorest40", measure == "DNA")
t2[t2$Estimate == "Nigeria", c("95% lower", "95% upper")] <- pp(c(ng$lo, ng$hi)); t2[t2$Estimate == "Ethiopia", c("95% lower", "95% upper")] <- pp(c(e3$lo, e3$hi))
out(t2, "Table2_headline_estimates.csv", om)
print(t2 |> mutate(across(where(is.numeric), ~ round(.x, 3))))
