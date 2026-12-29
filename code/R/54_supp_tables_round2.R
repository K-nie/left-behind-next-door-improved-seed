# Supplementary tables S60-S67 as CSV files, from 53, and the revised S58a. Run after 53: Rscript code/R/54_supp_tables_round2.R
suppressPackageStartupMessages(library(dplyr))
tb <- function(k) read.csv(sprintf("output/tables/round2_%s.csv", k))
od <- "submission/supplementary_tables"
sig <- function(d) { d[] <- lapply(d, function(v) if (is.numeric(v) && any(abs(v - round(v)) > 1e-9, na.rm = TRUE)) signif(v, 4) else v); d }
out <- function(d, f) write.csv(sig(d), file.path(od, f), row.names = FALSE, na = "")
gl <- c(poor = "Poorest 40%", female = "Women", poorest40 = "Poorest 40%", female_mgr = "Female manager")
sl <- c(dna_gap = "DNA gap", report_gap = "Farmer-report gap", attenuation_factor = "Attenuation factor (Se + Sp - 1) of the reference group",
        attenuated_gap = "Report gap expected with equal error rates", differential = "Part from differences in error rates",
        report_minus_dna = "Farmer report minus DNA", dSe = "Difference in sensitivity", dSp = "Difference in specificity")
pp <- function(s, v) ifelse(s %in% c("attenuation_factor", "dSe", "dSp"), v, 100 * v)
d <- tb("err_decomp")
out(transmute(d, Sample = sample, Group = unname(gl[group]), Quantity = unname(sl[stat]), `Estimate (pp, or rate)` = pp(stat, estimate), SE = pp(stat, se),
              `95% lower` = pp(stat, lo), `95% upper` = pp(stat, hi), `Joint test of both rate differences, p` = joint_wald_p), "Table_S60a_error_decomposition.csv")
d <- tb("err_decomp_pooled")
out(transmute(d, Group = unname(gl[group]), Quantity = unname(sl[stat]), `Pooled estimate (pp, or rate)` = pp(stat, estimate_p), SE = pp(stat, se_p),
              `95% lower` = pp(stat, lo), `95% upper` = pp(stat, hi), p = p), "Table_S60b_error_decomposition_pooled.csv")
tl <- c(female_mgr = "Female manager", fem_x_cs = "Female manager x household used coupon seed", fem_x_sc = "Female manager x household received a seed coupon", poorest40 = "Poorest 40%")
d <- tb("coupon_interactions")
out(transmute(d, Model = model, Term = unname(tl[term]), `Estimate (pp)` = 100 * est, `95% lower` = 100 * lo, `95% upper` = 100 * hi, p = p, Plots = n, EAs = eas), "Table_S61a_coupon_interactions.csv")
d <- tb("coupon_subsamples")
out(transmute(d, Sample = sample, Group = unname(tl[term]), `Gap (pp)` = 100 * est, `95% lower` = 100 * lo, `95% upper` = 100 * hi, p = p, Plots = n, EAs = eas), "Table_S61b_coupon_subsamples.csv")
d <- tb("coupon_base")
bl <- c(coupon_seed_male = "Share of men's plots in seed-coupon households", coupon_seed_female = "Share of women's plots in seed-coupon households",
        imp_coupon_hh_male = "Improved maize, men's plots in coupon-seed households", imp_coupon_hh_female = "Improved maize, women's plots in coupon-seed households",
        n_maize_coupon_hh = "Maize plots in coupon-seed households", n_maize_coupon_hh_female = "of which women's plots",
        seed_coupon_gap_female = "Seed-coupon receipt, women minus men, within village (pp)", seed_coupon_gap_lo = "95% lower (pp)", seed_coupon_gap_hi = "95% upper (pp)",
        relative_gap = "Same, relative to men's rate", relative_lo = "95% lower, relative", relative_hi = "95% upper, relative")
out(transmute(d, Quantity = unname(bl[stat]), Value = ifelse(stat %in% c("seed_coupon_gap_female", "seed_coupon_gap_lo", "seed_coupon_gap_hi"), 100 * value, value)), "Table_S61c_coupon_receipt.csv")
d <- tb("malawi_village_household")
out(transmute(d, Comparison = c("Within village (EA fixed effects, all plots)", "Within household (male-headed households with plots of both kinds)", "Difference (bootstrap, 500 draws)")[match(stat, c("within_village", "within_household", "difference"))],
              `Female-manager gap (pp)` = 100 * estimate, `95% lower` = 100 * lo, `95% upper` = 100 * hi, Households = households, Plots = plots), "Table_S62_malawi_village_household.csv")
d <- tb("logodds")
ll <- c(pooled_OR = "Pooled odds ratio, six countries", Q = "Cochran's Q", Q_p = "Q, p", OR_MW_TZ = "Pooled odds ratio, Malawi and Tanzania", OR_other = "Pooled odds ratio, other four",
        ratio_of_ORs = "Ratio of the two", ratio_lo = "Ratio, 95% lower", ratio_hi = "Ratio, 95% upper", ratio_p = "Ratio, p")
out(transmute(d, Quantity = unname(ll[stat]), Value = value), "Table_S63a_gender_log_odds.csv")
d <- tb("clogit_within_village")
out(transmute(d, Country = country, Group = unname(gl[term]), `Odds ratio` = odds_ratio, `95% lower` = lo, `95% upper` = hi, p = p, Plots = plots, EAs = eas), "Table_S63b_conditional_logit.csv")
d <- tb("other_four_weights")
out(transmute(d, Country = country, `Female-manager gap (pp)` = 100 * ame, SE = 100 * se, `Inverse-variance weight` = weight), "Table_S63c_pool_weights.csv")
d <- tb("two_rankings")
out(transmute(d, Quantity = c("Poorest 40% by consumption, gap (pp)", "Poorest 40% by asset index, gap (pp)", "Asset gap over consumption gap")[match(stat, c("gap_consumption", "gap_asset", "ratio_asset_to_consumption"))],
              Estimate = ifelse(stat == "ratio_asset_to_consumption", estimate, 100 * estimate), `95% lower` = ifelse(stat == "ratio_asset_to_consumption", lo, 100 * lo),
              `95% upper` = ifelse(stat == "ratio_asset_to_consumption", hi, 100 * hi), Plots = plots, `Country-waves` = country_waves), "Table_S64_two_poverty_rankings.csv")
d <- tb("panel_structure")
out(transmute(d, Country = country, Waves = waves, Units = units, `Units that switch` = switching, `Units that switch and switch back` = switch_back), "Table_S65a_panel_structure.csv")
d <- tb("persistent_errors")
out(transmute(d, `Share of misreporting that persists within a unit` = rho, Sensitivity = sensitivity, Specificity = specificity, `Misreporting variance within units` = noise_within,
              `Observed within variance` = observed_within, Reliability = reliability, `Corrected gain (log points)` = corrected_gain, `Persistence at which reliability is zero` = rho_at_zero_reliability), "Table_S65b_persistent_errors.csv")
d <- tb("yield_women")
yl <- c(D = "Improved seed", Dfem = "Improved seed x women's unit", Dpoor = "Improved seed x poorest 40%", Dfh = "Improved seed x female household head", female = "Women's unit",
        Dm = "Improved seed, other units", Df = "Improved seed, women's units", la = "Log area")
out(d |> filter(!grepl("^net", model)) |> transmute(Model = model, Term = unname(yl[term]), `Estimate (log points)` = est, SE = se, p = p, Units = units, `Switching units` = switching_units, Observations = obs,
              `Units whose women's status changes` = units_women_status_changes), "Table_S65c_yield_women.csv")
d <- tb("yield_net_three")
out(transmute(d, Model = model, Term = unname(yl[term]), Estimate = est, SE = se, p = p, Units = units, `Switching units` = switching_units,
              `Share with negative net value, improved` = share_negative_net_improved, `Share with negative net value, other` = share_negative_net_other), "Table_S65d_net_value.csv")
d <- tb("eth_barley_rule")
out(transmute(d, Group = unname(gl[group]), Measure = measure, `Gap (pp)` = 100 * estimate, `95% lower` = 100 * lo, `95% upper` = 100 * hi), "Table_S66a_ethiopia_barley_rule.csv")
d <- tb("eth_saved_by_type")
out(transmute(d, `DNA match` = type, `Poorest 40%` = ifelse(poor == 1, "Yes", "No"), Plots = plots, `Saved seed (share)` = saved, `Mean purity (%)` = purity), "Table_S66b_saved_seed_by_type.csv")
d <- tb("ess4_full_report")
out(transmute(d, Group = unname(gl[group]), `Farmer-report gap, full ESS4 (pp)` = 100 * estimate, `95% lower` = 100 * lo, `95% upper` = 100 * hi, Fields = fields, EAs = eas), "Table_S66c_ess4_full_sample.csv")
d <- tb("prior_sensitivity")
out(transmute(d, `Half-normal prior scale for tau (pp)` = 100 * scale, `Posterior mean (pp)` = 100 * mean, `95% lower` = 100 * lo, `95% upper` = 100 * hi), "Table_S67a_prior_sensitivity.csv")
d <- tb("roster")
out(transmute(d, `In roster` = ifelse(in_roster, "Yes", "No"), Households = households, `DNA improved (share)` = dna_improved, `Poorest 40% (share)` = poorest40,
              `Female head (share)` = female_head, `Household size` = hh_size, `Plots fingerprinted` = plots_fingerprinted), "Table_S67b_nigeria_roster.csv")
d <- tb("seller_bh")
out(transmute(d, Country = country, Term = term, `Estimate (pp)` = 100 * est, `95% lower` = 100 * lo, `95% upper` = 100 * hi, p = p, `BH-adjusted p (six tests)` = p_bh, Plots = n, EAs = eas), "Table_S67c_seller_bh.csv")
# S58a revised: one pooled row (the shares are pooled over 13 country-waves) and the direct comparison of the two rankings
C <- read.csv("output/tables/last_checks_C.csv")[1, ]; R <- tb("two_rankings")
out(data.frame(Quantity = c("Share of asset-poor plots not consumption-poor", "Share of asset-nonpoor plots consumption-poor", "Plots with both measures", "Country-waves",
                            "Gap, poorest 40% by consumption (pp)", "Gap, poorest 40% by assets (pp)", "Asset gap over consumption gap"),
               Value = format(signif(c(C$asset_poor_not_cons_poor, C$asset_nonpoor_cons_poor, C$plots, C$country_waves, 100 * R$estimate[1], 100 * R$estimate[2], R$estimate[3]), 4), scientific = FALSE, drop0trailing = TRUE, trim = TRUE),
               `95% lower` = c(NA, NA, NA, NA, 100 * R$lo[1], 100 * R$lo[2], R$lo[3]), `95% upper` = c(NA, NA, NA, NA, 100 * R$hi[1], 100 * R$hi[2], R$hi[3]), check.names = FALSE),
    "Table_S58a_asset_misclassification.csv")
# Table 2 of the main text, revised: DNA rows from 47, survey poverty with the consumption-ranked countries first,
# the gender gap on the odds scale, and the Malawi tests. The yield rows move to Table S44 and Fig. S14.
t2 <- read.csv("submission/main_tables/Table2_headline_estimates.csv", check.names = FALSE)
t2 <- t2[grepl("^DNA|^Report", t2$Section), ]
ws <- read.csv("submission/supplementary_tables/Table_S50_survey_gaps_weighting.csv", check.names = FALSE)
wr <- function(cn, sc, g, lab) { z <- ws[ws$Countries == cn & ws$Weighting == sc & ws$Group == g, ]; data.frame(Section = lab, Estimate = paste0(cn, ", ", sc), Value = z$`Gap (pp)`, `95% lower` = z$`95% lower`, `95% upper` = z$`95% upper`, check.names = FALSE) }
E <- read.csv("output/tables/last_checks_E.csv") |> filter(term == "female_mgr") |> mutate(b = log(odds_ratio), s = (log(hi) - log(lo)) / (2 * 1.96))
bp <- sum(E$b / E$s^2) / sum(1 / E$s^2); sp <- sqrt(1 / sum(1 / E$s^2)); lo <- tb("logodds")
mv <- tb("malawi_village_household"); cb <- tb("coupon_base"); cs <- tb("coupon_subsamples")
c1 <- cs[cs$sample == "maize plots, households that used coupon seed" & cs$term == "female_mgr", ]; c0 <- cs[cs$sample == "maize plots, households that did not" & cs$term == "female_mgr", ]
t2 <- bind_rows(t2,
  wr("four countries ranked by consumption", "equal country weights", "Poorest 40%", "Survey gap, poorest 40% (pp)"),
  wr("four countries ranked by consumption", "population weights", "Poorest 40%", "Survey gap, poorest 40% (pp)"),
  wr("six countries", "equal country weights", "Poorest 40%", "Survey gap, poorest 40% (pp)"),
  wr("six countries", "equal country weights", "Female manager", "Survey gap, female manager (pp)"),
  wr("six countries", "population weights", "Female manager", "Survey gap, female manager (pp)"),
  data.frame(Section = "Survey odds ratio, female manager", Estimate = sprintf("Six countries, inverse variance (Q p = %.2f)", lo$value[lo$stat == "Q_p"]), Value = exp(bp), `95% lower` = exp(bp - 1.96 * sp), `95% upper` = exp(bp + 1.96 * sp), check.names = FALSE),
  data.frame(Section = "Malawi, female-manager gap (pp)", Estimate = c("Within villages", "Within male-headed households", "Difference"), Value = 100 * mv$estimate, `95% lower` = 100 * mv$lo, `95% upper` = 100 * mv$hi, check.names = FALSE),
  data.frame(Section = "Malawi, coupons (pp)", Estimate = c("Seed-coupon receipt, women minus men", "Maize gap, households that used coupon seed", "Maize gap, other households"),
             Value = c(100 * cb$value[cb$stat == "seed_coupon_gap_female"], 100 * c1$est, 100 * c0$est),
             `95% lower` = c(100 * cb$value[cb$stat == "seed_coupon_gap_lo"], 100 * c1$lo, 100 * c0$lo), `95% upper` = c(100 * cb$value[cb$stat == "seed_coupon_gap_hi"], 100 * c1$hi, 100 * c0$hi), check.names = FALSE))
write.csv(mutate(t2, across(where(is.numeric), ~ round(.x, 4))), "submission/main_tables/Table2_headline_estimates.csv", row.names = FALSE, na = "")
print(t2)
wt <- tb("twfe_weights")
out(transmute(wt, `Treated observations` = treated_obs, `Share with negative weight` = share_negative, `Sum of negative weights` = sum_negative), "Table_S46b_yield_twfe_weights.csv")
