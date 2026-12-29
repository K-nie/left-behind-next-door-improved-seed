# Supplementary tables S57-S59 as CSV files, from 51. Run after 51: Rscript code/R/52_supp_tables_last.R
suppressPackageStartupMessages(library(dplyr))
tb <- function(k) read.csv(sprintf("output/tables/last_checks_%s.csv", k))
od <- "submission/supplementary_tables"
sig <- function(d) { d[] <- lapply(d, function(v) if (is.numeric(v) && any(abs(v - round(v)) > 1e-9, na.rm = TRUE)) signif(v, 4) else v); d }
out <- function(d, f) write.csv(sig(d), file.path(od, f), row.names = FALSE, na = "")
gl <- c(poorest40 = "Poorest 40%", female_mgr = "Female manager", female_head = "Female household head", poor = "Poorest 40%", female = "Women", youth_mgr = "Manager under 35", remote_abs = "Remote, absolute distance")
ml <- c("DNA" = "DNA", "Self-report" = "Farmer report", "Self-report minus DNA" = "Farmer report minus DNA", "Farmer report" = "Farmer report", "Farmer report minus DNA" = "Farmer report minus DNA")
A <- tb("A"); B <- tb("B")
out(bind_rows(data.frame(Check = "Minimum spread of gains that could reverse the sign of the fixed-effects estimate", Value = A$min_spread,
                         Detail = sprintf("estimate %.3f, SD of weights %.3f, %d treated observations", A$beta, A$sd_weights, A$treated)),
              data.frame(Check = "Ethiopia, reliability of within-unit improved seed at Ethiopian DNA error rates", Value = B$reliability,
                         Detail = sprintf("sensitivity %.2f, specificity %.2f, observed within variance %.3f, misreporting variance %.3f, gain %.3f", B$sensitivity, B$specificity, B$observed_within, B$noise_within, B$gain))),
    "Table_S57a_yield_sign_and_misreporting.csv")
F1 <- tb("F1"); F2 <- tb("F2")
tr <- c(D = "Improved seed", Dfem = "Improved seed x women's unit", Dpoor = "Improved seed x poorest 40%")
out(transmute(F1, Outcome = outcome, Term = unname(tr[term]), `Estimate (log points)` = est, SE = se, p = p, Units = units, `Switching units` = switching_units), "Table_S57b_net_returns.csv")
out(transmute(F2, `Improved seed` = ifelse(D == 1, "Yes", "No"), `Median seed value share of harvest value` = median_seed_share, `Mean share (capped at 1)` = mean_seed_share, `Unit-waves` = units), "Table_S57c_seed_cost_share.csv")
C <- tb("C"); D <- tb("D"); E <- tb("E"); G <- tb("G"); J <- tb("J"); Jc <- tb("Jc")
out(transmute(C, Country = country, `Observed gap (pp)` = 100 * observed, `Share of asset-poor plots not consumption-poor` = asset_poor_not_cons_poor,
              `Share of asset-nonpoor plots consumption-poor` = asset_nonpoor_cons_poor, `Attenuation factor` = factor, `Gap divided by factor (pp)` = 100 * corrected,
              `Plots with both measures` = plots, `Country-waves` = country_waves), "Table_S58a_asset_misclassification.csv")
out(transmute(D, Countries = group, `Female-manager gap (pp)` = 100 * est, `95% lower` = 100 * lo, `95% upper` = 100 * hi, p = p), "Table_S58b_gender_concentration_test.csv")
out(transmute(E, Country = country, Group = unname(gl[term]), `Odds ratio` = odds_ratio, `95% lower` = lo, `95% upper` = hi, Plots = plots), "Table_S58c_odds_ratios.csv")
out(transmute(G, Country = country, Wave = wave, `Primary wave` = ifelse(primary, "Yes", "No"), Group = unname(gl[group]), `Gap (pp)` = 100 * ame, `95% lower` = 100 * lo, `95% upper` = 100 * hi, p = p, `Adjusted p` = p_bh, Plots = plots),
    "Table_S58d_tanzania_waves.csv")
out(bind_rows(transmute(J, Row = unname(gl[term]), `Gap (pp)` = 100 * ame, `95% lower` = 100 * lo, `95% upper` = 100 * hi, p = p, `Threshold (km)` = threshold_km, Plots = plots),
              transmute(Jc, Row = paste("Share of plots remote,", country), `Gap (pp)` = 100 * share_remote_abs)), "Table_S58e_absolute_remoteness.csv")
H <- tb("H"); I <- tb("I")
out(transmute(H, Group = unname(gl[g]), Measure = unname(ml[measure]), `Pooled gap (pp)` = 100 * fe, `95% lower` = 100 * lo, `95% upper` = 100 * hi, Samples = k), "Table_S59a_dna_pooled_barley_rule.csv")
out(transmute(I, Group = unname(gl[group]), Measure = unname(ml[measure]), `Gap (pp)` = 100 * estimate, `95% lower` = 100 * lo, `95% upper` = 100 * hi, Households = n), "Table_S59b_nigeria_without_plot_control.csv")
