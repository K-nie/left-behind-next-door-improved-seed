"""Build Supplementary_Tables.xlsx from the supplementary table CSVs.

Run from the SOCIAL_JUSTICE folder after code/R/29_supp_tables.R:
    python3 code/build_supp_tables_xlsx.py
"""
import csv
import os
import sys

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill

SRC = sys.argv[1] if len(sys.argv) > 1 else "submission/supplementary_tables"
OUT = sys.argv[2] if len(sys.argv) > 2 else "submission/supplementary/Supplementary_Tables.xlsx"
TITLE = "Supplementary tables. Poverty and gender gaps in improved seed use: DNA evidence from Ethiopia and Nigeria and survey evidence from six African countries"

SHEETS = [
    ("S1 Data sources", "Table_S1_data_sources.csv", "Table S1 Data sources and definitions of improved seed"),
    ("S2a Regional shares", "Table_S2a_regional_shares.csv", "Table S2a Improved seed use by first-level region, primary wave, with design-based standard errors"),
    ("S2b Region poverty corr", "Table_S2b_region_poverty_correlation.csv", "Table S2b Spearman correlation between regional improved seed use and the regional share of plots on the poorest 40% of households"),
    ("S2c Within-region gaps", "Table_S2c_within_region_gaps.csv", "Table S2c Gender and poverty gaps in improved seed use within the 37 regions with at least 200 plots and 8 EAs"),
    ("S2d Region sign tests", "Table_S2d_region_sign_tests.csv", "Table S2d Sign tests of the gaps within the 37 regions of Table S2c"),
    ("S3 Ghana bounds", "Table_S3_ghana_bounds.csv", "Table S3 Ghana GSPS Wave 3, share of crop plots with an improved variety by region, lower and upper bounds"),
    ("S4 Pooled gap robustness", "Table_S4_pooled_gap_robustness.csv", "Table S4 Pooled gaps in improved seed use across the six primary waves, baseline and robustness checks"),
    ("S5 Gender measures", "Table_S5_gender_measures.csv", "Table S5 Gaps in improved seed use by gender measure, against male managers in male-headed households"),
    ("S6 Erreygers index", "Table_S6_erreygers_index.csv", "Table S6 Erreygers corrected concentration index of improved seed use by wealth, by country-wave"),
    ("S7 Ethiopia purity sweep", "Table_S7_ethiopia_purity_sweep.csv", "Table S7 Ethiopian maize gaps by DNA purity threshold and variety type, with the asset-index check"),
    ("S8 DNA misreporting", "Table_S8_dna_misreporting.csv", "Table S8 Adjusted differences by group in reporting a local variety among DNA-improved plots or households"),
    ("S9a Diet model checks", "Table_S9a_diet_model_checks.csv", "Table S9a Improved seed share and household dietary diversity or consumption, country and pooled models with checks"),
    ("S9b Diet heterogeneity", "Table_S9b_diet_heterogeneity.csv", "Table S9b Test of equal country estimates for dietary diversity (Cochran's Q) and the inverse-variance pooled estimate"),
    ("S10 Within-village gaps", "Table_S10_within_village_gaps.csv", "Table S10 Gaps in improved seed use within countries and within villages"),
    ("S11 Village variation", "Table_S11_village_variation.csv", "Table S11 Village variation in improved seed use and what village traits explain"),
    ("S12 Village traits and gaps", "Table_S12_village_traits_gaps.csv", "Table S12 Village traits and the poverty and gender gaps"),
    ("S13 Yield doubly robust", "Table_S13_yield_doubly_robust.csv", "Table S13 Doubly robust yield gain from DNA-improved maize in Ethiopia, with sensitivity"),
    ("S14 Event study", "Table_S14_event_study.csv", "Table S14 Event study of household dietary diversity"),
    ("S15 Diet interactions", "Table_S15_diet_interactions.csv", "Table S15 Diet models by baseline poverty and head sex"),
    ("S16 Socio-economic split", "Table_S16_socioeconomic_decomposition.csv", "Table S16 Socio-economic decomposition of the within-village gaps"),
    ("S17 Same household", "Table_S17_same_household.csv", "Table S17 Female-managed against male-managed plots in the same male-headed household"),
    ("S18 Fairlie without inputs", "Table_S18_fairlie_without_inputs.csv", "Table S18 Fairlie decomposition with all covariates and without plot size and inputs"),
    ("S19a Purity by group", "Table_S19a_purity_by_group.csv", "Table S19a Ethiopian maize, germplasm purity of the matched variety by group"),
    ("S19b Zero yields", "Table_S19b_zero_yield_counts.csv", "Table S19b Ethiopian maize plots with zero or missing crop-cut yield"),
    ("S19c Yield checks", "Table_S19c_yield_checks.csv", "Table S19c Checks of the Ethiopian yield model in kg/ha and with enumeration-area fixed effects"),
    ("S20a Subsidy shares", "Table_S20a_subsidy_shares.csv", "Table S20a Receipt of subsidised or government fertiliser by wealth quintile and head sex, Ghana 2009/10 and Nigeria 2012/13"),
    ("S20b Subsidy cells", "Table_S20b_subsidy_cells.csv", "Table S20b Unweighted household counts behind Table S20a"),
    ("S20c Subsidy models", "Table_S20c_subsidy_models.csv", "Table S20c Logits of fertiliser receipt among all farm households and among fertiliser users"),
    ("S21 Moved households", "Table_S21_moved_households.csv", "Table S21 Plots more than 5 km from their enumeration area's main point, by country (left out of village analyses)"),
    ("S22a Wealth checks", "Table_S22a_wealth_checks.csv", "Table S22a Poverty gap with same-wave and previous-wave wealth on the same linked plots, predetermined proxies and population weights"),
    ("S22b Asset index", "Table_S22b_asset_index_consumption.csv", "Table S22b Rank correlation of the asset index with per-capita consumption by country-wave, as released and oriented"),
    ("S23 Gaps by crop", "Table_S23_gaps_by_crop.csv", "Table S23 Pooled gaps in improved seed use by main crop"),
    ("S24 Non-adopters", "Table_S24_nonadopters_by_village_use.csv", "Table S24 Share of non-adopting plots in the lowest-use third of villages, by group and country"),
    ("S25a Purity continuous", "Table_S25a_purity_continuous.csv", "Table S25a Ethiopian maize, germplasm purity by group: mean, percentiles and the gap at each threshold from 85% to 99% with a joint band"),
    ("S25b Purity seed source", "Table_S25b_purity_by_seed_source.csv", "Table S25b Ethiopian maize, high-purity share by whether seed was saved or purchased"),
    ("S25c DNA detectable", "Table_S25c_dna_detectable_differences.csv", "Table S25c Minimum detectable differences in the two DNA samples"),
    ("S25d Report minus DNA", "Table_S25d_report_minus_dna.csv", "Table S25d Farmer report minus DNA gap, with 90% intervals and equivalence tests at margins of 2 to 6 points"),
    ("S25e Ethiopia unweighted", "Table_S25e_ethiopia_unweighted.csv", "Table S25e Ethiopian DNA and farmer-report gaps without survey weights"),
    ("S26a Yield models", "Table_S26a_yield_models.csv", "Table S26a Ethiopian yield models A and B in full (zone fixed effects not shown)"),
    ("S26b Yield cost", "Table_S26b_yield_cost_joint_bootstrap.csv", "Table S26b Gap times yield gain, with gap and gain drawn jointly by enumeration-area bootstrap"),
    ("S27a Diet month checks", "Table_S27a_diet_month_checks.csv", "Table S27a Diet models with interview-month fixed effects and, for Malawi, fertiliser share"),
    ("S27b Diet descriptives", "Table_S27b_diet_descriptives.csv", "Table S27b Dietary diversity score, mean and SD by country and wave"),
    ("S27c Diet observed change", "Table_S27c_diet_observed_change.csv", "Table S27c Diet association scaled to the median observed change in improved seed share"),
    ("S27d Diet leads and lags", "Table_S27d_diet_leads_lags.csv", "Table S27d Diet models with the previous-wave or next-wave improved seed share"),
    ("S28a Country logits", "Table_S28a_country_logits.csv", "Table S28a Adjusted gaps by country-wave from survey-weighted logits"),
    ("S28b Kenya gaps", "Table_S28b_kenya_gaps.csv", "Table S28b Kenya, gaps in hybrid maize use"),
    ("S28c Kenya food", "Table_S28c_kenya_food_insecurity.csv", "Table S28c Kenya, hybrid use and household food insecurity (HFIAS), household fixed effects"),
    ("S28d MAIHDA", "Table_S28d_maihda.csv", "Table S28d Intersectional multilevel models (MAIHDA), estimates, bootstrap intervals and checks"),
    ("S28e Nigeria crops", "Table_S28e_nigeria_crops.csv", "Table S28e Nigeria Wave 4, gaps on cassava and maize plots"),
    ("S29a Gender split", "Table_S29a_gender_split.csv", "Table S29a Gaps for women managers in male-headed households, split by whether all the household's plots are female-managed"),
    ("S29b Gender split counts", "Table_S29b_gender_split_counts.csv", "Table S29b Plot counts behind Table S29a"),
    ("S30 Same-household profile", "Table_S30_same_household_sample_profile.csv", "Table S30 Male-headed households with plots managed by both sexes, against other male-headed households"),
    ("S31a Gap heterogeneity", "Table_S31a_gap_heterogeneity.csv", "Table S31a Heterogeneity of primary-wave country gaps (Cochran Q)"),
    ("S31b Logit without MW TZ", "Table_S31b_logit_without_malawi_tanzania.csv", "Table S31b Pooled country-weighted logit gaps without Malawi and Tanzania"),
    ("S31c Relative gaps", "Table_S31c_relative_gaps.csv", "Table S31c Country gaps relative to mean improved-seed use"),
    ("S32 Same household ext", "Table_S32_same_household_extended.csv", "Table S32 Gender gap within the same household, all countries and weightings"),
    ("S33 Gender split boot", "Table_S33_gender_split_bootstrap.csv", "Table S33 Gender gap by household type, EA cluster bootstrap"),
    ("S34 Maize gaps", "Table_S34_maize_gaps_by_country.csv", "Table S34 Gaps on maize plots by country"),
    ("S35 Moved rule", "Table_S35_moved_rule_sensitivity.csv", "Table S35 Within-village gaps in Malawi and Tanzania under each rule for moved households"),
    ("S36 Zero-adopter villages", "Table_S36_nonadopters_zero_villages.csv", "Table S36 Share of non-adopting plots in villages with no adopting plot"),
    ("S37a DNA EAs", "Table_S37a_dna_ea_comparison.csv", "Table S37a Ethiopian EAs with and without DNA data"),
    ("S37b DNA EA regions", "Table_S37b_dna_ea_regions.csv", "Table S37b Regions of Ethiopian EAs with and without DNA data"),
    ("S37c Seed source", "Table_S37c_seed_source_by_group.csv", "Table S37c Ethiopian maize seed source and purity by group"),
    ("S38 Event study half area", "Table_S38_event_study_half_area.csv", "Table S38 Event study of the diet score, first use defined as half the area under improved seed"),
    ("S39a Malawi coupons", "Table_S39a_malawi_coupon_check.csv", "Table S39a Malawi diet model with input coupon receipt and fertiliser share"),
    ("S39b Diet score ceiling", "Table_S39b_diet_score_ceiling.csv", "Table S39b Diet score near its ceiling, by country and wave"),
    ("S39c Ethiopia last wave", "Table_S39c_ethiopia_without_last_wave.csv", "Table S39c Ethiopian diet model with and without its last wave"),
    ("S39d Outcome counts", "Table_S39d_diet_consumption_counts.csv", "Table S39d Households with a diet score and with consumption, by country and wave"),
    ("S40 Head residence", "Table_S40_head_residence.csv", "Table S40 Male-headed households in Malawi 2019 and Nigeria 2018/19 by plot management, with the months the head was away"),
    ("S41a Joint management", "Table_S41a_joint_management_counts.csv", "Table S41a Plots by management type from the source files, Malawi 2019 and Nigeria 2018/19"),
    ("S41b Joint management gaps", "Table_S41b_joint_management_gaps.csv", "Table S41b Gaps in improved seed use by management type against plots managed by one man"),
    ("S42a Eth three crops cover", "Table_S42a_ethiopia_three_crops_coverage.csv", "Table S42a Ethiopian DNA samples of barley, maize and sorghum: coverage and shares"),
    ("S42b Eth three crops gaps", "Table_S42b_ethiopia_three_crops_gaps.csv", "Table S42b Ethiopian DNA and farmer-report gaps by crop and for the three crops together"),
    ("S43a DNA pooled inputs", "Table_S43a_dna_pooled_inputs.csv", "Table S43a Ethiopian three-crop and Nigerian estimates pooled in Table S43b"),
    ("S43b DNA pooled", "Table_S43b_dna_pooled.csv", "Table S43b Pooled DNA and farmer-report gaps, with equivalence tests and checks"),
    ("S44 Yield within household", "Table_S44_yield_within_household.csv", "Table S44 Yield gain from improved seed with household-by-crop and region-by-wave fixed effects"),
    ("S45 Yield switchers", "Table_S45_yield_switchers_and_crosssection.csv", "Table S45 Yield gain from switchers only and across households"),
    ("S46a Yield equivalence", "Table_S46a_yield_equivalence.csv", "Table S46a Equivalence tests of group differences in the yield gain"),
    ("S46b TWFE weights", "Table_S46b_yield_twfe_weights.csv", "Table S46b Negative weights in the two-way fixed-effects yield estimate"),
    ("S46c Report against DNA", "Table_S46c_yield_report_against_dna.csv", "Table S46c Ethiopian maize yield gain within villages by DNA and by farmer report"),
    ("S47a Malawi coupons gaps", "Table_S47a_malawi_vouchers_gaps.csv", "Table S47a Malawi input coupons and gaps in improved seed use"),
    ("S47b Malawi coupon shares", "Table_S47b_malawi_vouchers_shares.csv", "Table S47b Malawi plots in coupon households by group"),
    ("S47c Coupon recipients", "Table_S47c_malawi_vouchers_recipients.csv", "Table S47c Malawi coupon recipients by sex"),
    ("S48a Seed supply villages", "Table_S48a_seed_supply_villages.csv", "Table S48a Improved seed use by village and seed supply"),
    ("S48b Seed supply gaps", "Table_S48b_seed_supply_gaps.csv", "Table S48b Seed supply and gaps in improved seed use"),
    ("S49 Misreporting by group", "Table_S49_dna_misclassification.csv", "Table S49 Farmer report against DNA by group"),
    ("S50 Weighting schemes", "Table_S50_survey_gaps_weighting.csv", "Table S50 Pooled survey gaps under three weighting schemes"),
    ("S51a Placebo coverage", "Table_S51a_yield_placebo_coverage.csv", "Table S51a Joiners and placebo coverage by country"),
    ("S51b Yield weighting", "Table_S51b_yield_weighting.csv", "Table S51b Yield gain without Nigeria and with equal country weights"),
    ("S51c Switch once, women-men", "Table_S51c_yield_switch_and_women_men.csv", "Table S51c Yield gain on single-switch units and women's against men's units"),
    ("S51d Misreport bound", "Table_S51d_yield_misreport_bound.csv", "Table S51d Within-unit variation from independent misreporting"),
    ("S51e Selection share", "Table_S51e_yield_selection_share.csv", "Table S51e Yield gain within units and across households by country"),
    ("S52 Ethiopian maize purity", "Table_S52_ethiopia_maize_purity.csv", "Table S52 Ethiopian maize purity and seed source by group"),
    ("S53a Yield area and weights", "Table_S53a_yield_area_and_weights.csv", "Table S53a Yield gain with area checks and the survey-weight test"),
    ("S53b Yield by crop", "Table_S53b_yield_by_crop.csv", "Table S53b Yield gain by main crop"),
    ("S53c Joiners next wave", "Table_S53c_yield_lag1_coverage.csv", "Table S53c Joiners seen in the following wave"),
    ("S54 Village share linear", "Table_S54_village_share_linear.csv", "Table S54 Village share of variance on the probability scale"),
    ("S55a DNA Bayesian pool", "Table_S55a_dna_pooled_bayes.csv", "Table S55a Bayesian random-effects pool of the DNA gaps"),
    ("S55b Eth calibrated weights", "Table_S55b_ethiopia_dna_calibrated_weights.csv", "Table S55b Ethiopian DNA gaps with calibrated weights"),
    ("S56a Tanzania 2019 plots", "Table_S56a_tanzania_2019_decision_makers.csv", "Table S56a Tanzania 2019/20 plots by decision-makers"),
    ("S56b Tanzania 2019 gaps", "Table_S56b_tanzania_2019_decision_maker_gaps.csv", "Table S56b Tanzania 2019/20 gaps by decision-makers"),
    ("S57a Sign and misreporting", "Table_S57a_yield_sign_and_misreporting.csv", "Table S57a Sign-reversal spread and Ethiopian misreporting bound"),
    ("S57b Net returns", "Table_S57b_net_returns.csv", "Table S57b Gain in harvest value and value net of seed"),
    ("S57c Seed cost share", "Table_S57c_seed_cost_share.csv", "Table S57c Seed value as a share of harvest value"),
    ("S58a Asset misclassification", "Table_S58a_asset_misclassification.csv", "Table S58a Asset index against consumption for the poorest 40%, pooled over country-waves with both"),
    ("S58b Gender concentration", "Table_S58b_gender_concentration_test.csv", "Table S58b Test of the gender gap in Malawi and Tanzania against the rest"),
    ("S58c Odds ratios", "Table_S58c_odds_ratios.csv", "Table S58c Odds ratios by country"),
    ("S58d Tanzania waves", "Table_S58d_tanzania_waves.csv", "Table S58d Tanzanian gaps in every wave"),
    ("S58e Absolute remoteness", "Table_S58e_absolute_remoteness.csv", "Table S58e Pooled gaps with remoteness by absolute distance"),
    ("S59a DNA barley rule", "Table_S59a_dna_pooled_barley_rule.csv", "Table S59a Pooled DNA gaps with unnamed barley references counted"),
    ("S59b Nigeria no plot control", "Table_S59b_nigeria_without_plot_control.csv", "Table S59b Nigerian DNA gaps without the plot-count control"),
    ("S60a Error decomposition", "Table_S60a_error_decomposition.csv", "Table S60a Farmer report against DNA split into attenuation and differential error"),
    ("S60b Error decomposition pool", "Table_S60b_error_decomposition_pooled.csv", "Table S60b Pooled attenuation and differential-error parts"),
    ("S61a Coupon interactions", "Table_S61a_coupon_interactions.csv", "Table S61a Malawi female-manager gap with coupon interactions"),
    ("S61b Coupon subsamples", "Table_S61b_coupon_subsamples.csv", "Table S61b Malawi gaps within coupon and non-coupon households"),
    ("S61c Coupon receipt", "Table_S61c_coupon_receipt.csv", "Table S61c Malawi seed-coupon receipt by plot manager"),
    ("S62 Malawi village-household", "Table_S62_malawi_village_household.csv", "Table S62 Malawi gender gap within villages against within households"),
    ("S63a Gender log odds", "Table_S63a_gender_log_odds.csv", "Table S63a Heterogeneity of the gender gap on the log-odds scale"),
    ("S63b Conditional logit", "Table_S63b_conditional_logit.csv", "Table S63b Within-village conditional logits by country"),
    ("S63c Pool weights", "Table_S63c_pool_weights.csv", "Table S63c Weights in the pooled gender gap of the other four countries"),
    ("S64 Two poverty rankings", "Table_S64_two_poverty_rankings.csv", "Table S64 Survey poverty gap under consumption and asset rankings"),
    ("S65a Panel structure", "Table_S65a_panel_structure.csv", "Table S65a Units, waves and switches in the yield panel"),
    ("S65b Persistent errors", "Table_S65b_persistent_errors.csv", "Table S65b Reliability and corrected gain when misreporting persists within units"),
    ("S65c Yield women", "Table_S65c_yield_women.csv", "Table S65c Yield gain on women's units under further specifications"),
    ("S65d Net value", "Table_S65d_net_value.csv", "Table S65d Yield gain in net value per hectare, Ethiopia, Mali and Tanzania"),
    ("S66a Ethiopia barley rule", "Table_S66a_ethiopia_barley_rule.csv", "Table S66a Ethiopian three-crop gaps with unnamed barley references counted"),
    ("S66b Saved seed by type", "Table_S66b_saved_seed_by_type.csv", "Table S66b Ethiopian maize saved seed and purity by DNA match and poverty"),
    ("S66c ESS4 full sample", "Table_S66c_ess4_full_sample.csv", "Table S66c Ethiopian farmer-report gaps on the full ESS4 sample"),
    ("S67a Prior sensitivity", "Table_S67a_prior_sensitivity.csv", "Table S67a Bayesian pool of the DNA poverty gap under four prior scales"),
    ("S67b Nigeria roster", "Table_S67b_nigeria_roster.csv", "Table S67b Nigerian DNA households in and outside the variety roster"),
    ("S67c Seller tests adjusted", "Table_S67c_seller_bh.csv", "Table S67c Seed-supply interactions with Benjamini-Hochberg adjustment"),
]
NOTES = [
    "Gaps and estimates are differences in the probability of using improved seed, as proportions (-0.05 = 5 percentage points lower), unless the column gives another unit.",
    "95% lower and upper are 95% interval limits. 90% lower and upper are 90% limits. SE is the standard error.",
    "p is the unadjusted p-value. Adjusted p is the Benjamini-Hochberg adjusted p-value.",
    "Equivalence p columns give the p-value of the equivalence test at the margin shown, in percentage points.",
    "Poorest 40% are households in the two lowest wealth quintiles. Remote plots are the third of plots farthest from the nearest population centre.",
    "EA is an enumeration area (sampled village or urban block). Regions marked as not mapped have fewer than 8 EAs or 30 plots.",
    "Shares are proportions of plots unless stated otherwise. Values are rounded to four significant digits.",
]

BOLD = Font(name="Arial", bold=True, size=10)
BODY = Font(name="Arial", size=10)
HEAD_FILL = PatternFill("solid", fgColor="E7E6E6")


def value(s):
    if s == "":
        return None
    try:
        f = float(s)
    except ValueError:
        return s
    return int(f) if f.is_integer() and "." not in s and "e" not in s.lower() else f


wb = Workbook()
ws = wb.active
ws.title = "README"
ws["A1"] = TITLE
ws["A1"].font = BOLD
ws["A3"], ws["B3"] = "Sheet", "Title"
ws["A3"].font = ws["B3"].font = BOLD
r = 4
for sheet, _, title in SHEETS:
    ws.cell(r, 1, sheet).font = BODY
    ws.cell(r, 2, title).font = BODY
    r += 1
r += 1
ws.cell(r, 1, "Notes").font = BOLD
for note in NOTES:
    r += 1
    ws.cell(r, 1, note).font = BODY
ws.column_dimensions["A"].width = 28
ws.column_dimensions["B"].width = 120

for sheet, fname, title in SHEETS:
    with open(os.path.join(SRC, fname), newline="", encoding="utf-8") as f:
        rows = list(csv.reader(f))
    s = wb.create_sheet(sheet)
    s["A1"] = title
    s["A1"].font = BOLD
    for j, h in enumerate(rows[0], start=1):
        c = s.cell(3, j, h)
        c.font = BOLD
        c.fill = HEAD_FILL
        c.alignment = Alignment(wrap_text=True, vertical="top")
    for i, row in enumerate(rows[1:], start=4):
        for j, v in enumerate(row, start=1):
            s.cell(i, j, value(v)).font = BODY
    for j, h in enumerate(rows[0], start=1):
        width = max([len(h)] + [len(x[j - 1]) for x in rows[1:] if len(x) >= j])
        s.column_dimensions[s.cell(3, j).column_letter].width = min(max(10, width + 2), 60)
    s.freeze_panes = "A4"

wb.save(OUT)
print("wrote", OUT, len(SHEETS), "tables")
