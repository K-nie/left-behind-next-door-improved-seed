# Rebuild every table and figure of the paper from the raw data.
# Run from the SOCIAL_JUSTICE folder: Rscript code/run_all.R
# Each script runs in its own environment, with R's default random number generator reset first,
# so that each script's set.seed() gives the same draws whatever ran before it.
# Times and any errors are written to output/run_all_log.txt.
scripts <- c(
  "01_build_plots.R", "17_regions.R", "02_access_gaps.R", "02b_group_tests.R", "03_maihda.R",
  "04_dna.R", "31_dna_purity.R", "06_crop_contrast.R", "07_yield_gains.R", "08a_ghana_subsidy.R", "08b_nigeria_fertiliser.R",
  "09_robustness.R", "30_revision_checks.R", "10_food_security.R", "10b_food_checks.R", "32_diet_revision.R", "34_round3_data_checks.R", "35_joint_management.R", "11_fairlie.R", "13_tests.R",
  "14_natural_units.R", "15_ghana_seed.R", "16_kenya.R", "17b_ea_shares.R", "17c_region_tests.R", "18_gender_measures.R",
  "20_within_village.R", "21_village_traits.R", "22_event_study.R", "22b_event_study_share50.R", "23_yield_aipw.R",
  "24_village_variance.R", "24b_village_eth.R", "25_village_gaps.R", "26_tests.R", "27_socioeconomic.R", "28_household_plots.R",
  "fig1_village_map.R", "fig2_village_gaps.R", "fig3_where_who.R", "fig3_dna.R", "fig5_yields.R",
  "fig6_food.R", "fig7_subsidy.R",
  "fig1_map.R", "figS2_map_bivariate.R", "figS3_region_clusters.R", "figS4_gaps_heatmap.R",
  "figS5_fairlie.R", "figS6_maihda.R", "figS7_crops.R", "figS8_alluvial.R", "figS9_event_study.R",
  "fig2_gaps.R", "fig4_yields.R", "33_round3_checks.R", "29_supp_tables.R",
  "04c_dna_three_crops.R", "36_yield_panel.R", "37_dna_pooled.R", "38_yield_panel_checks.R",
  "40_vouchers.R", "41_seed_supply.R", "42_dna_misclassification.R", "43_wealth_weighting.R", "44_yield_panel_more.R",
  "45_purity_continuous.R", "46_table1_use_rates.R", "48_robustness_more.R", "49_tanzania_joint.R", "39_supp_tables_fp.R", "47_supp_tables_rev.R", "50_supp_tables_more.R", "51_last_checks.R", "52_supp_tables_last.R", "53_round2.R", "54_supp_tables_round2.R",
  "fig3_dna_pooled.R", "fig4_yield_panel.R")
dir.create("data/processed", showWarnings = FALSE)
dir.create("output/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)
log <- "output/run_all_log.txt"
cat("script,seconds,status\n", file = log)
for (s in scripts) {
  t0 <- Sys.time()
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  st <- tryCatch({ sys.source(file.path("code/R", s), envir = new.env(parent = globalenv())); "ok" },
                 error = function(e) paste("error:", gsub("[\r\n,]", " ", conditionMessage(e))))
  sec <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
  cat(sprintf("%s,%d,%s\n", s, sec, st), file = log, append = TRUE)
  message(s, " ", sec, " s ", st)
}
writeLines(capture.output(sessionInfo()), "code/sessionInfo.txt")
