# Group tests for the access-gap models (primary wave of each country).
# Run from the SOCIAL_JUSTICE folder after 01: Rscript code/R/02b_group_tests.R
# Wald F test of each group term in the weighted logit of step 02 (regTermTest), and a
# Rao-Scott corrected chi-square of each group-by-adoption table (svychisq). BH across all tests.
suppressPackageStartupMessages({library(arrow); library(dplyr); library(survey)})
options(survey.lonely.psu = "adjust")
grp <- c("poorest40", "female_mgr", "youth_mgr", "remote")
d <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(primary) |>
  mutate(log_area = log(pmax(plot_area_GPS, 0.001)),
         strataid = ifelse(is.na(strataid), paste0("r_", admin_1_name), as.character(strataid)))
out <- list()
for (cw in split(d, d$country)) {
  cw <- cw[complete.cases(cw[, c("improved", grp, "log_area", "crop")]), ]
  des <- svydesign(ids = ~ea_id_merge, strata = ~strataid, weights = ~pw, data = cw, nest = TRUE)
  m <- svyglm(reformulate(c(grp, "crop", "log_area"), "improved"), design = des, family = quasibinomial())
  for (g in grp) {
    wt <- regTermTest(m, as.formula(paste0("~", g)))
    rs <- svychisq(as.formula(paste0("~improved + ", g)), des, statistic = "F")
    out[[paste(cw$country[1], g)]] <- data.frame(country = cw$country[1], wave = cw$wave[1], group = g,
      wald_F = wt$Ftest[1], wald_df = wt$df, wald_p = wt$p[1], rao_scott_F = unname(rs$statistic), rao_scott_p = rs$p.value)
  }
}
tests <- bind_rows(out) |> mutate(wald_p_bh = p.adjust(wald_p, "BH"), rao_scott_p_bh = p.adjust(rao_scott_p, "BH"))
write.csv(tests, "output/tables/gaps_group_tests.csv", row.names = FALSE)

