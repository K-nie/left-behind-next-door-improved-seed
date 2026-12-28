# Checks of the diet models (run after 10_food_security.R): Rscript code/R/10b_food_checks.R
# 1. Country estimates of the improved-seed share and a test that the four are equal (Cochran Q, I-squared).
# 2. Added time-varying controls: share of plots with inorganic fertiliser, household shock, non-farm enterprise.
#    The harmonised file has no interview month or subsidy receipt.
# 3. HDDS and log per-capita consumption on a common sample (households with both outcomes).
# 4. Lead test by country: next-wave improved share added (households observed in three or more waves).
# 5. Survey-weighted fit, and errors clustered on the household's first-wave EA (tracked movers keep one cluster).
suppressPackageStartupMessages({library(dplyr); library(arrow)})
source("code/R/fe_utils.R")
d0 <- readRDS("data/processed/household_panel_food.rds")
fz <- read_parquet("data/processed/plots_lsms6.parquet") |> group_by(country, wave, hh_id_merge) |>
  summarise(fert_share = mean(as.numeric(inorganic_fertilizer), na.rm = TRUE), .groups = "drop")
cts <- c("Ethiopia", "Malawi", "Nigeria", "Tanzania")
d0 <- d0 |> left_join(fz, by = c("country", "wave", "hh_id_merge")) |> filter(country %in% cts, n_waves >= 2) |>
  group_by(country, hh_id_merge) |> arrange(wave, .by_group = TRUE) |>
  mutate(imp_lead = lead(imp_share), ea_base = first(ea_id_merge), fert_share = ifelse(is.nan(fert_share), NA, fert_share)) |> ungroup()
xs <- c("imp_share", "imp_x_poor", "imp_x_female", "female_head", "hh_size", "log_farm")
xs2 <- c(xs, "fert_share", "hh_shock", "nonfarm_enterprise")
lab <- function(z, ...) if (is.null(z)) NULL else mutate(z, ...)
out <- list()
for (ct in cts) {
  x <- filter(d0, country == ct)
  out[[paste(ct, "base")]] <- lab(fe_fit(x, "HDDS", xs), country = ct, model = "base")
  out[[paste(ct, "controls")]] <- lab(fe_fit(x, "HDDS", xs2), country = ct, model = "added controls")
  out[[paste(ct, "weighted")]] <- lab(fe_fit(x, "HDDS", xs, weights = "pw"), country = ct, model = "survey-weighted")
  out[[paste(ct, "base EA")]] <- lab(fe_fit(x, "HDDS", xs, cluster = "ea_base"), country = ct, model = "first-wave EA clusters")
  cs <- filter(x, !is.na(HDDS), !is.na(log_pc_cons))
  out[[paste(ct, "common H")]] <- lab(fe_fit(cs, "HDDS", xs), country = ct, model = "common sample, HDDS")
  out[[paste(ct, "common C")]] <- lab(fe_fit(cs, "log_pc_cons", xs), country = ct, model = "common sample, consumption")
  ld <- filter(x, !is.na(imp_lead))
  out[[paste(ct, "lead")]] <- lab(fe_fit(ld, "HDDS", c(xs, "imp_lead")), country = ct, model = "lead test")
}
for (m in list(list("base", xs, NULL, "ea_id_merge"), list("added controls", xs2, NULL, "ea_id_merge"), list("survey-weighted", xs, "pw", "ea_id_merge"), list("first-wave EA clusters", xs, NULL, "ea_base")))
  out[[paste("Pooled", m[[1]])]] <- lab(fe_fit(d0, "HDDS", m[[2]], weights = m[[3]], cluster = m[[4]]), country = "Pooled", model = m[[1]])
cs <- filter(d0, !is.na(HDDS), !is.na(log_pc_cons))
out[["Pooled common H"]] <- lab(fe_fit(cs, "HDDS", xs), country = "Pooled", model = "common sample, HDDS")
out[["Pooled common C"]] <- lab(fe_fit(cs, "log_pc_cons", xs), country = "Pooled", model = "common sample, consumption")
chk <- bind_rows(out); write.csv(chk, "output/tables/food_security_checks.csv", row.names = FALSE)
b <- chk |> filter(model == "base", term == "imp_share", country %in% cts)
wt <- 1 / b$se^2; pooled_iv <- sum(wt * b$est) / sum(wt); Q <- sum(wt * (b$est - pooled_iv)^2); df <- nrow(b) - 1
het <- data.frame(countries = nrow(b), Q = Q, df = df, p = pchisq(Q, df, lower.tail = FALSE), I2 = max(0, (Q - df) / Q), iv_pooled = pooled_iv, iv_se = sqrt(1 / sum(wt)))
write.csv(het, "output/tables/food_security_heterogeneity.csv", row.names = FALSE)

