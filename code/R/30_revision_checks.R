# Checks asked for in the second review round, on the primary-wave plots.
# Run from the SOCIAL_JUSTICE folder after 01 and 09: Rscript code/R/30_revision_checks.R
# (1) Poverty gap with same-wave wealth on the plots that link to the previous wave, beside the previous-wave gap,
#     pooled and by country. Predetermined proxies: no primary education in the household, and the smallest 40% of
#     farms by area in the previous wave.
# (2) Rank correlation of the harmonised asset index with per-capita consumption, per country-wave, as released and
#     after orientation (the index is reversed where it falls with urban residence).
# (3) Pooled gaps with population weights (survey weights not rescaled within country).
# (4) Gaps by main crop group, pooled across countries with country fixed effects.
# (5) Where non-adopters live: the share of poor and of female-managed non-adopting plots in the third of villages
#     with the lowest use, by country (moved households left out).
# Pooled models are the survey-weighted logits of 09_robustness.R (country fixed effects, EA clusters).
suppressPackageStartupMessages({library(arrow); library(dplyr); library(survey); library(marginaleffects); library(haven)})
options(survey.lonely.psu = "adjust")
all <- read_parquet("data/processed/plots_lsms6.parquet") |>
  mutate(log_area = log(pmax(plot_area_GPS, 0.001)), ea_id_merge = paste(country, ea_id_merge))
pr <- all |> filter(primary) |> group_by(country) |> mutate(w = pw / sum(pw)) |> ungroup()
fit <- function(x, vars, label, wv = "w", fe = "country", controls = TRUE) {
  x <- x[complete.cases(x[, c("improved", vars, "log_area", wv)]), ]
  des <- svydesign(ids = ~ea_id_merge, weights = reformulate(wv), data = x)
  extra <- c(if (length(unique(x[[fe]])) > 1) fe, if (controls && length(unique(x$crop)) > 1) "crop", if (controls) "log_area")
  m <- svyglm(reformulate(c(vars, extra), "improved"), design = des, family = quasibinomial())
  a <- avg_slopes(m, variables = vars, wts = x[[wv]])
  data.frame(check = label, term = a$term, ame = a$estimate, lo = a$conf.low, hi = a$conf.high, p = a$p.value, plots = nrow(x))
}
oth <- c("female_mgr", "youth_mgr", "remote")
# (1) linked sample
lk <- pr |> filter(!is.na(poorest40_lag), !is.na(poorest40))
res <- list(fit(lk, c("poorest40", oth), "Linked plots, same-wave wealth"), fit(lk, c("poorest40_lag", oth), "Linked plots, previous-wave wealth"))
for (ct in sort(unique(lk$country))) {
  x <- lk[lk$country == ct, ]
  res[[length(res) + 1]] <- fit(x, c("poorest40", oth), paste(ct, "linked plots, same-wave wealth"))
  res[[length(res) + 1]] <- fit(x, c("poorest40_lag", oth), paste(ct, "linked plots, previous-wave wealth"))
}
prev <- all |> group_by(country, wave, hh_id_merge) |> summarise(farm_ha = sum(plot_area_GPS, na.rm = TRUE), .groups = "drop") |>
  group_by(country, wave) |> mutate(small_farm = as.integer(farm_ha <= quantile(farm_ha, 0.4, na.rm = TRUE))) |> ungroup() |>
  transmute(country, wave = wave + 1, hh_id_merge, small_farm_lag = small_farm)
pr <- pr |> left_join(prev, by = c("country", "wave", "hh_id_merge")) |> mutate(no_primary = as.integer(hh_primary_education == 0))
res[[length(res) + 1]] <- fit(pr, c("no_primary", oth), "No primary education in the household")
res[[length(res) + 1]] <- fit(pr |> filter(!is.na(small_farm_lag)), c("small_farm_lag", oth), "Smallest 40% of farms in the previous wave")
# (3) population weights
res[[length(res) + 1]] <- fit(pr, c("poorest40", oth), "Population weights (not rescaled within country)", wv = "pw")
pw_out <- bind_rows(res); write.csv(pw_out, "output/tables/wealth_and_weight_checks.csv", row.names = FALSE)
print(pw_out |> mutate(across(c(ame, lo, hi), ~ round(100 * .x, 1)), p = signif(p, 2)))
# (2) asset index and consumption
hh <- read_dta("data/raw/lsms_harmonised/Household_dataset.dta", col_select = c(country, wave, hh_asset_index, totcons_LCU, hh_size, urban)) |> zap_labels()
ac <- hh |> mutate(pc = totcons_LCU / hh_size) |> group_by(country, wave) |>
  summarise(households = sum(!is.na(hh_asset_index)), rho_released = suppressWarnings(cor(hh_asset_index, pc, method = "spearman", use = "pairwise.complete.obs")),
            sign_urban = sign(cor(hh_asset_index, urban, use = "pairwise.complete.obs")), distinct_values = n_distinct(hh_asset_index), .groups = "drop") |>
  mutate(rho_oriented = rho_released * sign_urban)
write.csv(ac, "output/tables/asset_index_consumption.csv", row.names = FALSE); print(as.data.frame(ac), digits = 3)
# (4) by crop
cr <- lapply(sort(unique(pr$crop)), function(k) { x <- pr[pr$crop == k, ]; if (nrow(x) < 1000) return(NULL)
  o <- fit(x, c("poorest40", oth), paste("Main crop:", k)); o$share_improved <- weighted.mean(x$improved, x$w, na.rm = TRUE); o })
cr <- bind_rows(cr); write.csv(cr, "output/tables/gaps_by_crop.csv", row.names = FALSE)
print(cr |> mutate(across(c(ame, lo, hi), ~ round(100 * .x, 1)), p = signif(p, 2)))
# (5) non-adopters by village use
v0 <- pr |> filter(!moved, !is.na(improved))
eat <- v0 |> group_by(country, ea_id_merge) |> summarise(ea_use = weighted.mean(improved, pw), .groups = "drop") |>
  group_by(country) |> mutate(tercile = ntile(ea_use, 3)) |> ungroup()
v <- v0 |> left_join(eat, by = c("country", "ea_id_merge"))
na_ <- v |> filter(improved == 0) |> group_by(country) |>
  summarise(nonadopting_plots = n(),
            poor_in_lowest_third = weighted.mean(tercile[poorest40 %in% 1] == 1, pw[poorest40 %in% 1]),
            female_in_lowest_third = weighted.mean(tercile[female_mgr %in% 1] == 1, pw[female_mgr %in% 1]),
            all_in_lowest_third = weighted.mean(tercile == 1, pw), .groups = "drop")
pool <- v |> filter(improved == 0) |> group_by(country) |> mutate(w = pw / sum(pw)) |> ungroup() |>
  summarise(country = "Pooled (countries weighted equally)", nonadopting_plots = n(),
            poor_in_lowest_third = weighted.mean(tercile[poorest40 %in% 1] == 1, w[poorest40 %in% 1]),
            female_in_lowest_third = weighted.mean(tercile[female_mgr %in% 1] == 1, w[female_mgr %in% 1]),
            all_in_lowest_third = weighted.mean(tercile == 1, w))
na_ <- bind_rows(na_, pool); write.csv(na_, "output/tables/nonadopters_by_village_use.csv", row.names = FALSE); print(as.data.frame(na_), digits = 3)
