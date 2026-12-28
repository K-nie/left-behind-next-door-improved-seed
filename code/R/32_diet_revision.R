# Checks of the diet models asked for in the second review round (run after 10 and 10b):
# Rscript code/R/32_diet_revision.R
# 1. Interview-month fixed effects: the household's modal post-harvest interview month (planting visit where the
#    harvest month is missing), entered as country x calendar-month dummies beside the household and region x wave effects.
# 2. Mean and SD of the dietary diversity score (7-day recall of 12 food groups in the harmonised file) by country and wave,
#    and the within-household SD of the improved-seed share among households whose share changed.
# 3. The association scaled to an observed change: coefficient x median absolute within-household change in the share,
#    among households whose share changed between waves.
# 4. Leads and lags of the share: HDDS on the current share with the previous-wave or the next-wave share (separate
#    models), household and region x wave effects, for panels with three or more waves (Ethiopia 2011-2015, Nigeria, Tanzania; Malawi has two waves of HDDS).
# 5. Malawi with the share of plots given inorganic fertiliser added, with and without month effects.
suppressPackageStartupMessages({library(dplyr); library(arrow); library(haven)})
source("code/R/fe_utils.R")
cts <- c("Ethiopia", "Malawi", "Nigeria", "Tanzania")
d0 <- readRDS("data/processed/household_panel_food.rds") |> filter(country %in% cts, n_waves >= 2)
pdm <- read_dta("data/raw/lsms_harmonised/Plot_dataset.dta", col_select = c(country, wave, hh_id_merge, harvest_interview_month, planting_interview_month)) |>
  zap_labels() |> mutate(month = coalesce(as.numeric(harvest_interview_month), as.numeric(planting_interview_month))) |>
  filter(!is.na(month)) |> count(country, wave, hh_id_merge, month) |> group_by(country, wave, hh_id_merge) |> slice_max(n, n = 1, with_ties = FALSE) |>
  ungroup() |> select(-n)
fz <- read_parquet("data/processed/plots_lsms6.parquet") |> group_by(country, wave, hh_id_merge) |>
  summarise(fert_share = mean(as.numeric(inorganic_fertilizer), na.rm = TRUE), .groups = "drop") |> mutate(fert_share = ifelse(is.nan(fert_share), NA, fert_share))
d0 <- d0 |> left_join(pdm, by = c("country", "wave", "hh_id_merge")) |> left_join(fz, by = c("country", "wave", "hh_id_merge"))
months <- d0 |> filter(!is.na(month)) |> distinct(country, month) |> arrange(country, month) |> group_by(country) |> slice(-1) |> ungroup()
for (i in seq_len(nrow(months))) { v <- paste0("m_", months$country[i], "_", months$month[i]); d0[[v]] <- as.integer(d0$country == months$country[i] & d0$month %in% months$month[i]) }
mvars <- grep("^m_", names(d0), value = TRUE)
xs <- c("imp_share", "imp_x_poor", "imp_x_female", "female_head", "hh_size", "log_farm")
lab <- function(z, ...) if (is.null(z)) NULL else mutate(z, ...)
# month dummies that the household and region x wave effects already absorb are dropped (pivoted QR after demeaning)
keep_ind <- function(x, base_vars, cand, y = "HDDS") {
  x <- x[complete.cases(x[, c(y, base_vars, cand, "ea_id_merge", "region_wave")]), ]
  x <- x |> mutate(h = paste(country, hh_id_merge)) |> group_by(h) |> filter(n() >= 2) |> ungroup()
  Z <- demean2(as.matrix(x[, c(base_vars, cand)]), x$h, x$region_wave)
  q <- qr(Z, tol = 1e-7); k <- q$pivot[seq_len(q$rank)]
  intersect(cand, colnames(Z)[k])
}
out <- list()
for (ct in c(cts, "Pooled")) {
  x <- if (ct == "Pooled") d0 else filter(d0, country == ct)
  mv <- mvars[sapply(mvars, function(v) var(x[[v]], na.rm = TRUE) > 0)]
  xm <- filter(x, !is.na(month))
  out[[paste(ct, "same sample")]] <- lab(fe_fit(xm, "HDDS", xs), country = ct, model = "base, households with a month")
  mv <- keep_ind(xm, xs, mv)
  out[[paste(ct, "month")]] <- lab(fe_fit(xm, "HDDS", c(xs, mv)), country = ct, model = "interview-month effects") |> lab(month_terms = length(mv))
  if (ct == "Malawi") {
    out[["Malawi fert"]] <- lab(fe_fit(x, "HDDS", c(xs, "fert_share")), country = ct, model = "fertiliser share")
    mv2 <- keep_ind(xm, c(xs, "fert_share"), mv)
    out[["Malawi fert month"]] <- lab(fe_fit(xm, "HDDS", c(xs, "fert_share", mv2)), country = ct, model = "fertiliser share and month effects")
  }
}
mo <- bind_rows(out) |> filter(!grepl("^m_", term))
write.csv(mo, "output/tables/food_security_month_checks.csv", row.names = FALSE)
print(mo |> filter(term == "imp_share") |> select(country, model, est, se, p, households) |> mutate(across(c(est, se), ~ round(.x, 3)), p = signif(p, 2)))
# 2-3. descriptives and observed change
ds <- d0 |> filter(!is.na(HDDS)) |> group_by(country, wave) |> summarise(households = n(), hdds_mean = mean(HDDS), hdds_sd = sd(HDDS), .groups = "drop")
ch <- d0 |> filter(!is.na(HDDS), !is.na(imp_share)) |> group_by(country, hh_id_merge) |> filter(n() >= 2) |>
  summarise(range = max(imp_share) - min(imp_share), within_sd = sd(imp_share), .groups = "drop") |> filter(range > 0) |>
  group_by(country) |> summarise(changers = n(), median_abs_change = median(range), mean_within_sd = mean(within_sd), .groups = "drop")
base <- read.csv("output/tables/food_security_fe.csv") |> filter(outcome == "HDDS", term == "imp_share", country %in% cts) |> select(country, est, se)
ch <- ch |> left_join(base, by = "country") |> mutate(hdds_per_observed_change = est * median_abs_change, lo = (est - 1.96 * se) * median_abs_change, hi = (est + 1.96 * se) * median_abs_change)
ch <- ch |> left_join(ds |> group_by(country) |> summarise(hdds_sd_pooled_waves = mean(hdds_sd)), by = "country") |> mutate(in_sd = hdds_per_observed_change / hdds_sd_pooled_waves)
write.csv(ds, "output/tables/hdds_descriptives.csv", row.names = FALSE); write.csv(ch, "output/tables/food_security_observed_change.csv", row.names = FALSE)
print(as.data.frame(ds), digits = 3); print(as.data.frame(ch), digits = 3)
# 4. leads and lags of the share
ll <- d0 |> mutate(panel = ifelse(country == "Ethiopia" & wave >= 4, "Ethiopia 2018-2021", ifelse(country == "Ethiopia", "Ethiopia 2011-2015", country))) |>
  filter(panel %in% c("Ethiopia 2011-2015", "Nigeria", "Tanzania")) |> group_by(country, hh_id_merge) |> arrange(wave, .by_group = TRUE) |>
  mutate(share_lag = ifelse(lag(wave) == wave - 1, lag(imp_share), NA), share_lead = ifelse(lead(wave) == wave + 1, lead(imp_share), NA)) |> ungroup()
# Few households are seen in three consecutive waves with the outcome, so the lag and the lead enter separate models.
lo <- list()
for (pn in c("Ethiopia 2011-2015", "Nigeria", "Tanzania", "Pooled")) {
  x <- if (pn == "Pooled") ll else filter(ll, panel == pn)
  ctl <- c("female_head", "hh_size", "log_farm")
  lo[[paste(pn, "lag")]] <- lab(fe_fit(filter(x, !is.na(share_lag)), "HDDS", c("share_lag", "imp_share", ctl)), panel = pn, model = "previous-wave share added")
  lo[[paste(pn, "lead")]] <- lab(fe_fit(filter(x, !is.na(share_lead)), "HDDS", c("imp_share", "share_lead", ctl)), panel = pn, model = "next-wave share added")
}
lo <- bind_rows(lo)
if (nrow(lo)) {
  write.csv(lo, "output/tables/food_security_leads_lags.csv", row.names = FALSE)
  print(lo |> filter(term %in% c("share_lag", "imp_share", "share_lead")) |> select(panel, model, term, est, se, p, households) |> mutate(across(c(est, se), ~ round(.x, 3)), p = signif(p, 2)))
} else cat("No panel has enough households for the lag or lead models.\n")
