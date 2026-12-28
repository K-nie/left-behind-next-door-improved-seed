# Build the plot-level analysis file from the harmonised LSMS-ISA panel.
# Remote = top third of distance to the nearest population centre within the country-wave.
# Primary wave = latest wave with plot coordinates (needed for remoteness and the maps).
# Run from the SOCIAL_JUSTICE folder: Rscript code/R/01_build_plots.R
# Output: data/processed/plots_lsms6.parquet, output/tables/plots_lsms6_coverage.csv
suppressPackageStartupMessages({library(haven); library(dplyr); library(arrow)})
hd <- "data/raw/lsms_harmonised"
pl <- read_dta(file.path(hd, "Plot_dataset.dta")) |> zap_labels()
hh <- read_dta(file.path(hd, "Household_dataset.dta")) |> zap_labels()

# Weighted quintile groups within one country-wave.
wq <- function(x, w, k = 5) {
  ok <- !is.na(x) & !is.na(w); out <- rep(NA_integer_, length(x))
  o <- order(x[ok]); cw <- cumsum(w[ok][o]) / sum(w[ok])
  out[which(ok)[o]] <- pmin(k, floor(cw * k - 1e-9) + 1L); out
}

# Wealth: per-capita consumption quintile, rebuilt here for every country-wave.
# Where consumption is missing (Malawi W3-4, Mali W2, Nigeria W5), the asset index quintile is used.
# Checks against reverse causality (seed use raising same-wave consumption): the asset index quintile in every
# country-wave (poorest40_asset) and the quintile from the previous wave (poorest40_lag; consumption where available,
# else assets) for households observed in the previous wave.
# The harmonised asset index is a principal component whose sign is arbitrary. In some country-waves (Ethiopia 2018/19
# and 2021/22, Niger 2011) it falls with urban residence and consumption, so it is turned to rise with urban residence
# in every country-wave. Ties in the index (Ethiopia 2018/19 and 2021/22 have about 80 distinct values) are broken by
# per-capita consumption where it exists.
wq_tb <- function(x, tb, w, k = 5) {
  ok <- !is.na(x) & !is.na(w); out <- rep(NA_integer_, length(x))
  tb2 <- ifelse(is.na(tb), 0, tb); o <- order(x[ok], tb2[ok]); cw <- cumsum(w[ok][o]) / sum(w[ok])
  out[which(ok)[o]] <- pmin(k, floor(cw * k - 1e-9) + 1L); out
}
hh2 <- hh |>
  filter(!is.na(pw)) |>
  mutate(pc_cons = totcons_LCU / hh_size) |>
  group_by(country, wave) |>
  mutate(asset_sign = sign(cor(hh_asset_index, urban, use = "pairwise.complete.obs")),
         hh_asset_index = hh_asset_index * ifelse(is.na(asset_sign), 1, asset_sign)) |>
  mutate(q_cons = wq(pc_cons, pw), q_asset = wq_tb(hh_asset_index, pc_cons, pw),
         wealth_q = ifelse(is.na(q_cons), q_asset, q_cons),
         wealth_src = ifelse(is.na(q_cons), ifelse(is.na(q_asset), NA, "asset"), "consumption")) |>
  ungroup()
lagq <- hh2 |> transmute(country, wave = wave + 1, hh_id_merge, q_lag = ifelse(is.na(q_cons), q_asset, q_cons)) |>
  distinct(country, wave, hh_id_merge, .keep_all = TRUE)
hh2 <- hh2 |> left_join(lagq, by = c("country", "wave", "hh_id_merge")) |>
  select(country, wave, hh_id_merge, hh_size, pc_cons, hh_asset_index, q_cons, q_asset, q_lag,
         wealth_q, wealth_src, hh_primary_education, nonfarm_enterprise)

d <- pl |>
  filter(!is.na(improved), !is.na(pw)) |>
  left_join(hh2, by = c("country", "wave", "hh_id_merge")) |>
  group_by(country, wave) |>
  mutate(remote = as.integer(dist_popcenter >= quantile(dist_popcenter, 2/3, na.rm = TRUE)),
         has_gps = mean(!is.na(dist_popcenter)) > 0.9) |>
  group_by(country) |>
  mutate(latest = wave == max(wave), primary = wave == max(wave[has_gps])) |>
  ungroup() |>
  mutate(improved = as.integer(improved > 0),
         poorest40 = as.integer(wealth_q <= 2),
         poorest40_asset = as.integer(q_asset <= 2),
         poorest40_lag = as.integer(q_lag <= 2),
         female_mgr = as.integer(female_manager),
         youth_mgr = as.integer(age_manager < 35),
         crop = case_when(main_crop == "MAIZE" ~ "maize",
                          main_crop == "TUBERS / ROOT CROPS" ~ "roots_tubers",
                          main_crop %in% c("SORGHUM", "MILLET", "RICE", "WHEAT", "BARLEY") ~ "other_cereal",
                          main_crop == "BEANS AND OTHER LEGUMES" ~ "legume",
                          TRUE ~ "other")) |>
  select(country, wave, latest, primary, hh_id_merge, plot_id_merge, ea_id_merge, strataid, pw, admin_1_name,
         lat_modified, lon_modified, improved, crop, main_crop, female_mgr, age_manager, youth_mgr,
         wealth_q, wealth_src, poorest40, poorest40_asset, poorest40_lag, pc_cons, hh_asset_index, remote, dist_market, dist_popcenter,
         plot_area_GPS, yield_kg, inorganic_fertilizer, irrigated, plot_owned, plot_certificate,
         hh_size, hh_primary_education, urban)

# Plots far from their EA's main point. Panels keep the original EA code for households that moved, so their
# plots carry a new location. A plot more than 5 km from the EA's modal coordinate is flagged as moved and is left
# out of every village-level analysis (village fixed effects, village variance, multilevel and same-household models).
hav <- function(la1, lo1, la2, lo2) { r <- pi / 180; a <- sin((la2 - la1) * r / 2)^2 + cos(la1 * r) * cos(la2 * r) * sin((lo2 - lo1) * r / 2)^2; 2 * 6371 * asin(pmin(1, sqrt(a))) }
d <- d |> group_by(country, wave, ea_id_merge) |>
  mutate(pt = paste(round(lat_modified, 4), round(lon_modified, 4)),
         mode_pt = if (all(is.na(lat_modified))) NA_character_ else names(which.max(table(pt[!is.na(lat_modified)]))),
         ea_dist_km = hav(lat_modified, lon_modified, lat_modified[match(mode_pt, pt)], lon_modified[match(mode_pt, pt)]),
         moved = !is.na(ea_dist_km) & ea_dist_km > 5) |> ungroup() |> select(-pt, -mode_pt)
write_parquet(d, "data/processed/plots_lsms6.parquet")
mv <- d |> filter(primary) |> group_by(country) |> summarise(plots = n(), eas = n_distinct(ea_id_merge), moved_plots = sum(moved), moved_share = mean(moved),
  moved_households = n_distinct(hh_id_merge[moved]), median_km_moved = median(ea_dist_km[moved]), .groups = "drop")
write.csv(mv, "output/tables/moved_plots_by_country.csv", row.names = FALSE); print(as.data.frame(mv))
cov <- d |>
  group_by(country, wave) |>
  summarise(plots = n(), households = n_distinct(hh_id_merge), EAs = n_distinct(ea_id_merge),
            improved_weighted = round(weighted.mean(improved, pw), 3),
            wealth_source = paste(sort(unique(na.omit(wealth_src))), collapse = "+"),
            wealth_missing = round(mean(is.na(wealth_q)), 3),
            female_manager = round(mean(female_mgr, na.rm = TRUE), 3), .groups = "drop")
write.csv(cov, "output/tables/plots_lsms6_coverage.csv", row.names = FALSE)
print(as.data.frame(cov))

