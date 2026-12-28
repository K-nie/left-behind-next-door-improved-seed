# Share of plots with improved seed in each enumeration area, primary waves, for the village maps (Fig. 1, Fig. 3a).
# Survey-weighted share of plots per EA, with the EA's displaced coordinates from the harmonised plot file.
# Run from the SOCIAL_JUSTICE folder: Rscript code/R/17b_ea_shares.R
# Output: data/processed/ea_improved_seed_6countries.csv
suppressPackageStartupMessages({library(haven); library(dplyr); library(arrow)})
pl <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(primary, !moved)
ids <- read_dta("data/raw/lsms_harmonised/Plot_dataset.dta",
                col_select = c(country, wave, plot_id_merge, ea_id_obs)) |> zap_labels() |> distinct()
ea <- pl |>
  left_join(ids, by = c("country", "wave", "plot_id_merge")) |>
  filter(!is.na(lat_modified), !is.na(lon_modified), !is.na(improved), !is.na(pw)) |>
  group_by(country, wave, ea_id_obs) |>
  summarise(lat = first(lat_modified), lon = first(lon_modified),
            improved = weighted.mean(improved, pw), plots = n(), .groups = "drop") |>
  select(ea_id_obs, lat, lon, improved, plots, country, wave)
write.csv(ea, "data/processed/ea_improved_seed_6countries.csv", row.names = FALSE)
print(count(ea, country, wave))
