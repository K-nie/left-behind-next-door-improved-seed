
# Village (EA) traits for the primary waves of the six LSMS-ISA countries, plus Ethiopia 2018/19 (wave 4)
# with its community questionnaire. Run from the SOCIAL_JUSTICE folder: Rscript code/R/21_village_traits.R
# Geography: EA mean distance to a town of 20,000+ people and to a market (Ethiopia, Nigeria only),
# elevation, agro-ecological zone, urban status. Rainfall: CHIRPS v2.0 monthly totals 2009-2024 at the EA point,
# summed to annual totals; mean and coefficient of variation. Wealth: weighted share of plots on the poorest 40%.
# Output: data/processed/ea_traits.csv, data/processed/ea_traits_eth_w4.csv
suppressPackageStartupMessages({library(haven); library(dplyr); library(arrow); library(terra)})
pl <- read_dta("data/raw/lsms_harmonised/Plot_dataset.dta",
  col_select = c(country, wave, plot_id_merge, hh_id_merge, ea_id_merge, elevation, agro_ecological_zone, dist_market, dist_popcenter, urban, lat_modified, lon_modified)) |> zap_labels()
d <- read_parquet("data/processed/plots_lsms6.parquet")
pr <- d |> group_by(country) |> mutate(keep = primary | (country == "Ethiopia" & wave == 4)) |> ungroup() |> filter(keep, !moved)
pr <- pr |> left_join(pl |> select(country, wave, plot_id_merge, hh_id_merge, elevation, agro_ecological_zone), by = c("country", "wave", "plot_id_merge", "hh_id_merge"))
mode1 <- function(v) { v <- v[!is.na(v)]; if (!length(v)) NA else as.numeric(names(sort(table(v), decreasing = TRUE))[1]) }
ea <- pr |> group_by(country, wave, ea_id_merge) |>
  summarise(lat = mean(lat_modified, na.rm = TRUE), lon = mean(lon_modified, na.rm = TRUE),
            plots = n(), urban = mean(urban, na.rm = TRUE),
            dist_town = mean(dist_popcenter, na.rm = TRUE), dist_market = mean(dist_market, na.rm = TRUE),
            elevation = mean(elevation, na.rm = TRUE), aez = mode1(agro_ecological_zone),
            ea_poor_share = weighted.mean(poorest40, pw, na.rm = TRUE),
            ea_improved = weighted.mean(improved, pw, na.rm = TRUE), .groups = "drop") |>
  mutate(across(c(dist_town, dist_market, elevation), ~ ifelse(is.nan(.x), NA, .x)))
# CHIRPS
pts <- vect(ea |> filter(!is.na(lat)) |> select(lon, lat) |> as.data.frame(), geom = c("lon", "lat"), crs = "EPSG:4326")
fs <- sort(list.files("data/raw/spatial/chirps", "tif.gz$", full.names = TRUE))
yr <- as.integer(substr(basename(fs), 13, 16))
M <- matrix(NA_real_, nrow(pts), length(fs))
for (k in seq_along(fs)) {
  tf <- tempfile(fileext = ".tif"); con <- gzfile(fs[k], "rb"); out <- file(tf, "wb")
  repeat { b <- readBin(con, "raw", 5e7); if (!length(b)) break; writeBin(b, out) }; close(con); close(out)
  r <- rast(tf); v <- extract(r, pts)[, 2]; v[v < 0] <- NA; M[, k] <- v; unlink(tf)
  if (k %% 24 == 0) cat("chirps", k, "\n")
}
ann <- sapply(sort(unique(yr)), function(y) rowSums(M[, yr == y, drop = FALSE]))
ok <- !is.na(ea$lat)
ea$rain_mean <- NA_real_; ea$rain_cv <- NA_real_
ea$rain_mean[ok] <- rowMeans(ann); ea$rain_cv[ok] <- apply(ann, 1, sd) / rowMeans(ann)
write.csv(ea, "data/processed/ea_traits.csv", row.names = FALSE)
# Ethiopia 2018/19 community questionnaire (rural EAs)
yn <- function(v) ifelse(v == 1, 1, ifelse(v == 2, 0, NA))
c4 <- read_dta("data/raw/ethiopia/ess4_2018/sect04_com_w4.dta") |> zap_labels() |>
  transmute(ea_id_merge = ea_id, road_paved = as.integer(cs4q01 == 1), dist_tar_road = cs4q02,
            weekly_market = yn(cs4q14), dist_weekly_market = ifelse(cs4q14 == 1, 0, cs4q15), dist_bank = cs4q44)
c5 <- read_dta("data/raw/ethiopia/ess4_2018/sect05_com_w4.dta") |> zap_labels() |> transmute(ea_id_merge = ea_id, cooperative = yn(cs5q09))
c6 <- read_dta("data/raw/ethiopia/ess4_2018/sect06_com_w4.dta") |> zap_labels() |>
  transmute(ea_id_merge = ea_id, extension_agent = yn(cs6q08), dist_extension = ifelse(cs6q08 == 1, 0, cs6q09),
            seed_source_public = ifelse(is.na(cs6q14), NA, as.integer(cs6q14 %in% c(1, 3))), seed_source_private = ifelse(is.na(cs6q14), NA, as.integer(cs6q14 == 2)),
            seed_dealers_more = as.integer(cs6q16b == 1), seed_dealers_fewer = as.integer(cs6q16b == 2))
com <- c4 |> full_join(c5, by = "ea_id_merge") |> full_join(c6, by = "ea_id_merge") |> distinct(ea_id_merge, .keep_all = TRUE)
eth <- ea |> filter(country == "Ethiopia", wave == 4) |> left_join(com, by = "ea_id_merge")
write.csv(eth, "data/processed/ea_traits_eth_w4.csv", row.names = FALSE)
print(ea |> group_by(country, wave) |> summarise(eas = n(), town = mean(!is.na(dist_town)), market = mean(!is.na(dist_market)),
  elev = mean(!is.na(elevation)), aez = mean(!is.na(aez)), rain = mean(!is.na(rain_mean)), .groups = "drop"))
print(colMeans(!is.na(eth[, names(com)[-1]])))

