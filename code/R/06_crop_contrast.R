# Access gaps for maize (seed bought each season) against cassava (stem cuttings passed farm to farm).
# Run from the SOCIAL_JUSTICE folder after 01: Rscript code/R/06_crop_contrast.R
# Crop-level improved status from the harmonised plot-crop file; plot and household covariates from 01.
# Primary wave of each country with at least 300 cassava and 300 maize plot-crops; only Nigeria (Wave 4) qualifies.
# Weighted logit per crop with the four groups, log plot area and state fixed effects (states from 17_regions.R); AME per group; difference
# (cassava minus maize) with a 95% interval from 500 bootstrap draws of EAs within strata.
suppressPackageStartupMessages({library(haven); library(arrow); library(dplyr)})
set.seed(20261222)
grp <- c("poorest40", "female_mgr", "youth_mgr", "remote")
pc <- read_dta("data/raw/lsms_harmonised/Plotcrop_dataset.dta",
               col_select = c(country, wave, crop_name, hh_id_merge, plot_id_merge, improved), encoding = "latin1") |> zap_labels() |>
  mutate(crop_u = toupper(iconv(crop_name, "latin1", "UTF-8", sub = "")),
         crop2 = case_when(grepl("CASSAVA", crop_u) ~ "cassava", grepl("MAIZE", crop_u) ~ "maize", TRUE ~ NA_character_)) |>
  filter(!is.na(crop2), !is.na(improved)) |>
  group_by(country, wave, hh_id_merge, plot_id_merge, crop2) |> summarise(improved_crop = as.integer(max(improved) > 0), .groups = "drop")
d <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(primary) |>
  select(country, wave, hh_id_merge, plot_id_merge, ea_id_merge, strataid, admin_1_name, pw, all_of(grp), plot_area_GPS) |>
  inner_join(pc, by = c("country", "wave", "hh_id_merge", "plot_id_merge")) |>
  left_join(readRDS("data/processed/plots_primary_regions.rds") |> distinct(country, wave, hh_id_merge, plot_id_merge, region), by = c("country", "wave", "hh_id_merge", "plot_id_merge")) |>
  mutate(log_area = log(pmax(plot_area_GPS, 0.001)), strataid = ifelse(is.na(strataid), paste0("r_", admin_1_name), as.character(strataid))) |>
  filter(if_all(all_of(c(grp, "log_area", "region")), ~ !is.na(.x)))
cnt <- d |> count(country, crop2); print(cnt)
ame <- function(x) {
  m <- suppressWarnings(glm(improved_crop ~ poorest40 + female_mgr + youth_mgr + remote + log_area + factor(region),
                            family = quasibinomial(), data = x, weights = pw / mean(pw)))
  sapply(grp, function(g) { a <- x; b <- x; a[[g]] <- 1; b[[g]] <- 0
    weighted.mean(predict(m, a, type = "response") - predict(m, b, type = "response"), x$pw) })
}
keep <- cnt |> group_by(country) |> filter(n() == 2, all(n >= 300)) |> pull(country) |> unique()
res <- list()
for (ct in keep) {
  x <- filter(d, country == ct)
  est <- function(z) { m <- ame(filter(z, crop2 == "maize")); r <- ame(filter(z, crop2 == "cassava")); c(m, r, r - m) }
  e0 <- est(x); ea <- x |> distinct(ea_id_merge, strataid); idx <- split(seq_len(nrow(x)), x$ea_id_merge)
  bs <- replicate(500, { s <- ea |> group_by(strataid) |> slice_sample(prop = 1, replace = TRUE) |> pull(ea_id_merge); est(x[unlist(idx[as.character(s)]), ]) })
  k <- length(grp)
  res[[ct]] <- data.frame(country = ct, wave = x$wave[1], group = grp, plots_maize = sum(x$crop2 == "maize"), plots_cassava = sum(x$crop2 == "cassava"),
    improved_maize = weighted.mean(x$improved_crop[x$crop2 == "maize"], x$pw[x$crop2 == "maize"]),
    improved_cassava = weighted.mean(x$improved_crop[x$crop2 == "cassava"], x$pw[x$crop2 == "cassava"]),
    gap_maize = e0[1:k], gap_cassava = e0[(k + 1):(2 * k)], diff = e0[(2 * k + 1):(3 * k)],
    diff_lo = apply(bs[(2 * k + 1):(3 * k), , drop = FALSE], 1, quantile, .025, na.rm = TRUE),
    diff_hi = apply(bs[(2 * k + 1):(3 * k), , drop = FALSE], 1, quantile, .975, na.rm = TRUE))
}
cc <- bind_rows(res); write.csv(cc, "output/tables/gaps_maize_vs_cassava.csv", row.names = FALSE)

