# Improved seed and household food security: within-household panel models.
# Run from the SOCIAL_JUSTICE folder after 01: Rscript code/R/10_food_security.R
# Outcomes: household dietary diversity score (HDDS, 0-12) and log per-capita consumption (total;
# the harmonised file has no separate food aggregate). Exposure: area-weighted share of the household's
# plots under improved seed. Interactions with baseline poorest 40% (first wave observed) and female head.
# Two-way fixed effects (household; region x wave) by alternating projections; SEs clustered by EA (CR1).
# Households seen in at least two waves; countries with repeated households and the outcome.
# Female head enters as a main effect too (headship can change between waves). Plot weights use the
# household median area where a plot area is missing. BH correction across the improved-seed terms, by outcome.
# These are associations within households over time, not causal effects of adoption.
suppressPackageStartupMessages({library(haven); library(dplyr); library(arrow)})
hh <- read_dta("data/raw/lsms_harmonised/Household_dataset.dta") |> zap_labels()
ind <- read_dta("data/raw/lsms_harmonised/Individual_dataset.dta") |> zap_labels()
head <- ind |> filter(relationship_head == "Head") |> group_by(country, wave, hh_id_merge) |>
  summarise(female_head = as.integer(first(female)), .groups = "drop")
pl <- read_parquet("data/processed/plots_lsms6.parquet")
pa <- pl |> group_by(country, wave, hh_id_merge) |>
  summarise(imp_share = weighted.mean(improved, coalesce(pmax(plot_area_GPS, 0.001), median(plot_area_GPS, na.rm = TRUE), 1)),
            farm_ha = sum(plot_area_GPS, na.rm = TRUE), poorest40 = first(poorest40), .groups = "drop")
d0 <- hh |> inner_join(pa, by = c("country", "wave", "hh_id_merge")) |> left_join(head, by = c("country", "wave", "hh_id_merge")) |>
  mutate(log_pc_cons = log(totcons_LCU / hh_size), log_farm = log(pmax(farm_ha, 0.01)), region_wave = paste(country, admin_1, wave)) |>
  group_by(country, hh_id_merge) |> arrange(wave, .by_group = TRUE) |>
  mutate(poor_base = first(poorest40), n_waves = n()) |> ungroup()

source("code/R/fe_utils.R")
xs_int <- c("imp_share", "imp_x_poor", "imp_x_female", "female_head", "hh_size", "log_farm")
d0 <- d0 |> mutate(imp_x_poor = imp_share * poor_base, imp_x_female = imp_share * female_head)
out <- list()
for (ct in c("Ethiopia", "Malawi", "Nigeria", "Tanzania")) for (y in c("HDDS", "log_pc_cons")) {
  x <- filter(d0, country == ct, n_waves >= 2)
  if (sum(!is.na(x[[y]])) < 500 || length(unique(x$wave[!is.na(x[[y]])])) < 2) next
  out[[paste(ct, y)]] <- fe_fit(x, y, xs_int) |> mutate(country = ct, outcome = y)
}
pooled <- d0 |> filter(country %in% c("Ethiopia", "Malawi", "Nigeria", "Tanzania"), n_waves >= 2)
for (y in c("HDDS", "log_pc_cons")) out[[paste("Pooled", y)]] <- fe_fit(pooled, y, xs_int) |> mutate(country = "Pooled", outcome = y)
fs <- bind_rows(out) |> group_by(outcome) |> mutate(p_bh = ifelse(term %in% c("imp_share", "imp_x_poor", "imp_x_female"), NA, NA)) |> ungroup()
key <- fs$term %in% c("imp_share", "imp_x_poor", "imp_x_female")
fs$p_bh[key] <- ave(fs$p[key], fs$outcome[key], FUN = function(p) p.adjust(p, "BH"))
write.csv(fs, "output/tables/food_security_fe.csv", row.names = FALSE)
saveRDS(d0, "data/processed/household_panel_food.rds")

