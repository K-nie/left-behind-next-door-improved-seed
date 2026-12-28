# Data checks asked for in the third review round (run after 32): Rscript code/R/34_round3_data_checks.R
# 1. Malawi input coupons: household received any input coupon in the season (IHPS ag_mod_e1, 2016 and 2019),
#    added to the Malawi diet model beside the fertiliser share.
# 2. Malawi head residence: months in the past 12 that the head was away from the household (hh_mod_b_19, hh_b07),
#    for male-headed households where women manage all plots, against other male-headed households, primary wave.
# 3. Diet score ceiling: share of households with 11 or 12 food groups by country and wave, and Ethiopia without
#    its last wave.
# 4. Households with both a diet score and consumption by country and wave.
suppressPackageStartupMessages({library(dplyr); library(arrow); library(haven)})
source("code/R/fe_utils.R")
cts <- c("Ethiopia", "Malawi", "Nigeria", "Tanzania")
d0 <- readRDS("data/processed/household_panel_food.rds") |> filter(country %in% cts, n_waves >= 2)
xs <- c("imp_share", "imp_x_poor", "imp_x_female", "female_head", "hh_size", "log_farm")
raw <- "data/raw/malawi/ihps"
cp <- bind_rows(
  read_dta(file.path(raw, "ag_mod_e1_16.dta"), col_select = c(y3_hhid, ag_e01)) |> transmute(id = y3_hhid, wave = 3, coupon = as.integer(zap_labels(ag_e01) == 1)),
  read_dta(file.path(raw, "ag_mod_e1_19.dta"), col_select = c(y4_hhid, ag_e01)) |> transmute(id = y4_hhid, wave = 4, coupon = as.integer(zap_labels(ag_e01) == 1))) |>
  group_by(id, wave) |> summarise(coupon = max(coupon, na.rm = TRUE), .groups = "drop") |> mutate(coupon = ifelse(is.finite(coupon), coupon, NA))
fz <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(country == "Malawi") |> group_by(wave, hh_id_merge) |>
  summarise(fert_share = mean(as.numeric(inorganic_fertilizer), na.rm = TRUE), .groups = "drop") |> mutate(fert_share = ifelse(is.nan(fert_share), NA, fert_share))
mw <- d0 |> filter(country == "Malawi") |> left_join(cp, by = c("hh_id_merge" = "id", "wave")) |> left_join(fz, by = c("wave", "hh_id_merge"))
cat("Malawi households by wave, matched to the coupon module:\n"); print(mw |> group_by(wave) |> summarise(n = n(), matched = sum(!is.na(coupon)), coupon_share = mean(coupon, na.rm = TRUE)))
lab <- function(z, ...) if (is.null(z)) NULL else mutate(z, ...)
cm <- bind_rows(lab(fe_fit(filter(mw, !is.na(coupon), !is.na(fert_share)), "HDDS", c(xs, "fert_share")), model = "fertiliser share, coupon sample"),
                lab(fe_fit(mw, "HDDS", c(xs, "coupon")), model = "coupon"),
                lab(fe_fit(mw, "HDDS", c(xs, "coupon", "fert_share")), model = "coupon and fertiliser share")) |> mutate(country = "Malawi")
write.csv(cm, "output/tables/food_security_coupon_check.csv", row.names = FALSE)
print(cm |> filter(term %in% c("imp_share", "coupon", "fert_share")) |> select(model, term, est, se, p, households))
# 2. head residence
hd <- read_dta("data/raw/lsms_harmonised/Individual_dataset.dta", col_select = c(country, wave, hh_id_merge, relationship_head, female)) |> zap_labels() |>
  filter(country == "Malawi", relationship_head == "Head") |> group_by(wave, hh_id_merge) |> summarise(female_head = as.integer(first(female)), .groups = "drop")
pl <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(country == "Malawi", primary, !moved, !is.na(female_mgr)) |>
  left_join(hd, by = c("wave", "hh_id_merge")) |> filter(female_head == 0)
ht <- pl |> group_by(hh_id_merge) |> summarise(plots = n(), all_female = all(female_mgr == 1), any_female = any(female_mgr == 1), .groups = "drop") |>
  mutate(type = case_when(all_female ~ "women manage all plots", any_female ~ "women and men manage plots", TRUE ~ "men manage all plots"))
ro <- read_dta(file.path(raw, "hh_mod_b_19.dta"), col_select = c(y4_hhid, hh_b04, hh_b07)) |> zap_labels() |> filter(hh_b04 == 1) |>
  transmute(hh_id_merge = y4_hhid, head_months = hh_b07, head_months_label = 'months away') |> group_by(hh_id_merge) |> slice(1) |> ungroup()
hr <- ht |> left_join(ro, by = "hh_id_merge") |> group_by(type) |>
  summarise(households = n(), matched = sum(!is.na(head_months)), head_away_6plus = mean(head_months >= 6, na.rm = TRUE),
            head_away_any = mean(head_months > 0, na.rm = TRUE), median_months = median(head_months, na.rm = TRUE), .groups = "drop")
write.csv(hr, "output/tables/malawi_head_residence.csv", row.names = FALSE); print(hr)
# 3. ceiling and Ethiopia without its last wave
ce <- d0 |> filter(!is.na(HDDS)) |> group_by(country, wave) |> summarise(households = n(), mean = mean(HDDS), share_11_12 = mean(HDDS >= 11), share_12 = mean(HDDS == 12), .groups = "drop")
write.csv(ce, "output/tables/hdds_ceiling.csv", row.names = FALSE); print(ce)
et <- d0 |> filter(country == "Ethiopia"); lw <- max(et$wave)
ew <- bind_rows(lab(fe_fit(et, "HDDS", xs), model = "all waves"), lab(fe_fit(filter(et, wave != lw) |> group_by(hh_id_merge) |> filter(n() >= 2) |> ungroup(), "HDDS", xs), model = paste("without wave", lw)))
write.csv(ew, "output/tables/food_security_ethiopia_last_wave.csv", row.names = FALSE); print(ew |> filter(term == "imp_share") |> select(model, est, se, p, households))
# 4. both outcomes
bo <- d0 |> group_by(country, wave) |> summarise(households = n(), with_hdds = sum(!is.na(HDDS)), with_cons = sum(!is.na(log_pc_cons)), both = sum(!is.na(HDDS) & !is.na(log_pc_cons)), .groups = "drop")
write.csv(bo, "output/tables/food_outcome_counts.csv", row.names = FALSE); print(bo)
