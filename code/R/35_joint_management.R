# Joint plot management and head absence from the source files of two primary waves (run after 01):
# Rscript code/R/35_joint_management.R
# Malawi IHPS 2019 (ag_mod_d: crop decision maker ag_d01, another decision maker ag_d01_1, second ag_d01_2a;
#   roster hh_mod_b: sex hh_b03, relationship hh_b04, months away hh_b07)
# Nigeria GHS-Panel 2018/19 (sect11a1 planting: plot decision makers s11aq6a-d; roster sect1_harvest:
#   sex s1q2, relationship s1q3, months living in the household in the past 12 months s1q8a)
# 1. Plots by management type (sole male, sole female, joint with both sexes, joint same sex) and how the
#    harmonised female-manager code treats them.
# 2. Gap in improved seed use by management type against sole male plots: survey-weighted linear model with main
#    crop and log plot area, errors clustered by EA, moved households left out.
# 3. Head absence by household type in male-headed households (Nigeria; Malawi is in 34).
suppressPackageStartupMessages({library(dplyr); library(arrow); library(haven); library(survey)})
options(survey.lonely.psu = "adjust")
pl <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(primary, country %in% c("Malawi", "Nigeria"), !moved, !is.na(improved), !is.na(pw)) |>
  mutate(log_area = log(pmax(plot_area_GPS, 0.001)))
mw <- "data/raw/malawi/ihps"; ng <- "data/raw/nigeria/ghsp_w4"
# Malawi
rm_ <- read_dta(file.path(mw, "hh_mod_b_19.dta"), col_select = c(y4_hhid, id_code, hh_b03, hh_b04, hh_b07)) |> zap_labels() |>
  transmute(hh = y4_hhid, id = as.numeric(id_code), female = as.integer(hh_b03 == 2), head = hh_b04 == 1, away = hh_b07)
dm <- read_dta(file.path(mw, "ag_mod_d_19.dta"), col_select = c(y4_hhid, gardenid, plotid, ag_d01, ag_d01_1, ag_d01_2a)) |> zap_labels() |>
  transmute(hh = y4_hhid, plot_id_merge = paste(y4_hhid, gardenid, plotid, sep = "-"), d1 = as.numeric(ag_d01), d2 = ifelse(ag_d01_1 %in% 1, as.numeric(ag_d01_2a), NA))
# Nigeria
rn <- read_dta(file.path(ng, "sect1_harvestw4.dta"), col_select = c(hhid, indiv, s1q2, s1q3, s1q8a)) |> zap_labels() |>
  transmute(hh = as.character(hhid), id = as.numeric(indiv), female = as.integer(s1q2 == 2), head = s1q3 == 1, away = 12 - s1q8a)
dn <- read_dta(file.path(ng, "sect11a1_plantingw4.dta"), col_select = c(hhid, plotid, s11aq6a, s11aq6b)) |> zap_labels() |>
  transmute(hh = as.character(hhid), plot_id_merge = paste(hhid, plotid, sep = "-"), d1 = as.numeric(s11aq6a), d2 = as.numeric(s11aq6b))
typ <- function(dm, ro, ctry) {
  dm |> left_join(rename(ro, d1 = id, f1 = female) |> select(hh, d1, f1), by = c("hh", "d1")) |>
    left_join(rename(ro, d2 = id, f2 = female) |> select(hh, d2, f2), by = c("hh", "d2")) |>
    mutate(country = ctry, d2 = ifelse(!is.na(d2) & d2 == d1, NA, d2),
           mtype = case_when(is.na(f1) ~ NA_character_, is.na(d2) & f1 == 0 ~ "sole male", is.na(d2) & f1 == 1 ~ "sole female",
                             !is.na(f2) & f1 != f2 ~ "joint, both sexes", !is.na(f2) ~ "joint, same sex", TRUE ~ NA_character_)) |>
    select(country, plot_id_merge, mtype)
}
ty <- bind_rows(typ(dm, rm_, "Malawi"), typ(dn, rn, "Nigeria")) |> distinct(country, plot_id_merge, .keep_all = TRUE)
x <- pl |> left_join(ty, by = c("country", "plot_id_merge"))
cat("Plots matched to a management type:\n"); print(x |> group_by(country) |> summarise(plots = n(), matched = sum(!is.na(mtype))))
ct <- x |> filter(!is.na(mtype)) |> group_by(country, mtype) |>
  summarise(plots = n(), share = sum(pw), harmonised_female = weighted.mean(female_mgr, pw, na.rm = TRUE), improved = weighted.mean(improved, pw), .groups = "drop") |>
  group_by(country) |> mutate(share = share / sum(share)) |> ungroup()
write.csv(ct, "output/tables/joint_management_counts.csv", row.names = FALSE); print(ct, width = 200)
gp <- bind_rows(lapply(c("Malawi", "Nigeria"), function(cn) {
  z <- x |> filter(country == cn, !is.na(mtype), is.finite(log_area)) |> mutate(mtype = relevel(factor(mtype), ref = "sole male"))
  ds <- svydesign(ids = ~ea_id_merge, weights = ~pw, data = z)
  m <- svyglm(improved ~ mtype + factor(main_crop) + log_area, design = ds)
  k <- grep("^mtype", names(coef(m))); ci <- confint(m)[k, , drop = FALSE]
  data.frame(country = cn, term = sub("^mtype", "", names(coef(m))[k]), est = coef(m)[k], lo = ci[, 1], hi = ci[, 2],
             p = summary(m)$coefficients[k, 4], plots = nrow(z), eas = n_distinct(z$ea_id_merge), row.names = NULL) }))
write.csv(gp, "output/tables/joint_management_gaps.csv", row.names = FALSE); print(gp |> mutate(across(c(est, lo, hi), ~ round(100 * .x, 1))))
# head absence, Nigeria male-headed households by plot management (harmonised manager code)
hd <- rn |> filter(head) |> group_by(hh) |> slice(1) |> ungroup()
hn <- x |> filter(country == "Nigeria", !is.na(female_mgr)) |> group_by(hh = hh_id_merge) |>
  summarise(all_female = all(female_mgr == 1), any_female = any(female_mgr == 1), .groups = "drop") |>
  inner_join(hd, by = "hh") |> filter(female == 0) |>
  mutate(type = case_when(all_female ~ "women manage all plots", any_female ~ "women and men manage plots", TRUE ~ "men manage all plots")) |>
  group_by(type) |> summarise(households = n(), head_away_6plus = mean(away >= 6, na.rm = TRUE), head_away_any = mean(away > 0, na.rm = TRUE), .groups = "drop") |>
  mutate(country = "Nigeria")
mh <- read.csv("output/tables/malawi_head_residence.csv") |> select(type, households, head_away_6plus, head_away_any) |> mutate(country = "Malawi")
ha <- bind_rows(mh, hn); write.csv(ha, "output/tables/head_residence.csv", row.names = FALSE); print(ha)
