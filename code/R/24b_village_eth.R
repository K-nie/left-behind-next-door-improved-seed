# Ethiopia 2018/19 (wave 4): EA variance in improved seed use explained by geography, rainfall and the community questionnaire.
# Run from the SOCIAL_JUSTICE folder after 21: Rscript code/R/24b_village_eth.R
# Logit with EA random intercepts; plots with group indicators, main crop and log area. PCV = drop in EA variance from the base model.
suppressPackageStartupMessages({library(arrow); library(dplyr); library(lme4)})
ctl <- glmerControl(optimizer = "bobyqa", calc.derivs = FALSE); vea <- function(m) as.numeric(VarCorr(m)$ea)
et <- read.csv("data/processed/ea_traits_eth_w4.csv", colClasses = c(ea_id_merge = "character"))
pe <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(country == "Ethiopia", wave == 4) |>
  mutate(log_area = log(pmax(plot_area_GPS, 0.001)), ea = ea_id_merge) |>
  filter(!is.na(poorest40), !is.na(female_mgr), !is.na(youth_mgr), !is.na(remote)) |>
  left_join(et |> select(-country, -wave, -plots, -urban, -lat, -lon, -dist_market, -dist_town), by = "ea_id_merge") |>
  mutate(log_town = log1p(dist_popcenter), elev_km = elevation / 1000, aez_f = factor(aez), rain_m = rain_mean / 1000,
         log_tar = log1p(dist_tar_road), log_wmkt = log1p(dist_weekly_market), log_bank = log1p(dist_bank), log_ext = log1p(dist_extension))
com <- c("road_paved", "log_tar", "log_wmkt", "log_bank", "cooperative", "log_ext", "seed_source_public", "seed_source_private", "seed_dealers_more", "seed_dealers_fewer")
pe <- pe[complete.cases(pe[, c("improved", "crop", "log_area", "log_town", "elev_km", "aez_f", "rain_m", "rain_cv", com)]), ]
be <- "improved ~ poorest40 + female_mgr + youth_mgr + remote + crop + log_area"
ge <- c("log_town", "elev_km", "aez_f", "rain_m", "rain_cv")
fe <- function(add) glmer(as.formula(paste(be, if (length(add)) paste("+", paste(add, collapse = " + ")) else "", "+ (1 | ea)")), data = pe, family = binomial, control = ctl)
e0 <- fe(character(0)); e1 <- fe(ge); e2 <- fe(c(ge, com)); e3 <- fe(com)
ev <- c(base = vea(e0), geography_rain = vea(e1), community = vea(e3), all = vea(e2))
eth <- data.frame(model = names(ev), ea_var = ev, pcv = 1 - ev / ev[1], plots = nrow(pe), eas = length(unique(pe$ea)))
write.csv(eth, "output/tables/village_variance_eth_community.csv", row.names = FALSE); print(eth)
cx <- summary(e2)$coefficients; cx <- cx[rownames(cx) %in% c(com, ge, "poorest40", "female_mgr", "youth_mgr", "remote"), ]
write.csv(data.frame(term = rownames(cx), cx, row.names = NULL), "output/tables/village_eth_community_effects.csv", row.names = FALSE); print(round(cx, 3))

