# Tests of the new results.
# Run from the SOCIAL_JUSTICE folder after 10 and 11: Rscript code/R/13_tests.R
# (a) Lead test: next-wave improved seed share added to the HDDS model; a non-zero lead would point to
#     diet trends driving adoption rather than the reverse.
# (b) Leave one country out for the pooled HDDS model.
# (The linear check of the Fairlie decomposition now sits in 11_fairlie.R, on the same sample and covariates.)
suppressPackageStartupMessages({library(dplyr); library(arrow)})
source("code/R/fe_utils.R")
d0 <- readRDS("data/processed/household_panel_food.rds") |> filter(country %in% c("Ethiopia", "Malawi", "Nigeria", "Tanzania"), n_waves >= 2) |>
  mutate(imp_x_poor = imp_share * poor_base, imp_x_female = imp_share * female_head) |>
  group_by(country, hh_id_merge) |> arrange(wave, .by_group = TRUE) |> mutate(imp_lead = lead(imp_share)) |> ungroup()
xs <- c("imp_share", "imp_x_poor", "imp_x_female", "female_head", "hh_size", "log_farm")
lead_t <- fe_fit(d0, "HDDS", c(xs, "imp_lead")) |> mutate(test = "lead (households with a later wave)")
base_same <- fe_fit(filter(d0, !is.na(imp_lead)), "HDDS", xs) |> mutate(test = "baseline, same sample")
loo <- bind_rows(lapply(c("Ethiopia", "Malawi", "Nigeria", "Tanzania"), function(ct) fe_fit(filter(d0, country != ct), "HDDS", xs) |> mutate(test = paste("without", ct))))
fe_tests <- bind_rows(base_same, lead_t, loo) |> filter(term %in% c("imp_share", "imp_x_poor", "imp_x_female", "imp_lead"))
write.csv(fe_tests, "output/tables/food_security_tests.csv", row.names = FALSE)
