# Main-text Table 1: samples and improved seed use by group. Run after 01, 04 and 04c: Rscript code/R/46_table1_use_rates.R
# Survey samples: primary waves, plots with complete covariates (as in 02), survey-weighted shares.
# DNA samples: Ethiopia (maize, barley, sorghum; 95% purity rule; survey-weighted) and Nigeria (cassava roster households,
# any fingerprinted plot matched to an improved clone; unweighted). Shares by DNA and by farmer report.
suppressPackageStartupMessages({library(dplyr); library(arrow)})
pr <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(primary) |>
  filter(!is.na(improved), !is.na(poorest40), !is.na(female_mgr), !is.na(youth_mgr), !is.na(remote), !is.na(plot_area_GPS))
sv <- pr |> group_by(country, wave) |>
  summarise(plots = n(), households = n_distinct(hh_id_merge), eas = n_distinct(ea_id_merge),
            wealth = paste(sort(unique(wealth_src)), collapse = "/"),
            all = weighted.mean(improved, pw), poor = weighted.mean(improved[poorest40 == 1], pw[poorest40 == 1]),
            other = weighted.mean(improved[poorest40 == 0], pw[poorest40 == 0]),
            female = weighted.mean(improved[female_mgr == 1], pw[female_mgr == 1]),
            male = weighted.mean(improved[female_mgr == 0], pw[female_mgr == 0]), .groups = "drop") |>
  mutate(source = "farmer report", measure = "farmer report")
eth <- readRDS("data/processed/eth_dna_three_crops.rds") |> filter(!is.na(sr), !is.na(dna95), !is.na(poorest40), !is.na(female_mgr), !is.na(log_hh))
nga <- readRDS("data/processed/dna_linked.rds")$nga |> filter(in_roster, !is.na(poorest40), !is.na(female_head), !is.na(log_hh), !is.na(state))
shr <- function(z, y, g, w) c(all = weighted.mean(z[[y]], z[[w]]), poor = weighted.mean(z[[y]][z$poorest40 == 1], z[[w]][z$poorest40 == 1]),
                              other = weighted.mean(z[[y]][z$poorest40 == 0], z[[w]][z$poorest40 == 0]),
                              female = weighted.mean(z[[y]][z[[g]] == 1], z[[w]][z[[g]] == 1]), male = weighted.mean(z[[y]][z[[g]] == 0], z[[w]][z[[g]] == 0]))
dn <- bind_rows(
  data.frame(country = "Ethiopia DNA sample", wave = NA, plots = nrow(eth), households = n_distinct(eth$household_id), eas = n_distinct(eth$ea_id),
             wealth = "consumption", t(shr(eth, "dna95", "female_mgr", "pw")), source = "DNA", measure = "DNA"),
  data.frame(country = "Ethiopia DNA sample", wave = NA, plots = nrow(eth), households = n_distinct(eth$household_id), eas = n_distinct(eth$ea_id),
             wealth = "consumption", t(shr(eth, "sr", "female_mgr", "pw")), source = "DNA", measure = "farmer report"),
  data.frame(country = "Nigeria DNA sample", wave = NA, plots = NA, households = nrow(nga), eas = n_distinct(nga$EnumerationID),
             wealth = "asset", t(shr(mutate(nga, w1 = 1), "dna_any", "female_head", "w1")), source = "DNA", measure = "DNA"),
  data.frame(country = "Nigeria DNA sample", wave = NA, plots = NA, households = nrow(nga), eas = n_distinct(nga$EnumerationID),
             wealth = "asset", t(shr(mutate(nga, w1 = 1), "sr_improved", "female_head", "w1")), source = "DNA", measure = "farmer report"))
t1 <- bind_rows(sv, dn)
write.csv(t1, "output/tables/table1_use_rates.csv", row.names = FALSE)
print(t1 |> mutate(across(c(all, poor, other, female, male), ~ round(100 * .x, 1))) |> as.data.frame())
