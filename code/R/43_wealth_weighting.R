# Pooled survey gaps under three weighting schemes, for all six countries and for the four country-waves whose
# wealth groups come from consumption (Ethiopia, Niger, Nigeria, Tanzania; Malawi 2019 and Mali 2018/19 use the
# asset index). Run from the SOCIAL_JUSTICE folder after 01 and 02: Rscript code/R/43_wealth_weighting.R
# Equal country weights: pooled logit, survey weights rescaled to sum to one within each country (as 09).
# Population weights: the same model with survey weights not rescaled.
# Inverse variance: fixed-effect pool of the country average marginal effects from 02.
suppressPackageStartupMessages({library(arrow); library(dplyr); library(survey); library(marginaleffects)})
options(survey.lonely.psu = "adjust")
pr <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(primary) |>
  mutate(log_area = log(pmax(plot_area_GPS, 0.001)), ea_id_merge = paste(country, ea_id_merge)) |>
  group_by(country) |> mutate(w_eq = pw / sum(pw)) |> ungroup()
print(pr |> distinct(country, wave, wealth_src))
vars <- c("poorest40", "female_mgr", "youth_mgr", "remote")
fit <- function(x, wv, label) {
  x <- x[complete.cases(x[, c("improved", vars, "log_area")]), ]; x$w <- x[[wv]]
  des <- svydesign(ids = ~ea_id_merge, weights = ~w, data = x)
  m <- svyglm(reformulate(c(vars, "country", "crop", "log_area"), "improved"), design = des, family = quasibinomial())
  a <- avg_slopes(m, variables = vars, wts = x$w)
  data.frame(scheme = label, term = a$term, ame = a$estimate, lo = a$conf.low, hi = a$conf.high, p = a$p.value, plots = nrow(x))
}
cons_c <- c("Ethiopia", "Niger", "Nigeria", "Tanzania")
cw <- read.csv("output/tables/gaps_ame_by_country_wave.csv") |> filter(primary) |> filter(group %in% vars)
iv <- function(z, label) z |> group_by(term = group) |> summarise(w = list(1 / se^2), ame = sum(ame / se^2) / sum(1 / se^2), se = sqrt(1 / sum(1 / se^2)), .groups = "drop") |>
  transmute(scheme = label, term, ame, lo = ame - 1.96 * se, hi = ame + 1.96 * se, p = 2 * pnorm(-abs(ame / se)), plots = NA)
r <- bind_rows(
  fit(pr, "w_eq", "equal country weights") |> mutate(sample = "six countries"),
  fit(pr, "pw", "population weights") |> mutate(sample = "six countries"),
  iv(cw, "inverse variance") |> mutate(sample = "six countries"),
  fit(filter(pr, country %in% cons_c), "w_eq", "equal country weights") |> mutate(sample = "four countries ranked by consumption"),
  fit(filter(pr, country %in% cons_c), "pw", "population weights") |> mutate(sample = "four countries ranked by consumption"),
  iv(filter(cw, country %in% cons_c), "inverse variance") |> mutate(sample = "four countries ranked by consumption"))
write.csv(r, "output/tables/gaps_weighting_schemes.csv", row.names = FALSE)
print(r |> filter(term %in% c("poorest40", "female_mgr")) |> mutate(across(c(ame, lo, hi), ~ round(100 * .x, 1)), p = signif(p, 2)))
