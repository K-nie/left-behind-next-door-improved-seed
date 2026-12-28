# Checks on the within-household yield estimates of 36.
# Run from the SOCIAL_JUSTICE folder after 36 and 07: Rscript code/R/38_yield_panel_checks.R
# (a) Equivalence of the poorest-40% and women's differences in gain (two one-sided tests at 0.10 and 0.15 log points).
# (b) Weights of the two-way fixed-effects estimate (de Chaisemartin and D'Haultfoeuille 2020): D residualised on
#     household-crop and region-by-wave fixed effects; weights on treated observations are proportional to the residual.
#     Reported: share of treated observations with a negative weight and the sum of negative weights.
# (c) Direction of bias from misreported seed: on Ethiopian DNA-fingerprinted maize plots with crop-cut yields, log yield
#     is regressed on the DNA measure and, separately, on the farmer report, with EA fixed effects, and the difference of
#     the two gains is taken. Intervals from 1,000 bootstrap draws of EAs.
suppressPackageStartupMessages({library(dplyr); library(arrow)})
source("code/R/fe_utils.R"); set.seed(20261228)
fe <- read.csv("output/tables/yield_panel_twfe.csv")
tost <- function(b, s, m) max(pnorm((b + m) / s, lower.tail = FALSE), pnorm((b - m) / s))
eq <- fe |> filter(model == "interact", country == "Pooled", term %in% c("Dpoor", "Dfem")) |>
  rowwise() |> mutate(p_equiv_0.10 = tost(est, se, 0.10), p_equiv_0.15 = tost(est, se, 0.15)) |> ungroup()
dm <- read.csv("output/tables/yield_panel_didm_groupdiff.csv") |> rowwise() |>
  mutate(p_equiv_0.10 = tost(est, se, 0.10), p_equiv_0.15 = tost(est, se, 0.15)) |> ungroup()
# (b) weights
p <- read_parquet("data/processed/plots_lsms6.parquet") |>
  filter(country != "Niger", yield_kg > 0, plot_area_GPS > 0, !is.na(improved), !is.na(main_crop)) |> mutate(hh = paste(country, hh_id_merge))
h <- p |> group_by(country, hh, main_crop, wave, admin_1_name) |>
  summarise(sh = weighted.mean(improved, plot_area_GPS), .groups = "drop") |>
  mutate(D = as.integer(sh >= 0.5), hc = paste(hh, main_crop), region_wave = paste(country, admin_1_name, wave)) |>
  group_by(hc) |> filter(n() >= 2) |> ungroup()
r <- as.vector(demean2(matrix(h$D), h$hc, h$region_wave))
tr <- h$D == 1; wts <- r[tr] / sum(r[tr])
wt <- data.frame(treated_obs = sum(tr), share_negative = mean(wts < 0), sum_negative = sum(wts[wts < 0]))
# (c) attenuation from Ethiopian DNA maize crop cuts
e <- readRDS("data/processed/dna_linked.rds")$eth |> filter(yield_kg_ha > 0, !is.na(sr), !is.na(dna95)) |> mutate(ly = log(yield_kg_ha))
bfe <- function(z, v) { Z <- demean2(cbind(z$ly, z[[v]]), z$ea_id, z$ea_id, it = 2); sum(Z[, 1] * Z[, 2]) / sum(Z[, 2]^2) }
est <- function(z) c(dna = bfe(z, "dna95"), sr = bfe(z, "sr"))
e0 <- est(e); ids <- split(seq_len(nrow(e)), e$ea_id)
bs <- replicate(1000, { k <- sample(names(ids), replace = TRUE); z <- e[unlist(ids[k]), ]; z$ea_id <- rep(seq_along(k), lengths(ids[k])); est(z) })
q <- function(v) unname(quantile(v, c(0.025, 0.975), na.rm = TRUE))
att <- data.frame(plots = nrow(e), eas = length(ids),
  gain_dna = e0["dna"], gain_dna_lo = q(bs["dna", ])[1], gain_dna_hi = q(bs["dna", ])[2],
  gain_report = e0["sr"], gain_report_lo = q(bs["sr", ])[1], gain_report_hi = q(bs["sr", ])[2],
  report_minus_dna = e0["sr"] - e0["dna"], diff_lo = q(bs["sr", ] - bs["dna", ])[1], diff_hi = q(bs["sr", ] - bs["dna", ])[2], row.names = NULL)
write.csv(bind_rows(eq |> mutate(estimator = "two-way fixed effects"), dm |> mutate(estimator = "switchers only")), "output/tables/yield_panel_equivalence.csv", row.names = FALSE)
write.csv(wt, "output/tables/yield_panel_twfe_weights.csv", row.names = FALSE)
write.csv(att, "output/tables/yield_panel_misreporting.csv", row.names = FALSE)
print(eq |> select(term, est, se, p_equiv_0.10, p_equiv_0.15)); print(dm |> select(contrast, est, se, p_equiv_0.10, p_equiv_0.15)); print(wt); print(att)
