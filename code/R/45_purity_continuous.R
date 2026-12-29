# Ethiopian maize: genetic purity of the matched improved variety as a continuous outcome, by poverty and gender,
# and seed source (saved from last season, bought, received) by poverty. Run after 04: Rscript code/R/45_purity_continuous.R
# Sample: fingerprinted maize plots linked to the ESS4 records (04, dna_linked.rds). Purity in percent (DNA match).
# Model: survey-weighted linear regression of purity on poorest 40%, female manager, log household size and region.
# Seed source: survey-weighted shares by poverty group. Intervals: 1,000 bootstrap draws of EAs.
suppressPackageStartupMessages(library(dplyr))
set.seed(20261229)
e <- readRDS("data/processed/dna_linked.rds")$eth |> filter(!is.na(purity_percent), !is.na(poorest40), !is.na(female_mgr), !is.na(log_hh)) |>
  mutate(region = factor(region), saved = as.integer(seedlasty == 1), bought = as.integer(seedpurch == 1), received = as.integer(seedrece == 1))
est <- function(z) {
  m <- lm(purity_percent ~ poorest40 + female_mgr + log_hh + region, data = z, weights = pw)
  sh <- function(v, g) weighted.mean(z[[v]][z$poorest40 == g], z$pw[z$poorest40 == g], na.rm = TRUE)
  c(poor = unname(coef(m)["poorest40"]), female = unname(coef(m)["female_mgr"]),
    mean_purity = weighted.mean(z$purity_percent, z$pw),
    saved_poor = sh("saved", 1), saved_other = sh("saved", 0), bought_poor = sh("bought", 1), bought_other = sh("bought", 0),
    received_poor = sh("received", 1), received_other = sh("received", 0))
}
e0 <- est(e); ids <- split(seq_len(nrow(e)), e$ea_id)
bs <- replicate(1000, tryCatch(est(e[unlist(ids[sample(names(ids), replace = TRUE)]), ]), error = function(x) rep(NA, length(e0))))
ci <- apply(bs, 1, quantile, c(.025, .975), na.rm = TRUE)
out <- data.frame(stat = names(e0), estimate = e0, lo = ci[1, ], hi = ci[2, ], n = nrow(e), eas = length(ids), row.names = NULL)
write.csv(out, "output/tables/eth_maize_purity_continuous.csv", row.names = FALSE)
print(out |> mutate(across(c(estimate, lo, hi), ~ round(.x, 3))))
