# Access gaps on Ethiopian maize plots expressed as yield (a table; associational). Ethiopia only, so the gap and the
# yield gain come from the same fingerprinted plots.
# Run from the SOCIAL_JUSTICE folder after 04: Rscript code/R/14_natural_units.R
# Yield cost per maize plot = gap in the share of plots with DNA-improved seed (purity >= 95%) x (exp(gain) - 1) x the
# median yield of plots that are not DNA-improved (kg/ha). The zone-minus-EA difference in gain is also bootstrapped.
#   Gap: survey-weighted logit average marginal effect, adjusted for the other group, log household size and region (as in 04).
#   Gain: survey-weighted regression of log crop-cut yield on DNA status and the two groups (plots with yield > 0), with
#   zone fixed effects (as model A of 07) or with EA fixed effects (weighted within-EA demeaning).
# Gap and gain are estimated on the same resample in each of 2,000 EA cluster bootstrap draws, so their covariance is kept.
# The farmer-report gaps are not converted: a yield gain applies to seed that is improved by DNA.
# No diet translation: the diet estimates are within-household associations, not effects.
suppressPackageStartupMessages({library(dplyr)})
RNGkind("Mersenne-Twister", "Inversion", "Rejection"); set.seed(20261222)
eth <- readRDS("data/processed/dna_linked.rds")$eth |> filter(!is.na(poorest40), !is.na(female_mgr)) |>
  mutate(zone_id = factor(paste(region, zone)), ly = ifelse(yield_kg_ha > 0, log(yield_kg_ha), NA))
base <- median(eth$yield_kg_ha[eth$dna95 == 0 & eth$yield_kg_ha > 0], na.rm = TRUE)
ame <- function(x, g, o) {
  m <- suppressWarnings(glm(reformulate(c(g, o, "log_hh", "region"), "dna95"), family = quasibinomial(), data = x, weights = pw / mean(pw)))
  a <- x; b <- x; a[[g]] <- 1; b[[g]] <- 0
  weighted.mean(predict(m, a, type = "response") - predict(m, b, type = "response"), x$pw)
}
wdm <- function(v, g, w) v - ave(v * w, g, FUN = sum) / ave(w, g, FUN = sum)
gains <- function(x) {
  y <- x[!is.na(x$ly), ]
  zone <- coef(lm(ly ~ dna95 + poorest40 + female_mgr + zone_id, y, weights = pw))["dna95"]
  d <- data.frame(ly = wdm(y$ly, y$ea_id, y$pw), dna = wdm(y$dna95, y$ea_id, y$pw), p = wdm(y$poorest40, y$ea_id, y$pw), f = wdm(y$female_mgr, y$ea_id, y$pw))
  ea <- coef(lm(ly ~ 0 + dna + p + f, d, weights = y$pw))["dna"]
  c(zone = unname(zone), ea = unname(ea))
}
stat <- function(x) {
  gp <- ame(x, "poorest40", "female_mgr"); gf <- ame(x, "female_mgr", "poorest40"); gn <- gains(x)
  out <- c(gap_poorest40 = gp, gap_female_mgr = gf, gain_zone = gn[["zone"]], gain_ea = gn[["ea"]], gain_zone_minus_ea = gn[["zone"]] - gn[["ea"]])
  for (g in c("poorest40", "female_mgr")) for (k in c("zone", "ea"))
    out[paste("kg", g, k, sep = "_")] <- out[[paste0("gap_", g)]] * base * (exp(gn[[k]]) - 1)
  out
}
e0 <- stat(eth); ids <- split(seq_len(nrow(eth)), eth$ea_id)
bs <- replicate(2000, stat(eth[unlist(ids[sample(names(ids), replace = TRUE)]), ]))
q <- apply(bs, 1, quantile, c(.025, .975), na.rm = TRUE)
res <- data.frame(quantity = names(e0), estimate = e0, lo = q[1, ], hi = q[2, ], se = apply(bs, 1, sd, na.rm = TRUE), row.names = NULL)
tab <- bind_rows(lapply(c("poorest40", "female_mgr"), function(g) bind_rows(lapply(c("zone", "ea"), function(k) {
  r <- res[res$quantity == paste("kg", g, k, sep = "_"), ]
  data.frame(source = "Ethiopia maize, DNA", group = g, gain_model = ifelse(k == "zone", "zone fixed effects", "EA fixed effects"),
             gap = e0[[paste0("gap_", g)]], gain_log = e0[[paste0("gain_", k)]], base_kg_ha = base,
             yield_kg_ha = r$estimate, lo = r$lo, hi = r$hi) }))))
write.csv(tab, "output/tables/natural_units.csv", row.names = FALSE)
write.csv(res, "output/tables/natural_units_components.csv", row.names = FALSE)
print(tab, digits = 3); print(res, digits = 3)
