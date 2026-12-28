# Access gaps in improved seed by group, per country-wave.
# Run from the SOCIAL_JUSTICE folder: Rscript code/R/02_access_gaps.R
# Design: survey weights, strata, EA clusters (survey package). Plot is the unit.
# Gaps: average marginal effects (marginaleffects) of poorest 40%, female manager,
# manager under 35 and remote (top third of market distance), adjusted for each other,
# main crop and log plot area. Wealth-related inequality: Erreygers index.
suppressPackageStartupMessages({library(arrow); library(dplyr); library(survey); library(marginaleffects)})
options(survey.lonely.psu = "adjust")
d <- read_parquet("data/processed/plots_lsms6.parquet") |>
  mutate(log_area = log(pmax(plot_area_GPS, 0.001)),
         wealth_cont = NA_real_,
         # a few plots lack a stratum code; they take their region as stratum
         strataid = ifelse(is.na(strataid), paste0("r_", admin_1_name), as.character(strataid)))

# One wealth scale per country-wave: consumption where every household has it, else the asset index (turned in 01 to rise with urban residence).
d <- d |> group_by(country, wave) |> mutate(wealth_cont = if (all(!is.na(pc_cons))) pc_cons else hh_asset_index) |> ungroup()
erreygers <- function(dd) {
  dd <- dd[!is.na(dd$wealth_cont), ]
  o <- order(dd$wealth_cont); w <- dd$pw[o] / sum(dd$pw)
  r <- numeric(nrow(dd)); r[o] <- cumsum(w) - w / 2
  dd$R <- r
  vR <- sum(dd$pw * (dd$R - weighted.mean(dd$R, dd$pw))^2) / sum(dd$pw)
  des <- svydesign(ids = ~ea_id_merge, strata = ~strataid, weights = ~pw, data = dd, nest = TRUE)
  f <- svyglm(improved ~ R, design = des)
  b <- coef(f)["R"]; se <- sqrt(vcov(f)["R", "R"])
  c(E = unname(8 * vR * b), E_se = unname(8 * vR * se))
}

grp <- c("poorest40", "female_mgr", "youth_mgr", "remote")
res <- list(); raw <- list(); ei <- list()
for (cw0 in split(d, list(d$country, d$wave), drop = TRUE)) {
  gg <- if (all(is.na(cw0$remote))) setdiff(grp, "remote") else grp
  cw <- cw0[complete.cases(cw0[, c("improved", gg, "log_area", "crop")]), ]
  ctry <- cw$country[1]; wv <- cw$wave[1]
  cw$crop <- relevel(factor(cw$crop), ref = names(sort(table(cw$crop), decreasing = TRUE))[1])
  des <- svydesign(ids = ~ea_id_merge, strata = ~strataid, weights = ~pw, data = cw, nest = TRUE)
  m <- svyglm(reformulate(c(gg, "crop", "log_area"), "improved"),
              design = des, family = quasibinomial())
  a <- avg_slopes(m, variables = gg, wts = cw$pw)
  res[[paste(ctry, wv)]] <- data.frame(country = ctry, wave = wv, primary = cw$primary[1], plots = nrow(cw), group = a$term,
                                       ame = a$estimate, se = a$std.error, p = a$p.value,
                                       lo = a$conf.low, hi = a$conf.high)
  for (g in gg) {
    s <- svyby(~improved, as.formula(paste0("~", g)), des, svymean)
    raw[[paste(ctry, wv, g)]] <- data.frame(country = ctry, wave = wv, group = g,
                                            level = s[[g]], share = s$improved, se = SE(s))
  }
  ei[[paste(ctry, wv)]] <- data.frame(country = ctry, wave = wv, t(erreygers(cw)))
}
gaps <- bind_rows(res) |> group_by(primary) |> mutate(p_bh = p.adjust(p, "BH")) |> ungroup()   # one family: primary-wave country x group tests; other waves a separate family
raw <- bind_rows(raw); ei <- bind_rows(ei) |> mutate(p = 2 * pnorm(-abs(E / E_se)), p_bh = p.adjust(p, "BH"))
write.csv(gaps, "output/tables/gaps_ame_by_country_wave.csv", row.names = FALSE)
write.csv(raw, "output/tables/improved_share_by_group.csv", row.names = FALSE)
write.csv(ei, "output/tables/erreygers_by_country_wave.csv", row.names = FALSE)

