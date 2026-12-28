# Robustness of the access gaps.
# Run from the SOCIAL_JUSTICE folder after 01: Rscript code/R/09_robustness.R
# Pooled primary-wave logit with country fixed effects (weights rescaled to sum to 1 within country,
# EA clusters). Checks: (1) baseline; (2) wealth from the asset index in every country;
# (2b) wealth from the previous wave, households seen in that wave; (3) all waves with improved seed data,
# wave-by-country fixed effects, without remoteness; (4) leave one country out; (5) maize plots only;
# (6) each group alone with country fixed effects only (no crop or plot area); (7) each group alone with
# first-level region fixed effects only, as a weighted linear probability model with EA-clustered (CR1)
# errors (the logit with one dummy per region gives no variance matrix).
suppressPackageStartupMessages({library(arrow); library(dplyr); library(survey); library(marginaleffects)})
options(survey.lonely.psu = "adjust")
all <- read_parquet("data/processed/plots_lsms6.parquet") |>
  mutate(log_area = log(pmax(plot_area_GPS, 0.001)), cw = paste(country, wave), ea_id_merge = paste(country, ea_id_merge))   # EA ids made unique across countries
wq <- function(x, w, k = 5) {
  ok <- !is.na(x) & !is.na(w); g <- rep(NA_integer_, length(x)); o <- order(x[ok]); cwt <- cumsum(w[ok][o]) / sum(w[ok])
  g[which(ok)[o]] <- pmin(k, floor(cwt * k - 1e-9) + 1L); g
}
all <- all |> group_by(cw) |> mutate(w = pw / sum(pw)) |> ungroup() |> mutate(region = paste(country, admin_1_name))
fit <- function(x, vars, fe = "country", label, controls = TRUE) {
  x <- x[complete.cases(x[, c("improved", vars, "log_area")]), ]
  des <- svydesign(ids = ~ea_id_merge, weights = ~w, data = x)
  extra <- c(if (length(unique(x[[fe]])) > 1) fe, if (controls && length(unique(x$crop)) > 1) "crop", if (controls) "log_area")
  m <- svyglm(reformulate(c(vars, extra), "improved"), design = des, family = quasibinomial())
  a <- avg_slopes(m, variables = vars, wts = x$w)
  data.frame(check = label, term = a$term, ame = a$estimate, lo = a$conf.low, hi = a$conf.high, p = a$p.value, plots = nrow(x))
}
wdemean <- function(M, f, w) { s <- rowsum(M * w, f); sw <- rowsum(w, f); M - (s / as.vector(sw))[as.character(f), , drop = FALSE] }
region_fit <- function(x, g, label) {
  x <- x[complete.cases(x[, c("improved", g)]), ]
  Z <- wdemean(cbind(x$improved, x[[g]]), x$region, x$w); yy <- Z[, 1]; XX <- Z[, 2, drop = FALSE]
  b <- sum(x$w * XX * yy) / sum(x$w * XX^2); e <- yy - XX * b
  sc <- tapply(x$w * XX * e, x$ea_id_merge, sum); G <- length(sc)
  se <- sqrt(sum(sc^2) * G / (G - 1)) / sum(x$w * XX^2)
  data.frame(check = label, term = g, ame = b, lo = b - 1.96 * se, hi = b + 1.96 * se, p = 2 * pnorm(-abs(b / se)), plots = nrow(x))
}
base_vars <- c("poorest40", "female_mgr", "youth_mgr", "remote")
pr <- filter(all, primary)
res <- list(fit(pr, base_vars, label = "1 baseline (primary waves)"),
            fit(pr, c("poorest40_asset", "female_mgr", "youth_mgr", "remote"), label = "2 asset-index wealth"),
            fit(pr, c("poorest40_lag", "female_mgr", "youth_mgr", "remote"), label = "2b previous-wave wealth (linked households)"),
            fit(all, c("poorest40", "female_mgr", "youth_mgr"), fe = "cw", label = "3 all waves, no remoteness"),
            fit(filter(pr, crop == "maize"), base_vars, label = "5 maize plots only"))
for (ct in unique(pr$country)) res[[length(res) + 1]] <- fit(filter(pr, country != ct), base_vars, label = paste("4 without", ct))
for (g in base_vars) {
  res[[length(res) + 1]] <- fit(pr, g, label = "6 group alone, country fixed effects", controls = FALSE)
  res[[length(res) + 1]] <- region_fit(pr, g, label = "7 group alone, region fixed effects (linear probability)")
}
rb <- bind_rows(res); write.csv(rb, "output/tables/robustness_pooled_gaps.csv", row.names = FALSE)

