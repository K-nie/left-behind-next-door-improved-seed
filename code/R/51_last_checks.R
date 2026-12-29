# Last checks asked for by reviewers. Run after 02, 04, 04c, 37, 42 and 44: Rscript code/R/51_last_checks.R
# (A) Minimum spread of unit-level yield gains that could give the two-way fixed-effects estimate the wrong sign
#     (de Chaisemartin and D'Haultfoeuille 2020): |beta| / sd of the normalised weights on treated observations.
# (B) Ethiopia only: share of within-unit variation in improved seed that independent misreporting at the Ethiopian DNA rates
#     would create, from the Ethiopian units alone.
# (C) Misclassification of the poorest 40% by the asset index: in country-waves with both consumption and the asset index,
#     the shares of asset-poor plots that are not consumption-poor and of asset-nonpoor plots that are consumption-poor.
#     If the asset index were consumption with nondifferential error, an observed gap would equal the true gap times
#     (1 - both shares); the Malawi 2019 and Mali 2017 gaps divided by that factor are reported to show how far the two
#     measures part.
# (D) Concentration test: inverse-variance pooled female-manager gap in Malawi and Tanzania against the other four countries.
# (E) Odds ratios for poorest 40% and female manager from the country logits of 02 (same covariates, survey design).
# (F) Net returns: two-way fixed-effects gain in log harvest value per hectare and in log harvest value net of seed value
#     per hectare (local currency, region-by-wave fixed effects absorb prices), units with positive values.
# (G) Tanzania gaps in every harmonised wave, from 02.
# (H) Pooled DNA gaps with Ethiopian barley samples matched to unnamed improved references counted as improved
#     (three-crop model refitted with that barley rule, 500 EA bootstrap draws, pooled with Nigeria by inverse variance).
# (I) Nigerian cassava DNA and report gaps without the control for the number of fingerprinted plots.
# (J) Remoteness by absolute distance: plots farther than the pooled 67th percentile of distance to a population centre.
suppressPackageStartupMessages({library(dplyr); library(arrow); library(haven); library(survey); library(marginaleffects)})
options(survey.lonely.psu = "adjust")
source("code/R/fe_utils.R")
set.seed(20261229)
p <- read_parquet("data/processed/plots_lsms6.parquet") |>
  filter(country != "Niger", yield_kg > 0, plot_area_GPS > 0, !is.na(improved), !is.na(main_crop)) |>
  mutate(hh = paste(country, hh_id_merge))
base <- p |> group_by(hh) |> filter(wave == min(wave)) |>
  summarise(poor = as.integer(mean(poorest40, na.rm = TRUE) >= 0.5), ea0 = paste(country[1], ea_id_merge[1]), .groups = "drop")
h <- p |> group_by(country, hh, main_crop, wave, admin_1_name) |>
  summarise(ly = log(weighted.mean(yield_kg, plot_area_GPS)), area = sum(plot_area_GPS),
            sh = weighted.mean(improved, plot_area_GPS), female = as.integer(all(female_mgr == 1)),
            fert = as.integer(any(inorganic_fertilizer == 1, na.rm = TRUE)), irr = as.integer(any(irrigated == 1, na.rm = TRUE)),
            .groups = "drop") |>
  left_join(base, by = "hh") |>
  mutate(D = as.integer(sh >= 0.5), la = log(area), hc = paste(hh, main_crop),
         region_wave = paste(country, admin_1_name, wave), Dfem = D * female, Dpoor = D * poor) |>
  filter(!is.na(poor), !is.na(female))

tw <- function(x, xs) {
  x <- x |> group_by(hc) |> filter(n() >= 2) |> ungroup() |> as.data.frame()
  Z <- demean2(cbind(x$ly, as.matrix(x[, xs])), x$hc, x$region_wave)
  X <- Z[, -1, drop = FALSE]; colnames(X) <- xs; yy <- Z[, 1]
  b <- solve(crossprod(X), crossprod(X, yy)); e <- as.vector(yy - X %*% b); cl <- x$ea0; G <- length(unique(cl))
  meat <- Reduce(`+`, lapply(split(seq_len(nrow(X)), cl), function(i) { s <- crossprod(X[i, , drop = FALSE], e[i]); s %*% t(s) }))
  br <- solve(crossprod(X)); se <- sqrt(diag(br %*% meat %*% br * G / (G - 1)))
  sw <- x |> group_by(hc) |> summarise(s = n_distinct(D) > 1) |> pull(s) |> sum()
  data.frame(term = xs, est = as.vector(b), se = se, p = 2 * pt(-abs(as.vector(b) / se), G - 1),
             units = length(unique(x$hc)), switching_units = sw, obs = nrow(x), clusters = G)
}

vals <- read_dta("data/raw/lsms_harmonised/Plot_dataset.dta", col_select = c(country, wave, hh_id_merge, plot_id_merge, harvest_value_LCU, seed_value_LCU)) |> zap_labels()
p <- p |> left_join(vals, by = c("country", "wave", "hh_id_merge", "plot_id_merge")) |> mutate(hv = harvest_value_LCU, sv = coalesce(seed_value_LCU, 0))
# (A) sign-reversal spread
hu <- h |> group_by(hc) |> filter(n() >= 2) |> ungroup()
r <- as.vector(demean2(matrix(hu$D), hu$hc, hu$region_wave)); tr <- hu$D == 1
w <- r[tr] / mean(r[tr]); b0 <- tw(h, c("D", "la"))$est[1]
A <- data.frame(beta = b0, sd_weights = sqrt(mean((w - 1)^2)), min_spread = abs(b0) / sqrt(mean((w - 1)^2)), treated = sum(tr))
# (B) Ethiopia-only misreporting
mc <- read.csv("output/tables/dna_misclassification.csv")
se_ <- mean(mc$estimate[mc$sample == "Ethiopia three crops" & mc$stat == "sensitivity" & mc$level %in% c("poor yes", "poor no")])
sp_ <- mean(mc$estimate[mc$sample == "Ethiopia three crops" & mc$stat == "specificity" & mc$level %in% c("poor yes", "poor no")])
he <- hu[hu$country == "Ethiopia", ]; De <- as.vector(demean2(matrix(he$D), he$hc, he$region_wave))
pi1 <- mean(he$D); Tb <- mean(table(he$hc)); ev <- pi1 * (1 - se_) + (1 - pi1) * (1 - sp_)
be <- tw(h[h$country == "Ethiopia", ], c("D", "la"))$est[1]
B <- data.frame(sensitivity = se_, specificity = sp_, observed_within = mean(De^2), noise_within = ev * (Tb - 1) / Tb) |>
  mutate(reliability = 1 - noise_within / observed_within, gain = be, corrected = ifelse(reliability > 0, be / reliability, NA))
# (C) asset misclassification
pr <- read_parquet("data/processed/plots_lsms6.parquet")
both <- pr |> filter(!is.na(pc_cons), !is.na(hh_asset_index)) |> group_by(country, wave) |>
  mutate(cpoor = { o <- order(pc_cons); z <- integer(n()); z[o] <- as.integer(cumsum(pw[o]) / sum(pw) <= 0.4); z },
         apoor = { o <- order(hh_asset_index); z <- integer(n()); z[o] <- as.integer(cumsum(pw[o]) / sum(pw) <= 0.4); z }) |> ungroup()
mcp <- both |> summarise(asset_poor_not_cons_poor = weighted.mean(cpoor[apoor == 1] == 0, pw[apoor == 1]),
                         asset_nonpoor_cons_poor = weighted.mean(cpoor[apoor == 0] == 1, pw[apoor == 0]), plots = n(), country_waves = n_distinct(paste(country, wave)))
fac <- 1 - mcp$asset_poor_not_cons_poor - mcp$asset_nonpoor_cons_poor
cw <- read.csv("output/tables/gaps_ame_by_country_wave.csv") |> filter(primary, group == "poorest40")
C <- cw |> filter(country %in% c("Malawi", "Mali")) |> transmute(country, observed = ame, lo, hi, factor = fac, corrected = ame / fac, corrected_lo = lo / fac, corrected_hi = hi / fac) |>
  bind_cols(mcp[rep(1, 2), ])
# (D) concentration test
fg <- read.csv("output/tables/gaps_ame_by_country_wave.csv") |> filter(primary, group == "female_mgr")
ivp <- function(z) c(est = sum(z$ame / z$se^2) / sum(1 / z$se^2), se = sqrt(1 / sum(1 / z$se^2)))
g1 <- ivp(fg[fg$country %in% c("Malawi", "Tanzania"), ]); g2 <- ivp(fg[!fg$country %in% c("Malawi", "Tanzania"), ])
D <- data.frame(group = c("Malawi and Tanzania", "Other four countries", "Difference"), est = c(g1["est"], g2["est"], g1["est"] - g2["est"]),
                se = c(g1["se"], g2["se"], sqrt(g1["se"]^2 + g2["se"]^2))) |> mutate(lo = est - 1.96 * se, hi = est + 1.96 * se, p = 2 * pnorm(-abs(est / se)))
# relative scale too
rel <- read.csv("output/tables/gaps_relative.csv")
# (E) odds ratios
pp <- pr |> filter(primary) |> mutate(log_area = log(pmax(plot_area_GPS, 0.001)), strataid = ifelse(is.na(strataid), paste0("r_", admin_1_name), as.character(strataid)))
E <- bind_rows(lapply(sort(unique(pp$country)), function(cn) {
  x <- pp[pp$country == cn, ]; x <- x[complete.cases(x[, c("improved", "poorest40", "female_mgr", "youth_mgr", "remote", "log_area", "crop", "pw", "ea_id_merge")]), ]
  des <- svydesign(ids = ~ea_id_merge, strata = ~strataid, weights = ~pw, data = x, nest = TRUE)
  f <- reformulate(c("poorest40", "female_mgr", "youth_mgr", "remote", if (length(unique(x$crop)) > 1) "crop", "log_area"), "improved")
  m <- svyglm(f, design = des, family = quasibinomial()); ci <- confint(m)
  data.frame(country = cn, term = c("poorest40", "female_mgr"), odds_ratio = exp(coef(m)[c("poorest40", "female_mgr")]),
             lo = exp(ci[c("poorest40", "female_mgr"), 1]), hi = exp(ci[c("poorest40", "female_mgr"), 2]), plots = nrow(x)) }))
# (F) net returns
hv <- p |> group_by(country, hh, main_crop, wave) |> summarise(hv = sum(hv, na.rm = TRUE), sv = sum(sv, na.rm = TRUE), area = sum(plot_area_GPS), .groups = "drop")
hn <- h |> left_join(hv |> select(country, hh, main_crop, wave, hv, sv), by = c("country", "hh", "main_crop", "wave")) |>
  mutate(lv = ifelse(hv > 0, log(hv / exp(la)), NA), lnet = ifelse(hv - sv > 0, log((hv - sv) / exp(la)), NA), seed_share = ifelse(hv > 0, sv / hv, NA))
F1 <- bind_rows(tw(filter(hn, !is.na(lv)) |> mutate(ly = lv), c("D", "la")) |> mutate(outcome = "log harvest value per ha"),
                tw(filter(hn, !is.na(lnet)) |> mutate(ly = lnet), c("D", "la")) |> mutate(outcome = "log harvest value net of seed value per ha"),
                tw(filter(hn, !is.na(lnet)) |> mutate(ly = lnet), c("D", "Dfem", "Dpoor", "la")) |> mutate(outcome = "log net value per ha, interactions")) |>
  filter(term %in% c("D", "Dfem", "Dpoor"))
F2 <- hn |> filter(!is.na(seed_share)) |> group_by(D) |> summarise(median_seed_share = median(seed_share), mean_seed_share = mean(pmin(seed_share, 1)), units = n(), .groups = "drop")
# (G) Tanzania waves
G <- read.csv("output/tables/gaps_ame_by_country_wave.csv") |> filter(country == "Tanzania", group %in% c("female_mgr", "poorest40"))
# (H) pooled DNA with unnamed barley references
x3 <- readRDS("data/processed/eth_dna_three_crops.rds") |> mutate(dna_b = ifelse(crop == "barley", dna95_any, dna95))
ame3 <- function(z, y, g, ctl) { m <- suppressWarnings(glm(reformulate(c(g, ctl), y), family = quasibinomial(), data = z, weights = pw / mean(pw)))
  a <- z; b <- z; a[[g]] <- 1; b[[g]] <- 0; weighted.mean(predict(m, a, type = "response") - predict(m, b, type = "response"), z$pw) }
run3 <- function(g, other) { ctl <- c(other, "log_hh", "region", "crop")
  z <- as.data.frame(x3[complete.cases(x3[, c(g, ctl, "dna_b", "sr", "ea_id", "pw")]), ])
  est <- function(q) { d <- ame3(q, "dna_b", g, ctl); r <- ame3(q, "sr", g, ctl); c(d, r, r - d) }
  e0 <- est(z); ids <- split(seq_len(nrow(z)), z$ea_id)
  bs <- replicate(500, tryCatch(est(z[unlist(ids[sample(names(ids), replace = TRUE)]), ]), error = function(e) rep(NA, 3)))
  data.frame(group = g, measure = c("DNA", "Self-report", "Self-report minus DNA"), estimate = e0, se = apply(bs, 1, sd, na.rm = TRUE)) }
e3 <- bind_rows(run3("poorest40", "female_mgr"), run3("female_mgr", "poorest40"))
ng <- read.csv("output/tables/dna_gaps.csv") |> filter(sample == "Nigeria cassava", check == "main", group %in% c("poorest40", "female_head"))
hh <- bind_rows(e3 |> mutate(g = recode(group, female_mgr = "female", poorest40 = "poor")), ng |> mutate(g = recode(group, female_head = "female", poorest40 = "poor")))
H <- hh |> group_by(g, measure) |> summarise(fe = sum(estimate / se^2) / sum(1 / se^2), se = sqrt(1 / sum(1 / se^2)), k = n(), .groups = "drop") |>
  mutate(lo = fe - 1.96 * se, hi = fe + 1.96 * se)
# (I) Nigeria without plot-count control
nga <- readRDS("data/processed/dna_linked.rds")$nga |> filter(in_roster)
ame <- function(x, y, g, ctl) { m <- suppressWarnings(glm(reformulate(c(g, ctl), y), family = quasibinomial(), data = x))
  a <- x; b <- x; a[[g]] <- 1; b[[g]] <- 0; mean(predict(m, a, type = "response") - predict(m, b, type = "response")) }
runI <- function(g, other) {
  ctl <- c(other, "log_hh", "state"); x <- nga[complete.cases(nga[, c(g, ctl, "dna_any", "sr_improved", "EnumerationID")]), ]
  est <- function(z) { d <- ame(z, "dna_any", g, ctl); s <- ame(z, "sr_improved", g, ctl); c(d, s, s - d) }
  e0 <- est(x); ids <- split(seq_len(nrow(x)), x$EnumerationID)
  bs <- replicate(500, est(x[unlist(ids[sample(names(ids), replace = TRUE)]), ])); ci <- apply(bs, 1, quantile, c(.025, .975))
  data.frame(group = g, measure = c("DNA", "Farmer report", "Farmer report minus DNA"), estimate = e0, lo = ci[1, ], hi = ci[2, ], n = nrow(x)) }
I <- bind_rows(runI("poorest40", "female_head"), runI("female_head", "poorest40"))
# (J) absolute remoteness
thr <- quantile(pp$dist_popcenter, 2 / 3, na.rm = TRUE)
pj <- pp |> mutate(remote_abs = as.integer(dist_popcenter > thr), ea = paste(country, ea_id_merge)) |> group_by(country) |> mutate(w = pw / sum(pw)) |> ungroup()
pj <- pj[complete.cases(pj[, c("improved", "poorest40", "female_mgr", "youth_mgr", "remote_abs", "log_area")]), ]
des <- svydesign(ids = ~ea, weights = ~w, data = pj)
mj <- svyglm(improved ~ poorest40 + female_mgr + youth_mgr + remote_abs + country + crop + log_area, design = des, family = quasibinomial())
aj <- avg_slopes(mj, variables = c("poorest40", "female_mgr", "youth_mgr", "remote_abs"), wts = pj$w)
J <- data.frame(term = aj$term, ame = aj$estimate, lo = aj$conf.low, hi = aj$conf.high, p = aj$p.value, threshold_km = thr, plots = nrow(pj),
                share_remote = tapply(pj$remote_abs, pj$country, mean)[1])
J$share_remote <- NULL
Jc <- pj |> group_by(country) |> summarise(share_remote_abs = weighted.mean(remote_abs, w), .groups = "drop")
for (nm in c("A", "B", "C", "D", "E", "F1", "F2", "G", "H", "I", "J", "Jc")) write.csv(get(nm), sprintf("output/tables/last_checks_%s.csv", nm), row.names = FALSE)
r3 <- function(d) mutate(d, across(where(is.numeric), ~ round(.x, 3)))
for (nm in c("A", "B", "C", "D", "E", "F1", "F2", "G", "H", "I", "J", "Jc")) { cat("==", nm, "\n"); print(r3(get(nm))) }
