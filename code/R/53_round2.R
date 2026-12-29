# Round-2 reviewer analyses. Run after 04, 04c, 40, 41, 42, 51: Rscript code/R/53_round2.R
# (1) Report against DNA: raw (weighted) report gap split into attenuation at the reference group's error rates,
#     (Se0 + Sp0 - 1) x DNA gap, and a differential-error term, D1 x dSe - (1 - D1) x dSp; joint Wald test of dSe = dSp = 0
#     from the bootstrap covariance; inverse-variance pooled differences. 1,000 EA bootstrap draws.
# (2) Malawi coupons: female-manager gap within households that used coupon seed and within the rest
#     (female x coupon interaction, EA fixed effects), all plots and maize plots; relative gap in seed-coupon receipt.
# (3) Malawi: within-village gap (EA fixed effects, all plots) against the within-household gap (household fixed effects,
#     male-headed households with plots of both kinds), with a joint EA bootstrap of the difference (500 draws).
# (4) Gender gap on the log-odds scale: heterogeneity of the six country odds ratios, Malawi and Tanzania against the
#     rest, and within-village conditional logits by country (EA strata, unweighted).
# (5) Survey poverty under two rankings: on the 13 country-waves with both consumption and the asset index, pooled
#     weighted linear probability gaps with country-wave fixed effects under each ranking, and their ratio (bootstrap).
# (6) Yield panel: observations per unit and wave pairs by country; units that switch and switch back; reliability when a
#     share rho of misreporting persists within units; women's units with female-head interaction, female main effect,
#     separate gains for women's and other units; harvest value net of seed, fertiliser and hired labour (inverse
#     hyperbolic sine per ha, keeps non-positive values).
# (7) Ethiopia: three-crop gap with unnamed barley references counted; saved seed by poverty within hybrid- and OPV-matched
#     maize plots; full-ESS4 farmer-report gaps for maize, barley and sorghum fields against the DNA subsample.
# (8) Bayesian pool prior sensitivity; Nigerian roster against non-roster households; seed-seller interactions with
#     Benjamini-Hochberg adjustment.
suppressPackageStartupMessages({library(dplyr); library(arrow); library(haven); library(survival)})
source("code/R/fe_utils.R")
set.seed(20261229)
out <- list()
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

## (1) error decomposition
eth <- readRDS("data/processed/eth_dna_three_crops.rds") |> filter(!is.na(sr), !is.na(dna95), !is.na(poorest40), !is.na(female_mgr)) |>
  transmute(sample = "Ethiopia three crops", cl = as.character(ea_id), w = pw, dna = dna95, rep = sr, poor = poorest40, female = female_mgr)
nga <- readRDS("data/processed/dna_linked.rds")$nga |> filter(in_roster, !is.na(poorest40), !is.na(female_head)) |>
  transmute(sample = "Nigeria cassava", cl = as.character(EnumerationID), w = 1, dna = dna_any, rep = sr_improved, poor = poorest40, female = female_head)
dec <- function(z, g) { a <- z[z[[g]] == 1, ]; b <- z[z[[g]] == 0, ]
  sh <- function(q) c(D = weighted.mean(q$dna, q$w), R = weighted.mean(q$rep, q$w), Se = weighted.mean(q$rep[q$dna == 1], q$w[q$dna == 1]), Sp = weighted.mean(1 - q$rep[q$dna == 0], q$w[q$dna == 0]))
  A <- sh(a); B <- sh(b); dD <- A["D"] - B["D"]; dR <- A["R"] - B["R"]
  att <- (B["Se"] + B["Sp"] - 1) * dD; dif <- A["D"] * (A["Se"] - B["Se"]) - (1 - A["D"]) * (A["Sp"] - B["Sp"])
  c(dna_gap = unname(dD), report_gap = unname(dR), attenuation_factor = unname(B["Se"] + B["Sp"] - 1), attenuated_gap = unname(att), differential = unname(dif),
    report_minus_dna = unname(dR - dD), dSe = unname(A["Se"] - B["Se"]), dSp = unname(A["Sp"] - B["Sp"])) }
bootdec <- function(z, g, B = 1000) { e0 <- dec(z, g); ids <- split(seq_len(nrow(z)), z$cl)
  bs <- replicate(B, dec(z[unlist(ids[sample(names(ids), replace = TRUE)]), ], g)); se <- apply(bs, 1, sd, na.rm = TRUE)
  V <- cov(t(bs[c("dSe", "dSp"), ]), use = "complete.obs"); wald <- as.numeric(t(e0[c("dSe", "dSp")]) %*% solve(V) %*% e0[c("dSe", "dSp")])
  data.frame(stat = names(e0), estimate = e0, se = se, lo = apply(bs, 1, quantile, .025, na.rm = TRUE), hi = apply(bs, 1, quantile, .975, na.rm = TRUE),
             joint_wald_p = pchisq(wald, 2, lower.tail = FALSE), row.names = NULL) }
o1 <- bind_rows(bootdec(eth, "poor") |> mutate(sample = "Ethiopia three crops", group = "poor"), bootdec(nga, "poor") |> mutate(sample = "Nigeria cassava", group = "poor"),
                bootdec(eth, "female") |> mutate(sample = "Ethiopia three crops", group = "female"), bootdec(nga, "female") |> mutate(sample = "Nigeria cassava", group = "female"))
pool1 <- o1 |> filter(stat %in% c("dSe", "dSp", "differential", "attenuated_gap", "report_minus_dna")) |> group_by(group, stat) |>
  summarise(estimate_p = sum(estimate / se^2) / sum(1 / se^2), se_p = sqrt(1 / sum(1 / se^2)), .groups = "drop") |>
  mutate(lo = estimate_p - 1.96 * se_p, hi = estimate_p + 1.96 * se_p, p = 2 * pnorm(-abs(estimate_p / se_p)))
out$err_decomp <- o1; out$err_decomp_pooled <- pool1
## (2) coupons
ev <- new.env(); suppressWarnings(capture.output(sys.source("code/R/40_vouchers.R", envir = ev)))
d <- ev$d; mz <- ev$mz; fitv <- ev$fit
d$fem_x_cs <- d$female_mgr * d$impmaize_coupon; mz$fem_x_cs <- mz$female_mgr * mz$impmaize_coupon
d$fem_x_sc <- d$female_mgr * d$coupon_seed; mz$fem_x_sc <- mz$female_mgr * mz$coupon_seed
lin <- function(f, a, b) { e <- f$est[f$term == a] + f$est[f$term == b]; e }
c1 <- fitv(mz, "improved", c("impmaize_coupon", "fem_x_cs"), crop = FALSE)
c2 <- fitv(d, "improved", c("coupon_seed", "fem_x_sc"))
c3 <- fitv(mz, "improved", c("coupon_seed", "fem_x_sc"), crop = FALSE)
# gap within coupon households by subsample (EA fixed effects)
sub1 <- fitv(mz[mz$impmaize_coupon == 1, ], "improved", crop = FALSE) |> mutate(sample = "maize plots, households that used coupon seed")
sub0 <- fitv(mz[mz$impmaize_coupon == 0, ], "improved", crop = FALSE) |> mutate(sample = "maize plots, households that did not")
sub2 <- fitv(d[d$coupon_seed == 1, ], "improved") |> mutate(sample = "all plots, households with a seed coupon")
sub3 <- fitv(d[d$coupon_seed == 0, ], "improved") |> mutate(sample = "all plots, households without a seed coupon")
base <- c(coupon_seed_male = weighted.mean(d$coupon_seed[d$female_mgr == 0], d$w[d$female_mgr == 0]), coupon_seed_female = weighted.mean(d$coupon_seed[d$female_mgr == 1], d$w[d$female_mgr == 1]),
          imp_coupon_hh_male = weighted.mean(mz$improved[mz$impmaize_coupon == 1 & mz$female_mgr == 0], mz$w[mz$impmaize_coupon == 1 & mz$female_mgr == 0]),
          imp_coupon_hh_female = weighted.mean(mz$improved[mz$impmaize_coupon == 1 & mz$female_mgr == 1], mz$w[mz$impmaize_coupon == 1 & mz$female_mgr == 1]),
          n_maize_coupon_hh = sum(mz$impmaize_coupon == 1), n_maize_coupon_hh_female = sum(mz$impmaize_coupon == 1 & mz$female_mgr == 1))
sc <- fitv(d, "coupon_seed") |> filter(term == "female_mgr")
out$coupon_interactions <- bind_rows(c1 |> mutate(model = "maize, x household used coupon seed"), c2 |> mutate(model = "all plots, x seed coupon"),
                                     c3 |> mutate(model = "maize, x seed coupon")) |> filter(term %in% c("female_mgr", "fem_x_cs", "fem_x_sc"))
out$coupon_subsamples <- bind_rows(sub1, sub0, sub2, sub3) |> filter(term %in% c("female_mgr", "poorest40"))
out$coupon_base <- data.frame(stat = names(base), value = base, row.names = NULL) |>
  bind_rows(data.frame(stat = c("seed_coupon_gap_female", "seed_coupon_gap_lo", "seed_coupon_gap_hi", "relative_gap", "relative_lo", "relative_hi"),
                       value = c(sc$est, sc$lo, sc$hi, sc$est / base["coupon_seed_male"], sc$lo / base["coupon_seed_male"], sc$hi / base["coupon_seed_male"])))
## (3) Malawi within village against within household
hd <- read_dta("data/raw/lsms_harmonised/Individual_dataset.dta", col_select = c(country, wave, hh_id_merge, relationship_head, female)) |> zap_labels() |>
  filter(relationship_head == "Head") |> group_by(country, wave, hh_id_merge) |> summarise(female_head = as.integer(first(female)), .groups = "drop")
dm <- d |> left_join(hd |> filter(country == "Malawi") |> select(wave, hh_id_merge, female_head), by = c("wave", "hh_id_merge"))
mixed <- dm |> filter(female_head == 0) |> group_by(hh_id_merge) |> filter(any(female_mgr == 1), any(female_mgr == 0)) |> ungroup()
hhfit <- function(x) { x$ea_save <- x$ea; x$ea <- x$hh_id_merge; f <- fitv(x, "improved"); f$est[f$term == "female_mgr"] }
eafit <- function(x) { f <- fitv(x, "improved"); f$est[f$term == "female_mgr"] }
g0 <- c(within_village = eafit(dm), within_household = hhfit(mixed)); ids <- split(seq_len(nrow(dm)), dm$ea)
bs3 <- replicate(500, { s <- sample(names(ids), replace = TRUE); k <- rep(seq_along(s), lengths(ids[s])); xb <- dm[unlist(ids[s]), ]
  xb$ea <- paste(xb$ea, k); xb$hh_id_merge <- paste(xb$hh_id_merge, k)
  mb <- xb |> filter(female_head == 0) |> group_by(hh_id_merge) |> filter(any(female_mgr == 1), any(female_mgr == 0)) |> ungroup()
  tryCatch(c(eafit(xb), hhfit(mb)), error = function(e) c(NA, NA)) })
dd <- bs3[1, ] - bs3[2, ]
out$malawi_village_household <- data.frame(stat = c("within_village", "within_household", "difference"), estimate = c(g0, g0[1] - g0[2]),
  lo = c(quantile(bs3[1, ], .025, na.rm = TRUE), quantile(bs3[2, ], .025, na.rm = TRUE), quantile(dd, .025, na.rm = TRUE)),
  hi = c(quantile(bs3[1, ], .975, na.rm = TRUE), quantile(bs3[2, ], .975, na.rm = TRUE), quantile(dd, .975, na.rm = TRUE)),
  households = c(length(unique(dm$hh_id_merge)), length(unique(mixed$hh_id_merge)), NA), plots = c(nrow(dm), nrow(mixed), NA))
## (4) log odds
E <- read.csv("output/tables/last_checks_E.csv") |> filter(term == "female_mgr") |> mutate(b = log(odds_ratio), s = (log(hi) - log(lo)) / (2 * 1.96))
ivl <- function(z) c(b = sum(z$b / z$s^2) / sum(1 / z$s^2), s = sqrt(1 / sum(1 / z$s^2)))
pa <- ivl(E); Q <- sum((E$b - pa["b"])^2 / E$s^2)
m1 <- ivl(E[E$country %in% c("Malawi", "Tanzania"), ]); m2 <- ivl(E[!E$country %in% c("Malawi", "Tanzania"), ])
dfb <- m1["b"] - m2["b"]; dfs <- sqrt(m1["s"]^2 + m2["s"]^2)
pr <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(primary, !moved) |> mutate(log_area = log(pmax(plot_area_GPS, 0.001)), ea = paste(country, ea_id_merge))
cl <- bind_rows(lapply(sort(unique(pr$country)), function(cn) { x <- pr[pr$country == cn, ]; x <- x[complete.cases(x[, c("improved", "poorest40", "female_mgr", "youth_mgr", "log_area", "crop")]), ]
  x <- x |> group_by(ea) |> filter(n_distinct(improved) > 1) |> ungroup()
  m <- tryCatch(clogit(improved ~ female_mgr + poorest40 + youth_mgr + log_area + factor(crop) + strata(ea), data = x), error = function(e) NULL)
  if (is.null(m)) return(NULL); co <- summary(m)$coefficients
  data.frame(country = cn, term = c("female_mgr", "poorest40"), odds_ratio = exp(co[c("female_mgr", "poorest40"), 1]),
             lo = exp(co[c("female_mgr", "poorest40"), 1] - 1.96 * co[c("female_mgr", "poorest40"), 3]), hi = exp(co[c("female_mgr", "poorest40"), 1] + 1.96 * co[c("female_mgr", "poorest40"), 3]),
             p = co[c("female_mgr", "poorest40"), 5], plots = nrow(x), eas = length(unique(x$ea))) }))
out$logodds <- data.frame(stat = c("pooled_OR", "Q", "Q_p", "OR_MW_TZ", "OR_other", "ratio_of_ORs", "ratio_lo", "ratio_hi", "ratio_p"),
  value = c(exp(pa["b"]), Q, pchisq(Q, nrow(E) - 1, lower.tail = FALSE), exp(m1["b"]), exp(m2["b"]), exp(dfb), exp(dfb - 1.96 * dfs), exp(dfb + 1.96 * dfs), 2 * pnorm(-abs(dfb / dfs))))
out$clogit_within_village <- cl
D4 <- read.csv("output/tables/last_checks_D.csv")
wts <- read.csv("output/tables/gaps_ame_by_country_wave.csv") |> filter(primary, group == "female_mgr", !country %in% c("Malawi", "Tanzania")) |> mutate(weight = (1 / se^2) / sum(1 / se^2))
out$other_four_weights <- wts |> select(country, ame, se, weight)
## (5) two poverty rankings
pl <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(!moved | is.na(moved)) |> filter(!is.na(pc_cons), !is.na(hh_asset_index), !is.na(improved), !is.na(female_mgr)) |>
  group_by(country, wave) |> mutate(cw = paste(country, wave), w = pw / sum(pw),
    cpoor = { o <- order(pc_cons); z <- integer(n()); z[o] <- as.integer(cumsum(pw[o]) / sum(pw) <= 0.4); z },
    apoor = { o <- order(hh_asset_index); z <- integer(n()); z[o] <- as.integer(cumsum(pw[o]) / sum(pw) <= 0.4); z }) |> ungroup() |>
  mutate(log_area = log(pmax(plot_area_GPS, 0.001)), ea = paste(country, wave, ea_id_merge)) |> filter(is.finite(log_area))
gp <- function(x, v) { X <- cbind(x[[v]], x$female_mgr, x$log_area); Z <- demean2(cbind(x$improved, X), x$cw, x$cw, w = x$w, it = 2)
  b <- lm.wfit(Z[, -1], Z[, 1], x$w)$coefficients; b[1] }
g5 <- c(consumption = gp(pl, "cpoor"), asset = gp(pl, "apoor")); ids <- split(seq_len(nrow(pl)), pl$ea)
bs5 <- replicate(200, { xb <- pl[unlist(ids[sample(names(ids), replace = TRUE)]), ]; c(gp(xb, "cpoor"), gp(xb, "apoor")) })
out$two_rankings <- data.frame(stat = c("gap_consumption", "gap_asset", "ratio_asset_to_consumption"), estimate = c(g5, g5[2] / g5[1]),
  lo = c(apply(bs5, 1, quantile, .025), quantile(bs5[2, ] / bs5[1, ], .025)), hi = c(apply(bs5, 1, quantile, .975), quantile(bs5[2, ] / bs5[1, ], .975)),
  plots = nrow(pl), country_waves = length(unique(pl$cw)))
## (6) yield panel
vals <- read_dta("data/raw/lsms_harmonised/Plot_dataset.dta", col_select = c(country, wave, hh_id_merge, plot_id_merge, harvest_value_LCU, seed_value_LCU,
  inorganic_fertilizer_value_LCU, hired_labor_value_LCU)) |> zap_labels()
p <- p |> left_join(vals, by = c("country", "wave", "hh_id_merge", "plot_id_merge"))
struct <- h |> group_by(hc) |> filter(n() >= 2) |> group_by(country, hc) |> summarise(n = n(), waves = paste(sort(unique(wave)), collapse = "-"),
  switches = sum(diff(D[order(wave)]) != 0), .groups = "drop") |> mutate(back = switches >= 2)
out$panel_structure <- struct |> group_by(country, waves) |> summarise(units = n(), switching = sum(switches > 0), switch_back = sum(back), .groups = "drop")
hu <- h |> group_by(hc) |> filter(n() >= 2) |> ungroup()
Dw <- as.vector(demean2(matrix(hu$D), hu$hc, hu$region_wave)); vw <- mean(Dw^2); pi1 <- mean(hu$D); Tb <- mean(table(hu$hc))
mc <- read.csv("output/tables/dna_misclassification.csv")
se_ <- mean(mc$estimate[mc$sample == "Ethiopia three crops" & mc$stat == "sensitivity" & mc$level %in% c("poor yes", "poor no")])
sp_ <- mean(mc$estimate[mc$sample == "Ethiopia three crops" & mc$stat == "specificity" & mc$level %in% c("poor yes", "poor no")])
evv <- pi1 * (1 - se_) + (1 - pi1) * (1 - sp_); b0 <- tw(h, c("D", "la"))$est[1]
out$persistent_errors <- data.frame(rho = c(0, 0.5, 0.8, 0.9, 0.95), sensitivity = se_, specificity = sp_) |>
  mutate(noise_within = (1 - rho) * evv * (Tb - 1) / Tb, observed_within = vw, reliability = 1 - noise_within / observed_within,
         corrected_gain = ifelse(reliability > 0, b0 / reliability, NA), rho_at_zero_reliability = 1 - vw / (evv * (Tb - 1) / Tb))
hdh <- hd |> transmute(country, wave, hh = paste(country, hh_id_merge), female_head)
hy <- h |> left_join(hdh, by = c("country", "wave", "hh")) |> filter(!is.na(female_head)) |>
  mutate(Dfh = D * female_head, Dm = D * (1 - female), Df = D * female)
h <- h |> mutate(Dm = D * (1 - female), Df = D * female)
fchg <- h |> group_by(hc) |> filter(n() >= 2) |> summarise(ch = n_distinct(female) > 1, .groups = "drop")
y6 <- bind_rows(tw(hy, c("D", "Dfem", "Dpoor", "Dfh", "la")) |> mutate(model = "with improved seed x female head"),
                tw(h, c("D", "Dfem", "Dpoor", "female", "la")) |> mutate(model = "with women's-unit main effect"),
                tw(h, c("Dm", "Df", "Dpoor", "la")) |> mutate(model = "separate gains, other units and women's units"))
hv <- p |> group_by(country, hh, main_crop, wave) |> summarise(hv = sum(harvest_value_LCU, na.rm = TRUE), cost = sum(coalesce(seed_value_LCU, 0) + coalesce(inorganic_fertilizer_value_LCU, 0) + coalesce(hired_labor_value_LCU, 0), na.rm = TRUE),
  hv_ok = any(!is.na(harvest_value_LCU)), .groups = "drop")
hn <- h |> left_join(hv, by = c("country", "hh", "main_crop", "wave")) |> filter(hv_ok) |> mutate(ly = asinh((hv - cost) / exp(la)), Dm = D * (1 - female), Df = D * female)
y6b <- bind_rows(tw(hn, c("D", "la")) |> mutate(model = "net of seed, fertiliser and hired labour, asinh per ha"),
                 tw(hn, c("Dm", "Df", "Dpoor", "la")) |> mutate(model = "net value, separate gains"))
out$yield_women <- bind_rows(y6, y6b) |> mutate(units_women_status_changes = sum(fchg$ch))
## (7) Ethiopia
x3 <- readRDS("data/processed/eth_dna_three_crops.rds") |> mutate(dna_b = ifelse(crop == "barley", dna95_any, dna95))
ame3 <- function(z, y, g, ctl) { m <- suppressWarnings(glm(reformulate(c(g, ctl), y), family = quasibinomial(), data = z, weights = pw / mean(pw)))
  a <- z; b <- z; a[[g]] <- 1; b[[g]] <- 0; weighted.mean(predict(m, a, type = "response") - predict(m, b, type = "response"), z$pw) }
run3 <- function(g, other) { ctl <- c(other, "log_hh", "region", "crop")
  z <- as.data.frame(x3[complete.cases(x3[, c(g, ctl, "dna_b", "sr", "ea_id", "pw")]), ])
  est <- function(q) c(ame3(q, "dna_b", g, ctl), ame3(q, "sr", g, ctl)); e0 <- est(z); ids <- split(seq_len(nrow(z)), z$ea_id)
  bs <- replicate(500, tryCatch(est(z[unlist(ids[sample(names(ids), replace = TRUE)]), ]), error = function(e) rep(NA, 2)))
  data.frame(group = g, measure = c("DNA", "Farmer report"), estimate = e0, lo = apply(bs, 1, quantile, .025, na.rm = TRUE), hi = apply(bs, 1, quantile, .975, na.rm = TRUE)) }
out$eth_barley_rule <- bind_rows(run3("poorest40", "female_mgr"), run3("female_mgr", "poorest40"))
em <- readRDS("data/processed/dna_linked.rds")$eth
out$eth_saved_by_type <- em |> filter(!is.na(poorest40), !is.na(seedlasty)) |> mutate(type = case_when(dna_hyb == 1 ~ "hybrid", dna_opv == 1 ~ "OPV", TRUE ~ "other or unmatched")) |>
  group_by(type, poor = poorest40) |> summarise(plots = n(), saved = weighted.mean(seedlasty == 1, pw), purity = weighted.mean(purity_percent, pw), .groups = "drop")
ess <- "data/raw/ethiopia/ess4_2018"
s4 <- read_dta(file.path(ess, "sect4_pp_w4.dta")) |> zap_labels() |> transmute(holder_id = as.character(holder_id), household_id, ea_id, parcel_id = as.numeric(parcel_id), field_id = as.numeric(field_id), crop_code = s4q01b, s4q11) |>
  filter(crop_code %in% unique(x3$crop_code), !is.na(s4q11)) |> mutate(sr = as.integer(s4q11 >= 2))
f3 <- read_dta(file.path(ess, "sect3_pp_w4.dta")) |> zap_labels() |> transmute(holder_id = as.character(holder_id), parcel_id = as.numeric(parcel_id), field_id = as.numeric(field_id), manager_id = s3q13) |> distinct(holder_id, parcel_id, field_id, .keep_all = TRUE)
ros <- read_dta(file.path(ess, "sect1_hh_w4.dta")) |> zap_labels() |> transmute(household_id, manager_id = individual_id, female_mgr = as.integer(s1q02 == 2))
cons <- read_dta(file.path(ess, "cons_agg_w4.dta")) |> zap_labels(); cv <- intersect(c("spat_totcons_aeq", "nom_totcons_aeq"), names(cons))[1]
cons <- cons |> transmute(household_id, cons = .data[[cv]], hh_size, pw = pw_w4, region = factor(saq01), w = pw_w4 * hh_size) |> filter(!is.na(cons), !is.na(w))
o <- order(cons$cons); cons$poorest40 <- NA_integer_; cons$poorest40[o] <- as.integer(cumsum(cons$w[o]) / sum(cons$w) <= 0.4)
fe <- s4 |> left_join(f3, by = c("holder_id", "parcel_id", "field_id")) |> left_join(ros, by = c("household_id", "manager_id")) |> left_join(cons, by = "household_id") |>
  mutate(log_hh = log(hh_size), crop = factor(crop_code)) |> filter(!is.na(female_mgr), !is.na(poorest40), !is.na(pw)) |> distinct(holder_id, parcel_id, field_id, crop_code, .keep_all = TRUE)
fe$pw2 <- fe$pw
full <- function(g, other) { z <- as.data.frame(fe); z$pw <- z$pw2; e0 <- ame3(z, "sr", g, c(other, "log_hh", "region", "crop")); ids <- split(seq_len(nrow(z)), z$ea_id)
  bs <- replicate(300, tryCatch(ame3(z[unlist(ids[sample(names(ids), replace = TRUE)]), ], "sr", g, c(other, "log_hh", "region", "crop")), error = function(e) NA))
  data.frame(group = g, estimate = e0, lo = quantile(bs, .025, na.rm = TRUE), hi = quantile(bs, .975, na.rm = TRUE), fields = nrow(z), eas = length(ids)) }
out$ess4_full_report <- bind_rows(full("poorest40", "female_mgr"), full("female_mgr", "poorest40"))
## (8) prior sensitivity, roster, seller BH
pin <- read.csv("output/tables/dna_pooled_inputs.csv") |> filter(group == "poor", measure == "DNA")
bayes <- function(y, s, scale) { mu <- seq(-0.5, 0.5, length.out = 2001); tau <- seq(0, 0.6, length.out = 1201)
  lp <- outer(mu, tau, Vectorize(function(m, t) sum(dnorm(y, m, sqrt(s^2 + t^2), log = TRUE)) + dnorm(t, 0, scale, log = TRUE)))
  pm <- rowSums(exp(lp - max(lp))); pm <- pm / sum(pm); cdf <- cumsum(pm); c(mean = sum(mu * pm), lo = mu[which(cdf >= .025)[1]], hi = mu[which(cdf >= .975)[1]]) }
out$prior_sensitivity <- bind_rows(lapply(c(0.025, 0.05, 0.10, 0.20), function(sc) data.frame(scale = sc, t(bayes(pin$estimate, pin$se, sc)))))
ng <- readRDS("data/processed/dna_linked.rds")$nga
out$roster <- ng |> group_by(in_roster) |> summarise(households = n(), dna_improved = mean(dna_any, na.rm = TRUE), poorest40 = mean(poorest40, na.rm = TRUE),
  female_head = mean(female_head, na.rm = TRUE), hh_size = mean(hh_size, na.rm = TRUE), plots_fingerprinted = mean(dna_plots, na.rm = TRUE), .groups = "drop")
sg <- read.csv("output/tables/seed_supply_gaps.csv") |> filter(grepl("_x_", term)) |> mutate(p_bh = p.adjust(p, "BH"))
out$seller_bh <- sg
for (nm in names(out)) write.csv(out[[nm]], sprintf("output/tables/round2_%s.csv", nm), row.names = FALSE)
r3 <- function(z) { z <- as.data.frame(z); z[] <- lapply(z, function(v) if (is.numeric(v)) round(v, 3) else v); z }
for (nm in names(out)) { cat("==", nm, "\n"); print(r3(out[[nm]])) }
## (9) net value where costs are recorded per plot (Ethiopia, Mali, Tanzania; in Nigeria and Malawi the harmonised costs are
##     often repeated across a household's plots and exceed harvest value at the median)
h3 <- hn |> filter(country %in% c("Ethiopia", "Mali", "Tanzania")) |> mutate(ha = exp(la), gpha = hv / ha, npha = (hv - cost) / ha) |> group_by(country, wave) |>
  mutate(sc = median(gpha[gpha > 0], na.rm = TRUE), nr = npha / sc, nr = pmin(pmax(nr, quantile(nr, .01, na.rm = TRUE)), quantile(nr, .99, na.rm = TRUE)),
         gr = pmin(gpha / sc, quantile(gpha / sc, .99, na.rm = TRUE))) |> ungroup()
tw2 <- function(x, yv, xs) { x$ly <- x[[yv]]; tw(x, xs) }
yn <- bind_rows(tw(h3, c("D", "la")) |> mutate(model = "net value, asinh per ha"),
                tw2(h3, "nr", c("D", "la")) |> mutate(model = "net value per ha over country-wave median gross value per ha"),
                tw2(h3, "gr", c("D", "la")) |> mutate(model = "gross value per ha over the same median"),
                tw(h |> filter(country %in% c("Ethiopia", "Mali", "Tanzania")), c("D", "la")) |> mutate(model = "log yield, same three countries"))
yn$share_negative_net_improved <- mean(h3$nr[h3$D == 1] < 0); yn$share_negative_net_other <- mean(h3$nr[h3$D == 0] < 0)
write.csv(yn, "output/tables/round2_yield_net_three.csv", row.names = FALSE); print(r3(yn))
## (10) weights of the two-way fixed-effects estimate on the yield-panel sample itself (32,268 observations), replacing the
##      count from 38, which used a wider plot sample before the yield filters of 36
trw <- hu$D == 1; wts <- Dw[trw] / sum(Dw[trw])
write.csv(data.frame(treated_obs = sum(trw), share_negative = mean(wts < 0), sum_negative = sum(wts[wts < 0])), "output/tables/round2_twfe_weights.csv", row.names = FALSE)
