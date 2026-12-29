# Remaining robustness checks asked for by reviewers. Run after 36, 37, 04c and 01: Rscript code/R/48_robustness_more.R
# Yield panel (data and estimators as in 36):
#  (1) area: units of at least 0.1 ha only, and yields trimmed at the 1st and 99th percentiles within country and crop
#      (the harmonised file imputes missing GPS areas and does not flag them);
#  (2) gain one wave after joining: units at 0, 1, 1 in three consecutive waves against units at 0, 0, 0, change in log
#      yield from the first to the third wave (de Chaisemartin and D'Haultfoeuille 2024, lag 1);
#  (3) weighted against unweighted: DuMouchel-Duncan test, improved seed x survey weight added to the fixed-effects model;
#  (4) gain by main crop.
# Village share on the probability scale: linear intraclass correlation of improved seed between EAs (one-way ANOVA
#  estimator, survey weights not used), pooled with country fixed effects removed, by country, and without EAs with no use.
# DNA: (5) Bayesian random-effects pool of the Ethiopian and Nigerian gaps, flat prior on the mean and half-normal prior
#  on tau (scale 5 pp), grid integration; (6) Ethiopian three-crop gaps with survey weights calibrated so that the DNA
#  sample matches the regional distribution of rural ESS4 households.
suppressPackageStartupMessages({library(dplyr); library(arrow); library(haven)})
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
            pw_u = mean(pw), .groups = "drop") |>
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
didm <- function(x) {
  key <- paste(x$hc, x$wave); look <- function(u, t, v) x[[v]][match(paste(u, t), key)]
  out <- list()
  for (cn in unique(x$country)) { xc <- x[x$country == cn, ]; ws <- sort(unique(xc$wave))
    for (t in ws[-1]) { u <- unique(xc$hc[xc$wave == t]); D1 <- look(u, t, "D"); D0 <- look(u, t - 1, "D")
      dy <- look(u, t, "ly") - look(u, t - 1, "ly"); ok <- !is.na(D0) & !is.na(dy)
      u <- u[ok]; D1 <- D1[ok]; D0 <- D0[ok]; dy <- dy[ok]
      j <- D0 == 0 & D1 == 1; s0 <- D0 == 0 & D1 == 0; l <- D0 == 1 & D1 == 0; s1 <- D0 == 1 & D1 == 1
      if (sum(j) >= 5 && sum(s0) >= 5) {
        dp <- look(u[j], t - 1, "ly") - look(u[j], t - 2, "ly"); dpc <- look(u[s0], t - 1, "ly") - look(u[s0], t - 2, "ly")
        out[[length(out) + 1]] <- data.frame(country = cn, kind = "join", n = sum(j), e = mean(dy[j]) - mean(dy[s0]),
          np = sum(!is.na(dp)), ep = if (sum(!is.na(dp)) >= 5 && sum(!is.na(dpc)) >= 5) mean(dp, na.rm = TRUE) - mean(dpc, na.rm = TRUE) else NA) }
      if (sum(l) >= 5 && sum(s1) >= 5)
        out[[length(out) + 1]] <- data.frame(country = cn, kind = "leave", n = sum(l), e = mean(dy[s1]) - mean(dy[l]), np = 0, ep = NA) } }
  r <- bind_rows(out); if (!nrow(r)) return(c(est = NA, switchers = 0, placebo = NA))
  pr <- r[!is.na(r$ep), ]
  c(est = sum(r$n * r$e) / sum(r$n), switchers = sum(r$n),
    placebo = if (nrow(pr)) sum(pr$np * pr$ep) / sum(pr$np) else NA)
}

key_twD <- function(x, xs = c("D", "la")) tw(x, xs) |> filter(term %in% c("D", "Dfem", "Dpoor"))
# (1) area checks
h1 <- h |> filter(exp(la) >= 0.1)
h2 <- h |> group_by(country, main_crop) |> filter(ly >= quantile(ly, 0.01), ly <= quantile(ly, 0.99)) |> ungroup()
a1 <- bind_rows(key_twD(h) |> mutate(check = "all units"),
                key_twD(h1) |> mutate(check = "units of at least 0.1 ha"),
                key_twD(h2) |> mutate(check = "yields trimmed at 1st and 99th percentiles"),
                key_twD(h1, c("D", "Dfem", "Dpoor", "la")) |> mutate(check = "units of at least 0.1 ha, interactions"))
# (2) lag-1 effect
lag1 <- function(x) {
  key <- paste(x$hc, x$wave); look <- function(u, t, v) x[[v]][match(paste(u, t), key)]
  out <- list()
  for (cn in unique(x$country)) { xc <- x[x$country == cn, ]
    for (t in sort(unique(xc$wave))) { u <- unique(xc$hc[xc$wave == t + 1]); d0 <- look(u, t - 1, "D"); d1 <- look(u, t, "D"); d2 <- look(u, t + 1, "D")
      dy <- look(u, t + 1, "ly") - look(u, t - 1, "ly"); ok <- !is.na(d0) & !is.na(d1) & !is.na(dy)
      j <- ok & d0 == 0 & d1 == 1 & d2 == 1; c0 <- ok & d0 == 0 & d1 == 0 & d2 == 0
      if (sum(j) >= 5 && sum(c0) >= 5) out[[length(out) + 1]] <- data.frame(country = cn, n = sum(j), e = mean(dy[j]) - mean(dy[c0])) } }
  r <- bind_rows(out); if (!nrow(r)) return(c(est = NA, n = 0)); c(est = sum(r$n * r$e) / sum(r$n), n = sum(r$n))
}
l0 <- lag1(h); eas <- split(seq_len(nrow(h)), h$ea0); byc <- split(names(eas), sub(" .*", "", names(eas)))
bl <- replicate(500, { s <- unlist(lapply(byc, function(e) sample(e, length(e), replace = TRUE)), use.names = FALSE)
  k <- rep(seq_along(s), lengths(eas[s])); hb <- h[unlist(eas[s], use.names = FALSE), ]; hb$hc <- paste(hb$hc, k); lag1(hb)["est"] })
cov1 <- h |> arrange(hc, wave) |> group_by(hc) |> mutate(d0 = lag(D), w0 = lag(wave), d2 = lead(D), w2 = lead(wave)) |> ungroup() |>
  filter(D == 1, d0 == 0, w0 == wave - 1) |> group_by(country) |>
  summarise(joiners = n(), seen_next_wave = sum(!is.na(w2) & w2 == wave + 1), stayed_improved = sum(!is.na(w2) & w2 == wave + 1 & d2 == 1), .groups = "drop")
write.csv(cov1, "output/tables/yield_lag1_coverage.csv", row.names = FALSE)
a2 <- data.frame(check = "gain one wave after joining", est = l0["est"], se = sd(bl, na.rm = TRUE), joiners = l0["n"]) |>
  mutate(lo = est - 1.96 * se, hi = est + 1.96 * se, p = 2 * pnorm(-abs(est / se)))
# (3) DuMouchel-Duncan
hw <- h |> mutate(wz = pw_u / mean(pw_u, na.rm = TRUE), Dw = D * wz, law = la * wz) |> filter(!is.na(wz))
a3 <- tw(hw, c("D", "la", "Dw", "law", "wz")) |> filter(term %in% c("D", "Dw")) |> mutate(check = "improved seed x survey weight")
# (4) by crop
a4 <- bind_rows(lapply(sort(unique(h$main_crop)), function(cr) { z <- h[h$main_crop == cr, ]
  if (sum(tapply(z$D, z$hc, function(v) length(unique(v)) > 1), na.rm = TRUE) < 30) return(NULL)
  key_twD(z) |> mutate(crop = cr) }))
# village share on the probability scale
pr <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(primary, !moved, !is.na(improved)) |> mutate(ea = paste(country, ea_id_merge))
icc <- function(z) { z <- z |> group_by(country) |> mutate(y = improved - mean(improved)) |> ungroup()
  g <- z |> group_by(ea) |> summarise(n = n(), m = mean(y), .groups = "drop"); N <- nrow(z); k <- nrow(g)
  msb <- sum(g$n * (g$m - mean(z$y))^2) / (k - 1); msw <- sum((z$y - g$m[match(z$ea, g$ea)])^2) / (N - k)
  n0 <- (N - sum(g$n^2) / N) / (k - 1); sb <- max(0, (msb - msw) / n0); c(icc = sb / (sb + msw), plots = N, eas = k) }
anyuse <- pr |> group_by(ea) |> filter(any(improved == 1)) |> ungroup()
a5 <- bind_rows(data.frame(sample = "Pooled", t(icc(pr))), data.frame(sample = "Pooled, EAs with any use", t(icc(anyuse))),
                bind_rows(lapply(sort(unique(pr$country)), function(cn) data.frame(sample = cn, t(icc(pr[pr$country == cn, ]))))))
# (5) Bayesian pool
pin <- read.csv("output/tables/dna_pooled_inputs.csv")
bayes <- function(y, s, scale = 0.05) {
  mu <- seq(-0.4, 0.4, length.out = 1601); tau <- seq(0, 0.4, length.out = 801)
  lp <- outer(mu, tau, Vectorize(function(m, t) sum(dnorm(y, m, sqrt(s^2 + t^2), log = TRUE)) + dnorm(t, 0, scale, log = TRUE)))
  p <- exp(lp - max(lp)); pm <- rowSums(p); pm <- pm / sum(pm); cdf <- cumsum(pm)
  pt <- colSums(p); pt <- pt / sum(pt)
  c(mean = sum(mu * pm), lo = mu[which(cdf >= 0.025)[1]], hi = mu[which(cdf >= 0.975)[1]], tau_median = tau[which(cumsum(pt) >= 0.5)[1]])
}
a6 <- pin |> group_by(group, measure) |> group_modify(~ as.data.frame(t(bayes(.x$estimate, .x$se)))) |> ungroup()
# (6) calibrated Ethiopian weights
x <- readRDS("data/processed/eth_dna_three_crops.rds")
cons <- read_dta("data/raw/ethiopia/ess4_2018/cons_agg_w4.dta", col_select = c(saq01, saq14, pw_w4)) |> zap_labels() |> filter(saq14 == 1)
tg <- cons |> group_by(region = factor(saq01)) |> summarise(t = sum(pw_w4), .groups = "drop") |> mutate(t = t / sum(t))
x <- x |> group_by(region) |> mutate(sw = sum(pw)) |> ungroup()
x$pw_cal <- x$pw / x$sw * tg$t[match(as.character(x$region), as.character(tg$region))] * nrow(x)
ame <- function(z, y, g, ctl, wv) {
  m <- suppressWarnings(glm(reformulate(c(g, ctl), y), family = quasibinomial(), data = z, weights = z[[wv]] / mean(z[[wv]])))
  a <- z; b <- z; a[[g]] <- 1; b[[g]] <- 0
  weighted.mean(predict(m, a, type = "response") - predict(m, b, type = "response"), z[[wv]]) }
ctl <- c("log_hh", "region", "crop")
z <- as.data.frame(x[complete.cases(x[, c("poorest40", "female_mgr", "log_hh", "dna95", "sr", "ea_id", "pw_cal")]), ])
est <- function(q) c(ame(q, "dna95", "poorest40", c("female_mgr", ctl), "pw_cal"), ame(q, "sr", "poorest40", c("female_mgr", ctl), "pw_cal"),
                     ame(q, "dna95", "female_mgr", c("poorest40", ctl), "pw_cal"), ame(q, "sr", "female_mgr", c("poorest40", ctl), "pw_cal"))
e0 <- est(z); ids <- split(seq_len(nrow(z)), z$ea_id)
bs <- replicate(500, tryCatch(est(z[unlist(ids[sample(names(ids), replace = TRUE)]), ]), error = function(e) rep(NA, 4)))
ci <- apply(bs, 1, quantile, c(.025, .975), na.rm = TRUE)
a7 <- data.frame(group = c("poorest40", "poorest40", "female_mgr", "female_mgr"), measure = c("DNA", "Farmer report", "DNA", "Farmer report"),
                 estimate = e0, lo = ci[1, ], hi = ci[2, ], n = nrow(z), eas = length(ids))
write.csv(a1, "output/tables/yield_area_checks.csv", row.names = FALSE)
write.csv(a2, "output/tables/yield_lag1.csv", row.names = FALSE)
write.csv(a3, "output/tables/yield_weight_test.csv", row.names = FALSE)
write.csv(a4, "output/tables/yield_by_crop.csv", row.names = FALSE)
write.csv(a5, "output/tables/village_icc_linear.csv", row.names = FALSE)
write.csv(a6, "output/tables/dna_pooled_bayes.csv", row.names = FALSE)
write.csv(a7, "output/tables/eth_dna_calibrated_weights.csv", row.names = FALSE)
r3 <- function(d) mutate(d, across(where(is.numeric), ~ round(.x, 3)))
print(r3(a1)); print(r3(a2)); print(cov1); print(r3(a3)); print(r3(a4)); print(r3(a5)); print(r3(as.data.frame(a6))); print(r3(a7))
