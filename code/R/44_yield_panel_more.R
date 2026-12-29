# Further checks on the within-household yield estimates of 36, asked for by reviewers.
# Run from the SOCIAL_JUSTICE folder after 36: Rscript code/R/44_yield_panel_more.R
# Data, unit, treatment and the two estimators are those of 36 (copied here).
# (1) Placebo coverage: joiners observed in the two waves before they join, by country, with the 36 placebo and its SE.
# (2) Pooled estimates without Nigeria, and with equal country weights (mean of country estimates).
# (3) Units that switch once only (no return to the earlier seed type).
# (4) Women's units against men's units only (units with mixed management dropped), in both estimators.
# (5) Misreporting bound: share of the within-unit variance of D that independent misreporting would create,
#     for sensitivity and specificity pairs from 0.95/0.95 to the Ethiopian DNA rates (42); gain divided by the
#     reliability that remains (no correction where reliability falls to zero or below).
# (6) Selection share by country: 1 - within-unit gain / cross-section gain.
# Inference: EA-clustered SEs for two-way FE; 500 bootstrap draws of baseline EAs within country for DID_M.
suppressPackageStartupMessages({library(dplyr); library(arrow)})
source("code/R/fe_utils.R")
set.seed(20261229)
p <- read_parquet("data/processed/plots_lsms6.parquet") |>
  filter(country != "Niger", yield_kg > 0, plot_area_GPS > 0, !is.na(improved), !is.na(main_crop)) |>
  mutate(hh = paste(country, hh_id_merge))
base <- p |> group_by(hh) |> filter(wave == min(wave)) |>
  summarise(poor = as.integer(mean(poorest40, na.rm = TRUE) >= 0.5), ea0 = paste(country[1], ea_id_merge[1]), .groups = "drop")
h <- p |> group_by(country, hh, main_crop, wave, admin_1_name) |>
  summarise(ly = log(weighted.mean(yield_kg, plot_area_GPS)), area = sum(plot_area_GPS),
            sh = weighted.mean(improved, plot_area_GPS), female = as.integer(all(female_mgr == 1)), male = as.integer(all(female_mgr == 0)),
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
cs <- function(x, xs) {
  x <- as.data.frame(x); Z <- demean2(cbind(x$ly, as.matrix(x[, xs])), x$region_wave, x$region_wave, it = 2)
  X <- Z[, -1, drop = FALSE]; yy <- Z[, 1]; b <- solve(crossprod(X), crossprod(X, yy)); e <- as.vector(yy - X %*% b)
  cl <- x$ea0; G <- length(unique(cl)); br <- solve(crossprod(X))
  meat <- Reduce(`+`, lapply(split(seq_len(nrow(X)), cl), function(i) { s <- crossprod(X[i, , drop = FALSE], e[i]); s %*% t(s) }))
  se <- sqrt(diag(br %*% meat %*% br * G / (G - 1)))
  data.frame(term = xs, est = as.vector(b), se = se, p = 2 * pt(-abs(as.vector(b) / se), G - 1), obs = nrow(x), clusters = G)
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

tw36 <- read.csv("output/tables/yield_panel_twfe.csv"); dm36 <- read.csv("output/tables/yield_panel_didm.csv"); xs36 <- read.csv("output/tables/yield_panel_crosssection.csv")
# (1) placebo coverage
key <- paste(h$hc, h$wave)
pc <- h |> arrange(hc, wave) |> group_by(hc) |> mutate(D0 = lag(D), w0 = lag(wave), w00 = lag(wave, 2)) |> ungroup() |>
  filter(!is.na(D0), D0 == 0, D == 1, w0 == wave - 1) |> group_by(country) |>
  summarise(joiners = n(), joiners_two_prior_waves = sum(!is.na(w00) & w00 == wave - 2), .groups = "drop") |>
  left_join(dm36 |> filter(group == "All") |> transmute(country = sample, placebo, placebo_se, placebo_p), by = "country")
# (2) without Nigeria, equal country weights
hn <- h[h$country != "Nigeria", ]
dn <- didm(hn)
eas <- split(seq_len(nrow(hn)), hn$ea0); byc <- split(names(eas), sub(" .*", "", names(eas)))
bsn <- replicate(500, { s <- unlist(lapply(byc, function(e) sample(e, length(e), replace = TRUE)), use.names = FALSE)
  k <- rep(seq_along(s), lengths(eas[s])); hb <- hn[unlist(eas[s], use.names = FALSE), ]; hb$hc <- paste(hb$hc, k); didm(hb)["est"] })
twc <- tw36 |> filter(model == "main", term == "D", country != "Pooled")
dmc <- dm36 |> filter(group == "All", sample != "Pooled", !is.na(est))
two <- bind_rows(
  tw(hn, c("D", "la")) |> filter(term == "D") |> transmute(check = "TWFE without Nigeria", est, se, units = switching_units),
  data.frame(check = "DID_M without Nigeria", est = dn["est"], se = sd(bsn, na.rm = TRUE), units = dn["switchers"]),
  data.frame(check = "TWFE, equal country weights", est = mean(twc$est), se = sqrt(sum(twc$se^2)) / nrow(twc), units = NA),
  data.frame(check = "DID_M, equal country weights", est = mean(dmc$est), se = sqrt(sum(dmc$se^2)) / nrow(dmc), units = NA)) |>
  mutate(lo = est - 1.96 * se, hi = est + 1.96 * se, p = 2 * pnorm(-abs(est / se)))
# (3) single switch
nsw <- h |> arrange(hc, wave) |> group_by(hc) |> summarise(changes = sum(diff(D) != 0), .groups = "drop")
h1 <- h |> filter(hc %in% nsw$hc[nsw$changes <= 1])
three <- bind_rows(tw(h1, c("D", "la")) |> mutate(check = "units switching at most once"),
                   tw(h1, c("D", "Dfem", "Dpoor", "la")) |> mutate(check = "units switching at most once, interactions")) |> filter(term %in% c("D", "Dfem", "Dpoor"))
# (4) women against men only
hm <- h |> filter(female == 1 | male == 1)
fm_tw <- tw(hm, c("D", "Dfem", "la")) |> filter(term %in% c("D", "Dfem")) |> mutate(check = "TWFE, women's and men's units only")
# DID_M female minus male on the same sample, bootstrapped
fd <- function(x) didm(x[x$female == 1, ])["est"] - didm(x[x$male == 1, ])["est"]
eas <- split(seq_len(nrow(hm)), hm$ea0); byc <- split(names(eas), sub(" .*", "", names(eas)))
bsf <- replicate(500, { s <- unlist(lapply(byc, function(e) sample(e, length(e), replace = TRUE)), use.names = FALSE)
  k <- rep(seq_along(s), lengths(eas[s])); hb <- hm[unlist(eas[s], use.names = FALSE), ]; hb$hc <- paste(hb$hc, k); fd(hb) })
f0 <- fd(hm)
four <- bind_rows(fm_tw |> transmute(check, term, est, se, units = switching_units),
  data.frame(check = "DID_M women minus men, women's and men's units only", term = "Dfem", est = f0, se = sd(bsf, na.rm = TRUE),
             units = didm(hm[hm$female == 1, ])["switchers"] + didm(hm[hm$male == 1, ])["switchers"])) |>
  mutate(lo = est - 1.96 * se, hi = est + 1.96 * se, p = 2 * pnorm(-abs(est / se)))
# (5) misreporting bound
mc <- read.csv("output/tables/dna_misclassification.csv")
eth_sens <- mean(mc$estimate[mc$sample == "Ethiopia three crops" & mc$stat == "sensitivity" & mc$level %in% c("poor yes", "poor no")])
eth_spec <- mean(mc$estimate[mc$sample == "Ethiopia three crops" & mc$stat == "specificity" & mc$level %in% c("poor yes", "poor no")])
hu <- h |> group_by(hc) |> filter(n() >= 2) |> ungroup()
Dw <- as.vector(demean2(matrix(hu$D), hu$hc, hu$region_wave)); vw <- mean(Dw^2)
Tbar <- mean(table(hu$hc)); pi1 <- mean(hu$D)
rates <- data.frame(sensitivity = c(0.95, 0.90, 0.80, eth_sens), specificity = c(0.95, 0.95, 0.90, eth_spec),
                    label = c("0.95 / 0.95", "0.90 / 0.95", "0.80 / 0.90", "Ethiopian DNA rates"))
b0 <- tw36$est[tw36$model == "main" & tw36$country == "Pooled" & tw36$term == "D"]
five <- rates |> mutate(error_var = pi1 * (1 - sensitivity) + (1 - pi1) * (1 - specificity),
                        noise_within = error_var * (Tbar - 1) / Tbar, observed_within = vw,
                        reliability = 1 - noise_within / observed_within,
                        corrected_gain = ifelse(reliability > 0, b0 / reliability, NA))
# (6) selection share
six <- twc |> select(country, within = est) |> left_join(xs36 |> filter(term == "D") |> select(country, across = est), by = "country") |>
  bind_rows(data.frame(country = "Pooled", within = b0, across = xs36$est[xs36$country == "Pooled" & xs36$term == "D"])) |>
  mutate(selection_share = 1 - within / across)
write.csv(pc, "output/tables/yield_panel_placebo_coverage.csv", row.names = FALSE)
write.csv(two, "output/tables/yield_panel_weighting.csv", row.names = FALSE)
write.csv(three, "output/tables/yield_panel_single_switch.csv", row.names = FALSE)
write.csv(four, "output/tables/yield_panel_women_men.csv", row.names = FALSE)
write.csv(five, "output/tables/yield_panel_misreport_bound.csv", row.names = FALSE)
write.csv(six, "output/tables/yield_panel_selection_share.csv", row.names = FALSE)
r3 <- function(d) mutate(d, across(where(is.numeric), ~ round(.x, 3)))
print(r3(pc)); print(r3(two)); print(r3(three)); print(r3(four)); print(r3(five)); print(r3(six))
