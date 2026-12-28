# Yield gains from improved seed within household-crop units across LSMS waves, by gender and poverty.
# Run from the SOCIAL_JUSTICE folder after 01: Rscript code/R/36_yield_panel.R
# Unit: household x crop x wave (plots of one crop in one household pooled, area-weighted). Yield in kg per hectare.
# D = 1 when at least half the crop's area is planted with improved seed. Female = every plot of the crop managed by women.
# Poor = household in the poorest 40% in its first observed wave (predetermined).
# (a) Two-way fixed effects: log yield on D, household-crop FE and country x region x wave FE, log area as control;
#     a second model adds fertiliser and irrigation. Interactions D x female and D x poor in the same model.
# (b) Heterogeneity-robust estimator for on/off treatment (de Chaisemartin and D'Haultfoeuille 2020, DID_M), written out:
#     for each pair of consecutive waves, joiners (0 to 1) against units at 0 in both waves, and stayers at 1 against
#     leavers (1 to 0), in the same country; averaged with switcher counts as weights. Placebo: joiners' change in the
#     wave before they join, against the same controls. By group: switchers and controls from that group only.
# (c) Cross-sectional comparison with region x wave FE only, to show how much selection the panel removes.
# Inference: EA-clustered SEs for (a) and (c); 500 bootstrap draws of baseline EAs within country for (b).
suppressPackageStartupMessages({library(dplyr); library(arrow)})
source("code/R/fe_utils.R")
set.seed(20261228)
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

# (a) two-way fixed effects, household-crop and region-wave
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
specs <- list(main = c("D", "la"), interact = c("D", "Dfem", "Dpoor", "la"), inputs = c("D", "Dfem", "Dpoor", "la", "fert", "irr"))
fe <- bind_rows(lapply(names(specs), function(s) bind_rows(
  tw(h, specs[[s]]) |> mutate(country = "Pooled", model = s),
  bind_rows(lapply(unique(h$country), function(cn) tw(h[h$country == cn, ], specs[[s]]) |> mutate(country = cn, model = s))))))

# (c) cross-section with region-wave FE only (no unit FE)
cs <- function(x, xs) {
  x <- as.data.frame(x); Z <- demean2(cbind(x$ly, as.matrix(x[, xs])), x$region_wave, x$region_wave, it = 2)
  X <- Z[, -1, drop = FALSE]; yy <- Z[, 1]; b <- solve(crossprod(X), crossprod(X, yy)); e <- as.vector(yy - X %*% b)
  cl <- x$ea0; G <- length(unique(cl)); br <- solve(crossprod(X))
  meat <- Reduce(`+`, lapply(split(seq_len(nrow(X)), cl), function(i) { s <- crossprod(X[i, , drop = FALSE], e[i]); s %*% t(s) }))
  se <- sqrt(diag(br %*% meat %*% br * G / (G - 1)))
  data.frame(term = xs, est = as.vector(b), se = se, p = 2 * pt(-abs(as.vector(b) / se), G - 1), obs = nrow(x), clusters = G)
}
xsec <- bind_rows(cs(h, c("D", "la")) |> mutate(country = "Pooled"),
                  bind_rows(lapply(unique(h$country), function(cn) cs(h[h$country == cn, ], c("D", "la")) |> mutate(country = cn))))

# (b) DID_M for on/off treatment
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
groups <- list(All = function(x) x, Female = function(x) x[x$female == 1, ], Male = function(x) x[x$female == 0, ],
               Poor = function(x) x[x$poor == 1, ], `Non-poor` = function(x) x[x$poor == 0, ])
samples <- c("Pooled", sort(unique(h$country)))
pick <- function(x, s) if (s == "Pooled") x else x[x$country == s, ]
pt_est <- expand.grid(sample = samples, group = names(groups), stringsAsFactors = FALSE)
res <- t(mapply(function(s, g) didm(groups[[g]](pick(h, s))), pt_est$sample, pt_est$group))
eas <- split(seq_len(nrow(h)), h$ea0); ctry <- sub(" .*", "", names(eas)); byc <- split(names(eas), ctry)
bs <- replicate(500, { s <- unlist(lapply(byc, function(e) sample(e, length(e), replace = TRUE)), use.names = FALSE)
  k <- rep(seq_along(s), lengths(eas[s])); hb <- h[unlist(eas[s], use.names = FALSE), ]; hb$hc <- paste(hb$hc, k)
  as.vector(t(mapply(function(sm, g) didm(groups[[g]](pick(hb, sm)))[c("est", "placebo")], pt_est$sample, pt_est$group))) })
nb <- nrow(pt_est)
se_e <- apply(bs[seq_len(nb), , drop = FALSE], 1, sd, na.rm = TRUE)            # rows 1..nb: estimates; nb+1..2nb: placebos
se_p <- apply(bs[nb + seq_len(nb), , drop = FALSE], 1, sd, na.rm = TRUE)
dm <- pt_est |> mutate(est = res[, "est"], se = se_e, switchers = res[, "switchers"], placebo = res[, "placebo"], placebo_se = se_p,
  lo = est - 1.96 * se, hi = est + 1.96 * se, p = 2 * pnorm(-abs(est / se)), placebo_p = 2 * pnorm(-abs(placebo / placebo_se)))
# group differences (female - male, poor - non-poor), pooled, from the same draws
gd <- bind_rows(lapply(list(c("Female", "Male"), c("Poor", "Non-poor")), function(g) {
  i1 <- which(pt_est$sample == "Pooled" & pt_est$group == g[1]); i2 <- which(pt_est$sample == "Pooled" & pt_est$group == g[2])
  d <- bs[i1, ] - bs[i2, ]; e <- res[i1, "est"] - res[i2, "est"]; s <- sd(d, na.rm = TRUE)
  data.frame(contrast = paste(g, collapse = " minus "), est = e, se = s, lo = e - 1.96 * s, hi = e + 1.96 * s, p = 2 * pnorm(-abs(e / s))) }))

write.csv(fe, "output/tables/yield_panel_twfe.csv", row.names = FALSE)
write.csv(xsec, "output/tables/yield_panel_crosssection.csv", row.names = FALSE)
write.csv(dm, "output/tables/yield_panel_didm.csv", row.names = FALSE)
write.csv(gd, "output/tables/yield_panel_didm_groupdiff.csv", row.names = FALSE)
r3 <- function(d) mutate(d, across(where(is.numeric), ~ round(.x, 3)))
print(r3(fe |> filter(term %in% c("D", "Dfem", "Dpoor")))); print(r3(xsec |> filter(term == "D"))); print(r3(dm)); print(r3(gd))
