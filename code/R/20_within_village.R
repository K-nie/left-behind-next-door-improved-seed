
# Where do the gaps lie? Between villages (EAs) or within them.
# Run from the SOCIAL_JUSTICE folder: Rscript code/R/20_within_village.R
# Linear probability models of improved seed on the four groups, main crop and log plot area,
# survey-weighted (weights rescaled to sum to one within each country), primary waves.
# Total gap: country fixed effects. Within-village gap: EA fixed effects.
# Between-village share = 1 - within / total. EA-cluster bootstrap (200 draws, within country).
# Check: conditional logit with EA strata against a logit with country effects, both on EAs where use varies.
# Samples: pooled, pooled without Malawi, pooled without Malawi and Tanzania, pooled EAs with at least one adopter
# and one non-adopter, and each country. Plots more than 5 km from their EA's main point (moved) are left out.
# Also reported: the share of EAs (and of plots in them) where improved seed use varies, and where each group varies.
# Remoteness is set from distance to the population centre, which is almost constant within an EA; its within-village
# estimate is reported only where at least 20% of EAs vary in it.
suppressPackageStartupMessages({library(arrow); library(dplyr); library(survival)})
set.seed(20261222)
d <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(primary, !moved) |>
  mutate(log_area = log(pmax(plot_area_GPS, 0.001)), ea = paste(country, ea_id_merge)) |>
  filter(!is.na(improved), !is.na(poorest40), !is.na(female_mgr), !is.na(youth_mgr), !is.na(remote), is.finite(log_area)) |>
  group_by(country) |> mutate(w = pw / sum(pw)) |> ungroup()
d$crop <- factor(d$crop)
grp <- c("poorest40", "female_mgr", "youth_mgr", "remote")
Xm <- function(x) cbind(as.matrix(x[, grp]), model.matrix(~ crop, x)[, -1, drop = FALSE], log_area = x$log_area)
wdemean <- function(M, f, w) { s <- rowsum(M * w, f); sw <- rowsum(w, f); M - (s / as.vector(sw))[as.character(f), , drop = FALSE] }
fitfe <- function(x, fe) {
  X <- Xm(x); y <- x$improved; w <- x$w
  Z <- wdemean(cbind(y, X), x[[fe]], w); yy <- Z[, 1]; XX <- Z[, -1, drop = FALSE]
  keep <- apply(XX, 2, function(v) sum(w * v^2) > 1e-10 * sum(w))
  XX <- XX[, keep, drop = FALSE]
  f <- lm.wfit(XX, yy, w); b <- f$coefficients
  e <- yy - XX %*% b; br <- solve(crossprod(XX * w, XX))
  meat <- Reduce(`+`, lapply(split(seq_len(nrow(XX)), x$ea), function(i) { s <- crossprod(XX[i, , drop = FALSE] * w[i], e[i]); s %*% t(s) }))
  G <- length(unique(x$ea)); V <- br %*% meat %*% br * G / (G - 1)
  out <- setNames(rep(NA_real_, length(grp)), grp); se <- out
  nm <- intersect(grp, names(b)); out[nm] <- b[nm]; se[nm] <- sqrt(diag(V))[match(nm, colnames(XX))]
  list(b = out, se = se)
}
one <- function(x) { t <- fitfe(x, "country"); wi <- fitfe(x, "ea"); list(t = t, w = wi) }
boot <- function(x, B = 200) {
  rows <- split(seq_len(nrow(x)), x$ea); ctry <- tapply(x$country, x$ea, `[`, 1)[names(rows)]
  byc <- split(names(rows), ctry)
  t(replicate(B, {
    s <- unlist(lapply(byc, function(e) sample(e, length(e), replace = TRUE)), use.names = FALSE)
    idx <- unlist(rows[s], use.names = FALSE); xb <- x[idx, ]
    xb$ea <- rep(seq_along(s), lengths(rows[s]))   # resampled copies are separate EAs
    o <- one(xb); c(o$t$b, o$w$b)
  }))
}
res <- list()
mixed <- d |> group_by(ea) |> filter(any(improved == 1), any(improved == 0)) |> ungroup()
samples <- list(Pooled = d, `Pooled without Malawi` = d[d$country != "Malawi", ],
                `Pooled without Malawi and Tanzania` = d[!d$country %in% c("Malawi", "Tanzania"), ],
                `Pooled, EAs with adopters and non-adopters` = mixed)
for (ct in sort(unique(d$country))) samples[[ct]] <- d[d$country == ct, ]
for (s in names(samples)) {
  x <- samples[[s]]
  o <- one(x); bb <- boot(x, 200)
  vary <- function(v) tapply(v, x$ea, function(z) length(unique(z)) > 1)
  vu <- vary(x$improved)
  for (g in grp) {
    vg <- vary(x[[g]])
    if (g == "remote" && mean(vg) < 0.2) { o$w$b[g] <- NA }
    tb <- bb[, match(g, grp)]; wb <- bb[, length(grp) + match(g, grp)]
    if (is.na(o$w$b[g])) wb[] <- NA
    sh <- 1 - wb / tb
    res[[paste(s, g)]] <- data.frame(sample = s, group = g, plots = nrow(x), eas = length(unique(x$ea)),
      total = o$t$b[g], total_lo = quantile(tb, .025, na.rm = TRUE), total_hi = quantile(tb, .975, na.rm = TRUE),
      within = o$w$b[g], within_lo = quantile(wb, .025, na.rm = TRUE), within_hi = quantile(wb, .975, na.rm = TRUE),
      between_share = 1 - o$w$b[g] / o$t$b[g], share_lo = quantile(sh, .025, na.rm = TRUE), share_hi = quantile(sh, .975, na.rm = TRUE),
      eas_use_varies = mean(vu), plots_in_varying_eas = mean(vu[x$ea]), eas_group_varies = mean(vg))
  }
  cat(s, "done\n")
}
out <- bind_rows(res); rownames(out) <- NULL
write.csv(out, "output/tables/within_village_gaps.csv", row.names = FALSE)
print(out |> mutate(across(where(is.numeric) & !c(plots, eas), ~ round(.x, 3))))
# Conditional logit check (pooled)
cl <- clogit(improved ~ poorest40 + female_mgr + youth_mgr + crop + log_area + strata(ea), data = mixed, method = "approximate")
lg <- glm(improved ~ poorest40 + female_mgr + youth_mgr + crop + log_area + country, data = mixed, family = binomial())   # same covariates and EAs as the clogit; both unweighted
ck <- data.frame(group = c("poorest40", "female_mgr", "youth_mgr"), logit_country_fe = coef(lg)[c("poorest40", "female_mgr", "youth_mgr")],
                 clogit_ea = coef(cl)[c("poorest40", "female_mgr", "youth_mgr")])
ck$ratio <- ck$clogit_ea / ck$logit_country_fe
write.csv(ck, "output/tables/within_village_clogit_check.csv", row.names = FALSE); print(ck)

