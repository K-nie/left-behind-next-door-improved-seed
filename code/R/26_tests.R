
# Placebo tests for the village results. Run from the SOCIAL_JUSTICE folder after 20: Rscript code/R/26_tests.R
# (1) Village share of variation: one-way ANOVA intraclass correlation of improved seed by EA within country
#     (country-demeaned), against 200 placebo draws with EA labels permuted across plots within country.
# (2) Within-village gaps: the between-village share of the poverty and gender gaps (linear models as in 20)
#     with EA labels permuted within country, 200 draws. Under the placebo the share should be near zero.
suppressPackageStartupMessages({library(arrow); library(dplyr)})
set.seed(20261222)
d <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(primary, !moved) |>
  mutate(log_area = log(pmax(plot_area_GPS, 0.001)), ea = paste(country, ea_id_merge)) |>
  filter(!is.na(improved), !is.na(poorest40), !is.na(female_mgr), !is.na(youth_mgr), !is.na(remote), is.finite(log_area)) |>
  group_by(country) |> mutate(w = pw / sum(pw), y = improved - mean(improved)) |> ungroup()
d$crop <- factor(d$crop)
icc <- function(y, g) { n <- tapply(y, g, length); m <- tapply(y, g, mean); k <- length(n); N <- length(y); gm <- mean(y)
  msb <- sum(n * (m - gm)^2) / (k - 1); msw <- (sum((y - gm)^2) - sum(n * (m - gm)^2)) / (N - k); n0 <- (N - sum(n^2) / N) / (k - 1)
  (msb - msw) / (msb + (n0 - 1) * msw) }
perm_ea <- function(x) ave(seq_len(nrow(x)), x$country, FUN = function(i) i[sample.int(length(i))])
obs <- icc(d$y, d$ea)
pl <- replicate(200, { k <- perm_ea(d); icc(d$y, d$ea[k]) })
t1 <- data.frame(test = "ICC of improved seed by EA", observed = obs, placebo_mean = mean(pl), placebo_q975 = quantile(pl, .975), p_perm = mean(pl >= obs))
grp <- c("poorest40", "female_mgr", "youth_mgr", "remote")
wdm <- function(M, f, w) { s <- rowsum(M * w, f); sw <- rowsum(w, f); M - (s / as.vector(sw))[as.character(f), , drop = FALSE] }
co <- function(x, fe) { X <- model.matrix(reformulate(c(grp, "crop", "log_area")), x)[, -1]; Z <- wdm(cbind(x$improved, X), x[[fe]], x$w)
  keep <- apply(Z[, -1], 2, function(v) sum(x$w * v^2) > 1e-10); b <- lm.wfit(Z[, -1][, keep], Z[, 1], x$w)$coefficients; b[c("poorest40", "female_mgr")] }
tot <- co(d, "country"); wi <- co(d, "ea"); sh_obs <- 1 - wi / tot
ps <- t(replicate(200, { x <- d; x$ea <- d$ea[perm_ea(d)]; 1 - co(x, "ea") / tot }))
t2 <- data.frame(test = paste("between-village share,", c("poorest40", "female_mgr")), observed = sh_obs, placebo_mean = colMeans(ps),
                 placebo_q975 = apply(ps, 2, quantile, .975), p_perm = colMeans(sweep(ps, 2, sh_obs, ">=")))
out <- rbind(t1, t2); rownames(out) <- NULL
write.csv(out, "output/tables/village_placebo_tests.csv", row.names = FALSE); print(out, digits = 3)

