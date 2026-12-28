# Fairlie (2005) decomposition of gaps in improved seed use, primary wave of each country, with a linear check.
# Run from the SOCIAL_JUSTICE folder after 01: Rscript code/R/11_fairlie.R
# Gaps: male minus female manager; rest minus poorest 40% (survey-weighted shares).
# Pooled survey-weighted logit of both groups with the group indicator (its coefficient is not used in the switching).
# Matching: each order draws units of the larger group with probability proportional to the survey weight, as many as the
# smaller group, ranks both by predicted probability and pairs them. The explained total and each component are computed
# on the same matched draws with the smaller group's weights, so the components sum to the explained total.
# 100 random orders for the estimate; 95% intervals from 200 EA bootstrap draws (10 orders each, two cores).
# Shares of the gap are reported only where the gap's interval excludes zero.
# Covariate groups: plot size, inputs, tenure, education, household size, main crop, location; wealth quintile in the gender run.
# Linear check: pooled weighted LPM with the group dummy, same sample and covariates (Oaxaca-Blinder, pooled coefficients).
# Check without plot decisions: the same decomposition without plot size and inputs (fertiliser, irrigation), which are
# chosen with the seed and may themselves carry the gap (fairlie_decomposition_noinputs.csv).
suppressPackageStartupMessages({library(arrow); library(dplyr); library(parallel)})
RNGkind("L'Ecuyer-CMRG"); set.seed(20261222)
dir.create("data/processed/fairlie_parts2", showWarnings = FALSE); dir.create("data/processed/fairlie_parts_noinputs", showWarnings = FALSE)
d <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(primary) |>
  mutate(wealth_f = factor(wealth_q), log_area = log(pmax(plot_area_GPS, 0.001)), across(c(inorganic_fertilizer, irrigated, plot_owned, plot_certificate), as.numeric))
groups0 <- list(plot_size = "log_area", inputs = c("inorganic_fertilizer", "irrigated"), tenure = c("plot_owned", "plot_certificate"),
                education = "hh_primary_education", hh_size = "hh_size", crop = "crop", location = c("urban", "remote"))
setup <- function(x, g, drop = NULL) {
  gr <- groups0[setdiff(names(groups0), drop)]; if (all(is.na(x$plot_certificate))) gr$tenure <- "plot_owned"; if (all(is.na(x$remote)) && !is.null(gr$location)) gr$location <- "urban"
  if (g == "female_mgr") gr$wealth <- "wealth_f"
  v <- unlist(gr); x <- x[complete.cases(x[, c("improved", g, v, "pw")]), ]
  for (cv in v) if (is.factor(x[[cv]]) || is.character(x[[cv]])) x[[cv]] <- droplevels(factor(x[[cv]]))
  list(x = x, gr = gr, v = v)
}
fairlie <- function(x, g, gr, v, orders) {
  f <- reformulate(v, "improved")
  m <- suppressWarnings(glm(reformulate(c(v, g), "improved"), family = quasibinomial(), data = x, weights = pw / mean(pw)))
  X <- model.matrix(f, x); b <- coef(m)[colnames(X)]; b[is.na(b)] <- 0
  cols <- lapply(gr, function(vv) unlist(lapply(vv, function(z) grep(paste0("^", z), colnames(X)))))
  A <- which(x[[g]] == 0); B <- which(x[[g]] == 1)
  gap <- weighted.mean(x$improved[A], x$pw[A]) - weighted.mean(x$improved[B], x$pw[B])
  smallB <- length(B) <= length(A)
  contrib <- matrix(0, orders, length(gr), dimnames = list(NULL, names(gr))); tot <- numeric(orders)
  for (r in seq_len(orders)) {
    if (smallB) { a <- sample(A, length(B), replace = TRUE, prob = x$pw[A]); bb <- B; wz <- x$pw[B] }
    else { a <- A; bb <- sample(B, length(A), replace = TRUE, prob = x$pw[B]); wz <- x$pw[A] }
    a <- a[order(plogis(X[a, ] %*% b))]; ob <- order(plogis(X[bb, ] %*% b)); bb <- bb[ob]; if (smallB) wz <- wz[ob]
    Z <- X[a, , drop = FALSE]; p0 <- weighted.mean(plogis(Z %*% b), wz); prev <- p0
    for (k in sample(seq_along(gr))) { Z[, cols[[k]]] <- X[bb, cols[[k]]]; cur <- weighted.mean(plogis(Z %*% b), wz); contrib[r, k] <- prev - cur; prev <- cur }
    tot[r] <- p0 - prev
  }
  out <- c(gap = gap, explained = mean(tot), colMeans(contrib))
  nm <- c("gap", "explained", names(groups0), "wealth"); out[setdiff(nm, names(out))] <- NA; out[nm]
}
lpm <- function(x, g, v) {
  f <- reformulate(c(v, g), "improved"); m <- lm(f, x, weights = pw); X <- model.matrix(reformulate(v), x)
  A <- x[[g]] == 0; B <- x[[g]] == 1; bt <- coef(m)[colnames(X)]; bt[is.na(bt)] <- 0
  gap <- weighted.mean(x$improved[A], x$pw[A]) - weighted.mean(x$improved[B], x$pw[B])
  expl <- sum((colSums(X[A, ] * x$pw[A]) / sum(x$pw[A]) - colSums(X[B, ] * x$pw[B]) / sum(x$pw[B])) * bt)
  c(gap_lpm = gap, explained_lpm = expl)
}
run_all_fairlie <- function(drop = NULL, dir = "data/processed/fairlie_parts2") {
res <- list(); lin <- list()
for (ct in unique(d$country)) for (g in c("female_mgr", "poorest40")) {
  s <- setup(filter(d, country == ct), g, drop); x <- s$x
  lin[[paste(ct, g)]] <- data.frame(country = ct, group = g, t(lpm(x, g, s$v)))
  part <- sprintf("%s/%s_%s.rds", dir, ct, g)
  if (file.exists(part)) { res[[paste(ct, g)]] <- readRDS(part); next }
  e0 <- fairlie(x, g, s$gr, s$v, 100)
  ids <- split(seq_len(nrow(x)), x$ea_id_merge)
  bs <- simplify2array(mclapply(1:200, function(i) { y <- x[unlist(ids[sample(names(ids), replace = TRUE)]), ]
    tryCatch(fairlie(y, g, s$gr, s$v, 10), error = function(e) rep(NA_real_, length(e0))) }, mc.cores = 2))
  res[[paste(ct, g)]] <- data.frame(country = ct, group = g, component = names(e0), estimate = e0,
                                    lo = apply(bs, 1, quantile, .025, na.rm = TRUE), hi = apply(bs, 1, quantile, .975, na.rm = TRUE), n = nrow(x))
  saveRDS(res[[paste(ct, g)]], part); cat(ct, g, "done\n")
}
  list(res = res, lin = lin)
}
out <- run_all_fairlie(); res <- out$res; lin <- out$lin
fr <- bind_rows(res) |> group_by(country, group) |>
  mutate(gap_excl0 = lo[component == "gap"] > 0 | hi[component == "gap"] < 0,
         share_of_gap = ifelse(gap_excl0, estimate / estimate[component == "gap"], NA),
         parts_sum = sum(estimate[!component %in% c("gap", "explained")], na.rm = TRUE)) |> ungroup()
write.csv(fr, "output/tables/fairlie_decomposition.csv", row.names = FALSE)
ob <- bind_rows(lin) |> left_join(fr |> filter(component == "explained") |> select(country, group, explained_fairlie = estimate, gap_excl0), by = c("country", "group")) |>
  left_join(fr |> filter(component == "gap") |> select(country, group, gap_fairlie = estimate), by = c("country", "group")) |>
  mutate(share_lpm = ifelse(gap_excl0, explained_lpm / gap_lpm, NA), share_fairlie = ifelse(gap_excl0, explained_fairlie / gap_fairlie, NA))
write.csv(ob, "output/tables/decomposition_lpm_vs_fairlie.csv", row.names = FALSE)
# Check without plot size and inputs
o2 <- run_all_fairlie(drop = c("plot_size", "inputs"), dir = "data/processed/fairlie_parts_noinputs")
fr2 <- bind_rows(o2$res) |> group_by(country, group) |>
  mutate(gap_excl0 = lo[component == "gap"] > 0 | hi[component == "gap"] < 0,
         share_of_gap = ifelse(gap_excl0, estimate / estimate[component == "gap"], NA)) |> ungroup()
write.csv(fr2, "output/tables/fairlie_decomposition_noinputs.csv", row.names = FALSE)

