# Socio-economic factors behind the within-village gaps, tenure and gender, and seed use beside subsidy receipt.
# Run from the SOCIAL_JUSTICE folder after 01 and 08a: Rscript code/R/27_socioeconomic.R
# Part 1. Gelbach decomposition of the within-village (EA fixed-effects) gender and poverty gaps in a weighted
#   linear probability model: base covariates are the four groups, main crop and log plot area; added blocks are
#   education, labour, tenure, off-farm and assets, and shocks. EA bootstrap within country (200 draws).
# Part 2. Within-village gaps in plot ownership and land certificates for female managers and the poorest 40%.
# Part 3. Ghana 2009/10: concentration of improved seed use and of subsidy receipt in the same households.
suppressPackageStartupMessages({library(arrow); library(dplyr); library(haven)})
set.seed(20261223)
h <- readRDS("data/processed/household_panel_food.rds") |>
  select(country, wave, hh_id_merge, hh_dependency_ratio, nonfarm_enterprise, hh_shock, hh_electricity_access) |>
  distinct(country, wave, hh_id_merge, .keep_all = TRUE)
d <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(primary, !moved) |>
  mutate(log_area = log(pmax(plot_area_GPS, 0.001)), ea = paste(country, ea_id_merge)) |>
  filter(!is.na(improved), !is.na(poorest40), !is.na(female_mgr), !is.na(youth_mgr), !is.na(remote), is.finite(log_area)) |>
  left_join(h, by = c("country", "wave", "hh_id_merge")) |>
  mutate(edu = hh_primary_education, log_hhsize = log(pmax(hh_size, 1)), dep = hh_dependency_ratio,
         owned = plot_owned, cert = plot_certificate, nonfarm = nonfarm_enterprise, elec = hh_electricity_access, shock = hh_shock)
zv <- c("edu", "log_hhsize", "dep", "owned", "cert", "nonfarm", "elec", "shock")
miss <- sapply(d[zv], function(v) round(mean(is.na(v)) * 100, 1)); print(miss)
for (v in zv) { m <- is.na(d[[v]]); d[[paste0(v, "_na")]] <- as.numeric(m); d[[v]][m] <- 0 }
d <- d |> group_by(country) |> mutate(w = pw / sum(pw)) |> ungroup(); d$crop <- factor(d$crop)
blocks <- list(Education = "edu", Labour = c("log_hhsize", "dep"), Tenure = c("owned", "cert"), `Off-farm and assets` = c("nonfarm", "elec"), Shocks = "shock")
Zn <- c(zv, paste0(zv, "_na"))
grp <- c("poorest40", "female_mgr", "youth_mgr", "remote")
wdemean <- function(M, f, w) { s <- rowsum(M * w, f); sw <- rowsum(w, f); M - (s / as.vector(sw))[as.character(f), , drop = FALSE] }
wls <- function(X, y, w) { k <- apply(X, 2, function(v) sum(w * v^2) > 1e-10 * sum(w)); b <- rep(0, ncol(X)); names(b) <- colnames(X)
  b[k] <- lm.wfit(X[, k, drop = FALSE], y, w)$coefficients; b[is.na(b)] <- 0; b }
gel <- function(x) {
  X0 <- cbind(as.matrix(x[, grp]), model.matrix(~ crop, x)[, -1, drop = FALSE], log_area = x$log_area); Z <- as.matrix(x[, Zn])
  D <- wdemean(cbind(y = x$improved, X0, Z), x$ea, x$w); y <- D[, 1]; X0d <- D[, colnames(X0), drop = FALSE]; Zd <- D[, Zn, drop = FALSE]
  bb <- wls(X0d, y, x$w); bf <- wls(cbind(X0d, Zd), y, x$w)
  dl <- sapply(Zn, function(z) wls(X0d, Zd[, z], x$w)[c("poorest40", "female_mgr")])
  out <- c()
  for (g in c("poorest40", "female_mgr")) {
    ctr <- dl[g, ] * bf[Zn]
    bl <- sapply(blocks, function(v) sum(ctr[c(v, paste0(v, "_na"))]))
    out <- c(out, setNames(c(bb[g], bf[g], bb[g] - bf[g], bl, dl[g, c("owned", "cert")]),
                           paste(g, c("base", "full", "explained", names(blocks), "gap_owned", "gap_cert"), sep = "|")))
  }
  out }
boot <- function(x, B = 200) { rows <- split(seq_len(nrow(x)), x$ea); ctry <- tapply(x$country, x$ea, `[`, 1)[names(rows)]; byc <- split(names(rows), ctry)
  t(replicate(B, { s <- unlist(lapply(byc, function(e) sample(e, length(e), replace = TRUE)), use.names = FALSE)
    xb <- x[unlist(rows[s], use.names = FALSE), ]; xb$ea <- rep(seq_along(s), lengths(rows[s])); gel(xb) })) }
res <- list()
for (s in c("Pooled", sort(unique(d$country)))) {
  x <- if (s == "Pooled") d else d[d$country == s, ]
  est <- gel(x); bb <- boot(x)
  res[[s]] <- data.frame(sample = s, plots = nrow(x), eas = length(unique(x$ea)), term = names(est), est = est,
                         lo = apply(bb, 2, quantile, 0.025, na.rm = TRUE), hi = apply(bb, 2, quantile, 0.975, na.rm = TRUE))
  cat(s, "done\n")
}
out <- bind_rows(res) |> tidyr::separate(term, c("group", "part"), sep = "\\|"); rownames(out) <- NULL
write.csv(out, "output/tables/socioeconomic_gelbach.csv", row.names = FALSE)
print(out |> filter(sample == "Pooled") |> mutate(across(c(est, lo, hi), ~ round(.x * 100, 2))))
print(out |> filter(part %in% c("base", "explained", "Tenure", "gap_owned", "gap_cert"), group == "female_mgr") |> mutate(across(c(est, lo, hi), ~ round(.x * 100, 2))))
# Part 3. Ghana 2009/10
g <- read_dta("data/raw/ghana/gsps/Data/Wave 1/s4aviii1.dta")
imp_lab <- c("MoFA", "Branded", "Other improved", "NGO/Private extension", "GM")
nm <- c("s4aviii_249", "s4aviii_254", "s4aviii_259", "s4aviii_264")
L <- lapply(nm, function(v) data.frame(FPrimary = g$FPrimary, lab = as.character(as_factor(g[[v]])))) |> bind_rows() |> filter(!is.na(lab))
hs <- L |> group_by(FPrimary) |> summarise(seed_imp = as.numeric(any(lab %in% imp_lab)), seed_imp_u = as.numeric(any(lab %in% c(imp_lab, "Unbranded"))))
sh <- readRDS("data/processed/gha_w1_subsidy_households.rds") |> left_join(hs, by = "FPrimary") |>
  mutate(seed_rec = !is.na(seed_imp), seed_imp = coalesce(seed_imp, 0), seed_imp_u = coalesce(seed_imp_u, 0))
cat("Ghana W1 households", nrow(sh), "with seed records", sum(sh$seed_rec), "\n")
ci <- function(y, rank, w) { o <- order(rank); cw <- cumsum(w[o]) / sum(w); R <- numeric(length(w)); R[o] <- cw - w[o] / (2 * sum(w))
  mu <- weighted.mean(y, w); 2 * sum(w * (y - mu) * (R - weighted.mean(R, w))) / sum(w) / mu }
cb <- function(v, B = 1000) { e <- split(seq_len(nrow(sh)), sh$ea); est <- ci(sh[[v]], sh$wealth_pc, sh$pw)
  bs <- replicate(B, { i <- unlist(e[sample(names(e), length(e), replace = TRUE)]); ci(sh[[v]][i], sh$wealth_pc[i], sh$pw[i]) })
  data.frame(outcome = v, share = weighted.mean(sh[[v]], sh$pw), C = est, lo = quantile(bs, 0.025), hi = quantile(bs, 0.975)) }
gc <- bind_rows(cb("seed_imp"), cb("seed_imp_u"), cb("received"), cb("used_chemical")); rownames(gc) <- NULL
q <- sh |> group_by(quint) |> summarise(seed_imp = weighted.mean(seed_imp, pw), received = weighted.mean(received, pw))
print(gc); print(q)
write.csv(gc, "output/tables/gha_w1_seed_subsidy_concentration.csv", row.names = FALSE)
saveRDS(sh |> select(pw, wealth_pc, seed_imp, received, used_chemical, ea), "data/processed/gha_w1_seed_households.rds")
