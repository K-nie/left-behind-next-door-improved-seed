# Seed supply in the village and improved seed use: Malawi 2019 (IHPS community module) and Ethiopia 2018/19
# (ESS4 community questionnaire). Run from the SOCIAL_JUSTICE folder: Rscript code/R/41_seed_supply.R
# Malawi supply: number of hybrid maize seed sellers and of fertiliser sellers in the community (com_cf12, com_cf11).
# Ethiopia supply: cooperative in the kebele, extension agent resident, weekly market in the community,
# private dealers as the main seed source (from 21_village_traits.R, data/processed/ea_traits_eth_w4.csv).
# 1. EA level: share of EAs with any use, and mean EA use, by supply measure (survey-weighted EA means).
# 2. Plot level: weighted LPM of improved seed on the four groups, main crop, log area and the supply measure
#    (country-level model), and with EA fixed effects plus group x supply interactions (does the within-village
#    gap differ where seed is sold?). EA-clustered standard errors.
suppressPackageStartupMessages({library(dplyr); library(arrow); library(haven)})
grp <- c("poorest40", "female_mgr", "youth_mgr", "remote")
wdemean <- function(M, f, w) { s <- rowsum(M * w, f); sw <- rowsum(w, f); M - (s / as.vector(sw))[as.character(f), , drop = FALSE] }
fit <- function(x, extra, fe) {
  X <- cbind(as.matrix(x[, c(grp, extra)]), model.matrix(~ crop, x)[, -1, drop = FALSE], log_area = x$log_area)
  f0 <- if (fe) x$ea else rep(1, nrow(x))
  Z <- wdemean(cbind(x$improved, X), f0, x$w); yy <- Z[, 1]; XX <- Z[, -1, drop = FALSE]
  keep <- apply(XX, 2, function(v) sum(x$w * v^2) > 1e-10 * sum(x$w)); XX <- XX[, keep, drop = FALSE]
  b <- lm.wfit(XX, yy, x$w)$coefficients; e <- yy - XX %*% b; br <- solve(crossprod(XX * x$w, XX))
  meat <- Reduce(`+`, lapply(split(seq_len(nrow(XX)), x$ea), function(i) { s <- crossprod(XX[i, , drop = FALSE] * x$w[i], e[i]); s %*% t(s) }))
  G <- length(unique(x$ea)); V <- br %*% meat %*% br * G / (G - 1)
  tt <- intersect(c(grp, extra), names(b))
  data.frame(term = tt, est = b[tt], se = sqrt(diag(V))[match(tt, colnames(XX))], n = nrow(x), eas = G, row.names = NULL) |>
    mutate(lo = est - 1.96 * se, hi = est + 1.96 * se, p = 2 * pnorm(-abs(est / se)))
}
prep <- function(x) { x <- x |> mutate(log_area = log(pmax(plot_area_GPS, 0.001))) |>
  filter(!is.na(improved), !is.na(poorest40), !is.na(female_mgr), !is.na(youth_mgr), !is.na(remote), is.finite(log_area)) |>
  mutate(w = pw / sum(pw)); x$crop <- factor(x$crop); x }
pl <- read_parquet("data/processed/plots_lsms6.parquet")
# Malawi
mc <- read_dta("data/raw/malawi/ihps/com_cf1_19.dta", col_select = c(ea_id, com_cf11, com_cf12)) |> zap_labels() |> filter(!is.na(com_cf12)) |>
  group_by(ea_id) |> summarise(fert_sellers = max(com_cf11, na.rm = TRUE), seed_sellers = max(com_cf12, na.rm = TRUE), .groups = "drop") |>
  mutate(across(c(fert_sellers, seed_sellers), ~ ifelse(is.finite(.x), .x, NA)), seed_seller = as.integer(seed_sellers > 0))
mw <- pl |> filter(country == "Malawi", primary, !moved) |> mutate(ea = ea_id_merge) |> left_join(mc, by = c("ea_id_merge" = "ea_id")) |>
  filter(!is.na(seed_seller)) |> prep()
# Ethiopia 2018/19
et <- read.csv("data/processed/ea_traits_eth_w4.csv", colClasses = c(ea_id_merge = "character")) |> select(ea_id_merge, cooperative, extension_agent, weekly_market, seed_source_private)
ew <- pl |> filter(country == "Ethiopia", wave == 4, !moved) |> mutate(ea = ea_id_merge) |> left_join(et, by = "ea_id_merge") |>
  filter(!is.na(cooperative), !is.na(weekly_market)) |> prep()
cat("Malawi plots with community data:", nrow(mw), " EAs:", length(unique(mw$ea)), "\n")
cat("Ethiopia 2018/19 plots with community data:", nrow(ew), " EAs:", length(unique(ew$ea)), "\n")
eas <- function(x, s, ctry) x |> group_by(ea, sv = .data[[s]]) |> summarise(u = weighted.mean(improved, pw), wt = sum(pw), .groups = "drop") |>
  group_by(supply_present = sv) |> summarise(eas = n(), share_eas_any_use = weighted.mean(u > 0, wt), mean_use = weighted.mean(u, wt), .groups = "drop") |>
  mutate(country = ctry, measure = s)
ea_tab <- bind_rows(eas(mw, "seed_seller", "Malawi"), eas(ew, "cooperative", "Ethiopia"), eas(ew, "extension_agent", "Ethiopia"),
                    eas(ew, "weekly_market", "Ethiopia"), eas(filter(ew, !is.na(seed_source_private)), "seed_source_private", "Ethiopia"))
write.csv(ea_tab, "output/tables/seed_supply_ea.csv", row.names = FALSE); print(ea_tab)
inter <- function(x, s) { for (g in c("poorest40", "female_mgr")) x[[paste0(g, "_x_", s)]] <- x[[g]] * x[[s]]; x }
mw <- inter(mw, "seed_seller")
ms <- c("cooperative", "weekly_market")   # extension agents are resident in 205 of 211 EAs, too few without one
for (s in ms) ew <- inter(ew, s)
r <- bind_rows(
  fit(mw, "seed_seller", FALSE) |> mutate(country = "Malawi", model = "country level, seed seller in village"),
  fit(mw, c("poorest40_x_seed_seller", "female_mgr_x_seed_seller"), TRUE) |> mutate(country = "Malawi", model = "within village, gap x seed seller"),
  bind_rows(lapply(ms, function(s) fit(ew, s, FALSE) |> mutate(country = "Ethiopia", model = paste("country level,", s)))),
  bind_rows(lapply(ms, function(s) fit(ew, paste0(c("poorest40", "female_mgr"), "_x_", s), TRUE) |> mutate(country = "Ethiopia", model = paste("within village, gap x", s)))))
write.csv(r, "output/tables/seed_supply_gaps.csv", row.names = FALSE)
print(r |> filter(!term %in% c("youth_mgr", "remote")) |> transmute(country, model, term, est = round(est, 3), lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 2), n))
