# Malawi seed and fertiliser vouchers and the within-village gaps (IHPS 2019, primary wave).
# Run from the SOCIAL_JUSTICE folder: Rscript code/R/40_vouchers.R
# Coupons: ag_mod_e1 (any coupon received, type, household member who received it; member sex from hh_mod_b).
# Seed source: ag_mod_h, by seed type. Improved maize = hybrid or composite/OPV (not recycled hybrid).
# Plots: primary Malawi wave, plots within 5 km of their EA point, as in 20_within_village.R.
# Models: survey-weighted linear probability models with EA fixed effects and EA-clustered standard errors,
# on poorest 40%, female manager, manager under 35, remote, main crop and log plot area.
suppressPackageStartupMessages({library(dplyr); library(arrow); library(haven)})
raw <- "data/raw/malawi/ihps"
grp <- c("poorest40", "female_mgr", "youth_mgr", "remote")
sex <- read_dta(file.path(raw, "hh_mod_b_19.dta"), col_select = c(y4_hhid, id_code, hh_b03)) |> zap_labels() |>
  transmute(y4_hhid, id_code, female_member = as.integer(hh_b03 == 2))
cp <- read_dta(file.path(raw, "ag_mod_e1_19.dta")) |> zap_labels()
ctype <- read_dta(file.path(raw, "ag_mod_e1_19.dta"), col_select = ag_e0c) |> as_factor() |> pull(ag_e0c) |> as.character()
cp$type <- ctype
cr <- cp |> filter(ag_e01 == 1, !is.na(ag_e0b)) |> left_join(sex, by = c("y4_hhid", "ag_e0b" = "id_code"))
cat("Coupon rows with a recipient:", nrow(cr), " recipient sex matched:", sum(!is.na(cr$female_member)), "\n")
seedtype <- grepl("SEED", toupper(cr$type))
hc <- cp |> group_by(y4_hhid) |> summarise(coupon_any = as.integer(any(ag_e01 == 1, na.rm = TRUE)), .groups = "drop") |>
  left_join(cr |> mutate(seed = seedtype) |> group_by(y4_hhid) |>
              summarise(coupon_seed = as.integer(any(seed)), coupon_woman = as.integer(any(female_member == 1, na.rm = TRUE)),
                        coupon_man = as.integer(any(female_member == 0, na.rm = TRUE)),
                        coupon_seed_woman = as.integer(any(seed & female_member == 1, na.rm = TRUE)), .groups = "drop"),
            by = "y4_hhid") |>
  mutate(across(c(coupon_seed, coupon_woman, coupon_man, coupon_seed_woman), ~ coalesce(.x, 0L)))
h <- read_dta(file.path(raw, "ag_mod_h_19.dta"), col_select = c(y4_hhid, crop_code, ag_h03, ag_h04, ag_h37, ag_h41))
h$type <- as.character(as_factor(h$crop_code)); h <- zap_labels(h)
hm <- h |> filter(type %in% c("MAIZE HYBRID", "MAIZE COMPOSITE/OPV")) |> group_by(y4_hhid) |>
  summarise(impmaize_coupon = as.integer(any(ag_h03 == 1, na.rm = TRUE)), impmaize_bought = as.integer(any(ag_h04 == 1, na.rm = TRUE)),
            impmaize_free = as.integer(any(ag_h37 == 1, na.rm = TRUE)), impmaize_saved = as.integer(any(ag_h41 == 1, na.rm = TRUE)), .groups = "drop")
d <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(country == "Malawi", primary, !moved) |>
  mutate(log_area = log(pmax(plot_area_GPS, 0.001)), ea = ea_id_merge) |>
  filter(!is.na(improved), !is.na(poorest40), !is.na(female_mgr), !is.na(youth_mgr), !is.na(remote), is.finite(log_area)) |>
  left_join(hc, by = c("hh_id_merge" = "y4_hhid")) |> left_join(hm, by = c("hh_id_merge" = "y4_hhid")) |>
  mutate(across(c(coupon_any, coupon_seed, coupon_woman, coupon_man, coupon_seed_woman), ~ coalesce(.x, 0L)),
         across(starts_with("impmaize_"), ~ coalesce(.x, 0L)),
         w = pw / sum(pw))
d$crop <- factor(d$crop)
cat("Malawi plots:", nrow(d), " EAs:", length(unique(d$ea)), " households:", length(unique(d$hh_id_merge)), "\n")
wdemean <- function(M, f, w) { s <- rowsum(M * w, f); sw <- rowsum(w, f); M - (s / as.vector(sw))[as.character(f), , drop = FALSE] }
fit <- function(x, y, extra = character(0), fe = "ea", g = grp, crop = TRUE) {
  X <- cbind(as.matrix(x[, c(g, extra)]), if (crop) model.matrix(~ crop, x)[, -1, drop = FALSE], log_area = x$log_area)
  f0 <- if (fe == "ea") x$ea else rep(1, nrow(x))
  Z <- wdemean(cbind(x[[y]], X), f0, x$w); yy <- Z[, 1]; XX <- Z[, -1, drop = FALSE]
  keep <- apply(XX, 2, function(v) sum(x$w * v^2) > 1e-10 * sum(x$w)); XX <- XX[, keep, drop = FALSE]
  fw <- lm.wfit(XX, yy, x$w); b <- fw$coefficients; e <- yy - XX %*% b; br <- solve(crossprod(XX * x$w, XX))
  meat <- Reduce(`+`, lapply(split(seq_len(nrow(XX)), x$ea), function(i) { s <- crossprod(XX[i, , drop = FALSE] * x$w[i], e[i]); s %*% t(s) }))
  G <- length(unique(x$ea)); V <- br %*% meat %*% br * G / (G - 1)
  tt <- intersect(c(g, extra), names(b))
  data.frame(term = tt, est = b[tt], se = sqrt(diag(V))[match(tt, colnames(XX))], n = nrow(x), eas = G, row.names = NULL) |>
    mutate(lo = est - 1.96 * se, hi = est + 1.96 * se, p = 2 * pnorm(-abs(est / se)))
}
lab <- function(z, model, outcome, sample = "all plots") mutate(z, model = model, outcome = outcome, sample = sample)
mz <- d |> filter(crop == "maize") |> mutate(imp_coupon = as.integer(improved == 1 & impmaize_coupon == 1),
                                            imp_nocoupon = as.integer(improved == 1 & impmaize_coupon == 0))
mz$crop <- droplevels(mz$crop)
r <- bind_rows(
  lab(fit(d, "improved", fe = "country"), "country level", "improved seed"),
  lab(fit(d, "improved"), "within village", "improved seed"),
  lab(fit(d, "improved", "coupon_any"), "within village, any coupon", "improved seed"),
  lab(fit(d, "improved", c("coupon_seed")), "within village, seed coupon", "improved seed"),
  lab(fit(d, "coupon_any"), "within village", "household received any coupon"),
  lab(fit(d, "coupon_seed"), "within village", "household received a seed coupon"),
  lab(fit(d, "coupon_woman"), "within village", "a woman in the household received a coupon"),
  lab(fit(mz, "improved", crop = FALSE), "within village", "improved seed", "maize plots"),
  lab(fit(mz, "improved", "impmaize_coupon", crop = FALSE), "within village, improved maize from coupons", "improved seed", "maize plots"),
  lab(fit(mz, "imp_coupon", crop = FALSE), "within village", "improved maize, household used coupon seed", "maize plots"),
  lab(fit(mz, "imp_nocoupon", crop = FALSE), "within village", "improved maize, household used no coupon seed", "maize plots"))
write.csv(r, "output/tables/malawi_vouchers_gaps.csv", row.names = FALSE)
print(r |> filter(term %in% c("female_mgr", "poorest40", "coupon_any", "coupon_seed", "impmaize_coupon")) |>
        transmute(outcome, sample, model, term, est = round(est, 3), lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 2), n))
# shares by group, weighted
sh <- d |> group_by(hh_id_merge) |> summarise(w = sum(w), poor = first(poorest40), any_female_plot = max(female_mgr),
                                              coupon_any = first(coupon_any), coupon_seed = first(coupon_seed), coupon_woman = first(coupon_woman),
                                              impmaize_coupon = first(impmaize_coupon), impmaize_bought = first(impmaize_bought), .groups = "drop")
tab <- bind_rows(
  d |> group_by(group = ifelse(female_mgr == 1, "female manager", "male manager")) |>
    summarise(plots = n(), coupon_any = weighted.mean(coupon_any, w), coupon_seed = weighted.mean(coupon_seed, w),
              improved = weighted.mean(improved, w), .groups = "drop"),
  d |> group_by(group = ifelse(poorest40 == 1, "poorest 40%", "other 60%")) |>
    summarise(plots = n(), coupon_any = weighted.mean(coupon_any, w), coupon_seed = weighted.mean(coupon_seed, w),
              improved = weighted.mean(improved, w), .groups = "drop"),
  mz |> group_by(group = ifelse(female_mgr == 1, "female manager, maize", "male manager, maize")) |>
    summarise(plots = n(), coupon_any = weighted.mean(coupon_any, w), coupon_seed = weighted.mean(coupon_seed, w),
              improved = weighted.mean(improved, w), .groups = "drop"))
write.csv(tab, "output/tables/malawi_vouchers_shares.csv", row.names = FALSE); print(tab)
# coupon recipients by sex
rs <- cr |> mutate(seed = seedtype) |> summarise(coupons = n(), to_women = mean(female_member == 1, na.rm = TRUE),
                                                seed_coupons = sum(seed), seed_to_women = mean(female_member[seed] == 1, na.rm = TRUE))
write.csv(rs, "output/tables/malawi_vouchers_recipients.csv", row.names = FALSE); print(rs)
