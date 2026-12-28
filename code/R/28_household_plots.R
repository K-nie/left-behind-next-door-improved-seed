# Women's and men's plots in the same household, primary waves.
# Run from the SOCIAL_JUSTICE folder after 01: Rscript code/R/28_household_plots.R
# Sample: plots in male-headed households where at least one plot has a female manager and one a male manager.
# Weighted linear probability model of improved seed on female manager, with household fixed effects, plus main crop
# and log plot area (model 1), and with household x crop fixed effects, plus log plot area (model 2: the same crop
# in the same household). Survey weights rescaled to sum to one within each country. Errors clustered by EA (CR1).
# Pooled over the six countries and by country where at least 100 such households exist.
suppressPackageStartupMessages({library(haven); library(arrow); library(dplyr)})
ind <- read_dta("data/raw/lsms_harmonised/Individual_dataset.dta", col_select = c(country, wave, hh_id_merge, relationship_head, female)) |> zap_labels()
hd <- ind |> filter(relationship_head == "Head") |> group_by(country, wave, hh_id_merge) |>
  summarise(female_head = as.integer(first(female)), .groups = "drop")
d <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(primary, !moved) |>
  left_join(hd, by = c("country", "wave", "hh_id_merge")) |>
  mutate(log_area = log(pmax(plot_area_GPS, 0.001)), hh = paste(country, hh_id_merge), ea = paste(country, ea_id_merge),
         hh_crop = paste(hh, crop)) |>
  filter(female_head == 0, !is.na(improved), !is.na(female_mgr), is.finite(log_area), !is.na(pw)) |>
  group_by(hh) |> filter(any(female_mgr == 1), any(female_mgr == 0)) |> ungroup() |>
  group_by(country) |> mutate(w = pw / sum(pw)) |> ungroup()
d$crop <- factor(d$crop)
wdemean <- function(M, f, w) { s <- rowsum(M * w, f); sw <- rowsum(w, f); M - (s / as.vector(sw))[as.character(f), , drop = FALSE] }
fe_fit <- function(x, fe, crop_dummies) {
  X <- cbind(female_mgr = x$female_mgr, log_area = x$log_area)
  if (crop_dummies) X <- cbind(X, model.matrix(~ crop, x)[, -1, drop = FALSE])
  Z <- wdemean(cbind(x$improved, X), x[[fe]], x$w); yy <- Z[, 1]; XX <- Z[, -1, drop = FALSE]
  XX <- XX[, apply(XX, 2, function(v) sum(x$w * v^2) > 1e-10 * sum(x$w)), drop = FALSE]
  if (!"female_mgr" %in% colnames(XX)) return(c(est = NA, se = NA))
  b <- lm.wfit(XX, yy, x$w)$coefficients; e <- yy - XX %*% b; br <- solve(crossprod(XX * x$w, XX))
  meat <- Reduce(`+`, lapply(split(seq_len(nrow(XX)), x$ea), function(i) { s <- crossprod(XX[i, , drop = FALSE] * x$w[i], e[i]); s %*% t(s) }))
  G <- length(unique(x$ea)); V <- br %*% meat %*% br * G / (G - 1)
  c(est = unname(b["female_mgr"]), se = sqrt(V["female_mgr", "female_mgr"]))
}
res <- list()
smp <- list(Pooled = d, `Pooled without Mali and Niger` = d[!d$country %in% c("Mali", "Niger"), ])
for (ct in sort(unique(d$country))) smp[[ct]] <- d[d$country == ct, ]
for (s in names(smp)) {
  x <- smp[[s]]
  nh <- n_distinct(x$hh); if (s != "Pooled" && nh < 100) next
  same <- x |> group_by(hh_crop) |> filter(any(female_mgr == 1), any(female_mgr == 0)) |> ungroup()
  m1 <- fe_fit(x, "hh", TRUE); m2 <- fe_fit(same, "hh_crop", FALSE); m0 <- fe_fit(x, "country", TRUE)
  res[[s]] <- bind_rows(
    data.frame(sample = s, model = "same households, country fixed effects", est = m0["est"], se = m0["se"], plots = nrow(x), households = nh, eas = n_distinct(x$ea)),
    data.frame(sample = s, model = "household fixed effects", est = m1["est"], se = m1["se"], plots = nrow(x), households = nh, eas = n_distinct(x$ea)),
    data.frame(sample = s, model = "household x crop fixed effects", est = m2["est"], se = m2["se"], plots = nrow(same), households = n_distinct(same$hh), eas = n_distinct(same$ea)))
}
out <- bind_rows(res) |> mutate(lo = est - 1.96 * se, hi = est + 1.96 * se, p = 2 * pnorm(-abs(est / se)),
  # two one-sided tests of equivalence with zero at margins of 3 and 5 percentage points
  p_equiv_3pt = pmax(pnorm((est - 0.03) / se), 1 - pnorm((est + 0.03) / se)),
  p_equiv_5pt = pmax(pnorm((est - 0.05) / se), 1 - pnorm((est + 0.05) / se)))
rownames(out) <- NULL
write.csv(out, "output/tables/household_plot_gaps.csv", row.names = FALSE)
print(out |> mutate(across(c(est, se, lo, hi, p), ~ round(.x, 4))))

# Who is in the comparison: male-headed households with plots of both kinds against other male-headed households
ind2 <- ind |> filter(relationship_head == "Head") |> distinct(country, wave, hh_id_merge, .keep_all = TRUE)
allm <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(primary, !moved) |>
  left_join(hd, by = c("country", "wave", "hh_id_merge")) |> filter(female_head == 0) |>
  group_by(country, hh_id_merge) |>
  summarise(pw = first(pw), mixed = any(female_mgr == 1, na.rm = TRUE) & any(female_mgr == 0, na.rm = TRUE),
            all_female = all(female_mgr == 1, na.rm = TRUE), plots = n(), farm_ha = sum(plot_area_GPS, na.rm = TRUE),
            hh_size = first(hh_size), poorest40 = first(poorest40), improved_any = max(improved, na.rm = TRUE),
            educ = first(hh_primary_education), .groups = "drop") |>
  mutate(type = ifelse(mixed, "both kinds of plot", ifelse(all_female, "all plots female-managed", "all plots male-managed")))
cmp <- allm |> group_by(country, type) |> summarise(households = n(), plots_per_hh = weighted.mean(plots, pw, na.rm = TRUE),
  farm_ha = weighted.mean(farm_ha, pw, na.rm = TRUE), hh_size = weighted.mean(hh_size, pw, na.rm = TRUE),
  poorest40 = weighted.mean(poorest40, pw, na.rm = TRUE), any_improved = weighted.mean(improved_any, pw, na.rm = TRUE),
  primary_education = weighted.mean(educ, pw, na.rm = TRUE), .groups = "drop")
write.csv(cmp, "output/tables/household_plot_sample_profile.csv", row.names = FALSE)
print(as.data.frame(cmp |> mutate(across(where(is.numeric), ~ round(.x, 3)))))
