# Checks asked for in the third review round. Run from the SOCIAL_JUSTICE folder after 01, 04 and 09:
# Rscript code/R/33_round3_checks.R
# (1) Do the country gaps differ? Cochran's Q and I-squared of the six primary-wave country logit gaps (02); gaps relative
#     to each country's mean use; pooled survey-weighted logit without Malawi and Tanzania.
# (2) Same-household comparison for every country (Tanzania included), pooled without Niger, and with each household
#     weighted equally. Weighted linear probability models with household fixed effects, crop and log plot area, CR1 errors
#     clustered by EA.
# (3) Gender categories with women in male-headed households split by household type, by country. Weighted linear
#     probability models with the other groups, crop and log plot area. Intervals and the test of all-female minus mixed
#     households from 999 EA bootstrap draws. Plot, household and EA counts per category.
# (4) Female-manager gap on maize plots by country and pooled without Malawi and Tanzania (survey-weighted logits as in 09).
# (5) Moved households: Malawian and Tanzanian within-village gaps with the moved rule at 2, 5 and 10 km, and with moved
#     plots kept as a village of their own (EA code plus moved flag). Weighted linear probability models, CR1 errors.
# (6) Non-adopting plots in villages with no plot under improved seed, by group and country.
# (7) Ethiopia 2018/19: EAs with DNA-fingerprinted maize against other EAs with maize plots in the harmonised wave 4.
# (8) Ethiopian DNA sample: seed saved or purchased by manager sex and poverty (survey-weighted shares).
suppressPackageStartupMessages({library(arrow); library(dplyr); library(haven); library(survey); library(marginaleffects)})
RNGkind("Mersenne-Twister", "Inversion", "Rejection"); set.seed(20261227)
options(survey.lonely.psu = "adjust")
all <- read_parquet("data/processed/plots_lsms6.parquet") |> mutate(log_area = log(pmax(plot_area_GPS, 0.001)), ea = paste(country, ea_id_merge), hh = paste(country, hh_id_merge))
pr <- all |> filter(primary) |> group_by(country) |> mutate(w = pw / sum(pw)) |> ungroup()
wdemean <- function(M, f, w) { s <- rowsum(M * w, f); sw <- rowsum(w, f); M - (s / as.vector(sw))[as.character(f), , drop = FALSE] }
lpm <- function(x, X, fe, target) {   # weighted LPM with one set of fixed effects, CR1 errors by EA
  Z <- wdemean(cbind(x$improved, X), x[[fe]], x$w); yy <- Z[, 1]; XX <- Z[, -1, drop = FALSE]
  XX <- XX[, apply(XX, 2, function(v) sum(x$w * v^2) > 1e-10 * sum(x$w)), drop = FALSE]
  if (!all(target %in% colnames(XX))) return(NULL)
  b <- lm.wfit(XX, yy, x$w)$coefficients; e <- yy - XX %*% b; br <- solve(crossprod(XX * x$w, XX))
  meat <- Reduce(`+`, lapply(split(seq_len(nrow(XX)), x$ea), function(i) { s <- crossprod(XX[i, , drop = FALSE] * x$w[i], e[i]); s %*% t(s) }))
  G <- length(unique(x$ea)); V <- br %*% meat %*% br * G / (G - 1)
  data.frame(term = target, est = unname(b[target]), se = sqrt(diag(V))[match(target, colnames(XX))], G = G)
}
# (1) heterogeneity
cw <- read.csv("output/tables/gaps_ame_by_country_wave.csv") |> filter(primary)
mu <- pr |> group_by(country) |> summarise(mean_use = weighted.mean(improved, pw, na.rm = TRUE))
het <- bind_rows(lapply(c("female_mgr", "poorest40", "youth_mgr", "remote"), function(g) {
  x <- cw |> filter(group == g); wt <- 1 / x$se^2; m <- sum(wt * x$ame) / sum(wt); Q <- sum(wt * (x$ame - m)^2)
  data.frame(group = g, countries = nrow(x), Q = Q, df = nrow(x) - 1, p = pchisq(Q, nrow(x) - 1, lower.tail = FALSE), I2 = max(0, (Q - nrow(x) + 1) / Q), iv_pooled = m) }))
rel <- cw |> left_join(mu, by = "country") |> transmute(country, group, gap = ame, mean_use, relative_gap = ame / mean_use, p_bh)
fitlogit <- function(x, vars) {
  x <- x[complete.cases(x[, c("improved", vars, "log_area", "w")]), ]
  des <- svydesign(ids = ~ea_id_merge, weights = ~w, data = x)
  m <- svyglm(reformulate(c(vars, "country", "crop", "log_area"), "improved"), design = des, family = quasibinomial())
  a <- avg_slopes(m, variables = vars, wts = x$w); data.frame(term = a$term, ame = a$estimate, lo = a$conf.low, hi = a$conf.high, p = a$p.value, plots = nrow(x))
}
g4 <- c("poorest40", "female_mgr", "youth_mgr", "remote")
nomt <- fitlogit(pr |> filter(!country %in% c("Malawi", "Tanzania")), g4) |> mutate(sample = "Pooled logit without Malawi and Tanzania")
write.csv(het, "output/tables/gap_heterogeneity.csv", row.names = FALSE); write.csv(rel, "output/tables/gaps_relative.csv", row.names = FALSE)
write.csv(nomt, "output/tables/gaps_logit_without_mw_tz.csv", row.names = FALSE)
print(het, digits = 3); print(nomt, digits = 3)
# (2) same household
ind <- read_dta("data/raw/lsms_harmonised/Individual_dataset.dta", col_select = c(country, wave, hh_id_merge, relationship_head, female, married)) |> zap_labels()
hd <- ind |> filter(relationship_head == "Head") |> group_by(country, wave, hh_id_merge) |>
  summarise(female_head = as.integer(first(female)), married_head = as.integer(first(married)), .groups = "drop")
base <- pr |> filter(!moved) |> left_join(hd, by = c("country", "wave", "hh_id_merge")) |>
  filter(!is.na(improved), !is.na(female_mgr), is.finite(log_area), !is.na(pw), !is.na(female_head))
sh <- base |> filter(female_head == 0) |> group_by(hh) |> filter(any(female_mgr == 1), any(female_mgr == 0)) |> ungroup() |> mutate(crop = factor(crop))
Xsh <- function(x) cbind(female_mgr = x$female_mgr, log_area = x$log_area, model.matrix(~ crop, x)[, -1, drop = FALSE])
smp <- list(Pooled = sh, `Pooled without Niger` = sh[sh$country != "Niger", ], `Pooled without Mali and Niger` = sh[!sh$country %in% c("Mali", "Niger"), ])
for (ct in sort(unique(sh$country))) smp[[ct]] <- sh[sh$country == ct, ]
s17 <- bind_rows(lapply(names(smp), function(s) { x <- smp[[s]]
  r1 <- lpm(x, Xsh(x), "hh", "female_mgr")
  xh <- x |> group_by(hh) |> mutate(w = 1 / n()) |> ungroup() |> mutate(w = w / sum(w))
  r2 <- lpm(xh, Xsh(xh), "hh", "female_mgr")
  bind_rows(if (!is.null(r1)) mutate(r1, model = "household fixed effects, survey weights"), if (!is.null(r2)) mutate(r2, model = "household fixed effects, each household weighted equally")) |>
    mutate(sample = s, plots = nrow(x), households = n_distinct(x$hh), eas = n_distinct(x$ea)) })) |>
  mutate(lo = est - 1.96 * se, hi = est + 1.96 * se, p_equiv_5pt = pmax(pnorm((est - 0.05) / se), 1 - pnorm((est + 0.05) / se)))
write.csv(s17, "output/tables/same_household_extended.csv", row.names = FALSE); print(s17 |> select(sample, model, est, lo, hi, households) |> mutate(across(c(est, lo, hi), ~ round(100 * .x, 1))))
# (3) gender categories split by household type
gc <- base |> filter(!is.na(poorest40), !is.na(youth_mgr), !is.na(remote)) |> group_by(hh) |>
  mutate(all_female = all(female_mgr == 1)) |> ungroup() |>
  mutate(cat = case_when(female_head == 0 & female_mgr == 0 ~ "ref",
                         female_head == 0 & female_mgr == 1 & all_female ~ "fm_mhh_allfemale",
                         female_head == 0 & female_mgr == 1 ~ "fm_mhh_mixed",
                         female_head == 1 & married_head %in% 1 ~ "fh_married",
                         female_head == 1 ~ "fh_unmarried", TRUE ~ NA_character_), crop = factor(crop)) |> filter(!is.na(cat))
cats <- c("fm_mhh_allfemale", "fm_mhh_mixed", "fh_married", "fh_unmarried")
Xgc <- function(x) cbind(sapply(cats, function(k) as.integer(x$cat == k)), poorest40 = x$poorest40, youth_mgr = x$youth_mgr, remote = x$remote,
                         log_area = x$log_area, model.matrix(~ crop, x)[, -1, drop = FALSE])
est3 <- function(x) { Z <- wdemean(cbind(x$improved, Xgc(x)), x$country, x$w); XX <- Z[, -1, drop = FALSE]
  ok <- apply(XX, 2, function(v) sum(x$w * v^2) > 1e-10 * sum(x$w)); b <- setNames(rep(NA, length(cats)), cats)
  bb <- lm.wfit(XX[, ok, drop = FALSE], Z[, 1], x$w)$coefficients; b[intersect(cats, names(bb))] <- bb[intersect(cats, names(bb))]
  c(b, diff_allfemale_minus_mixed = unname(b["fm_mhh_allfemale"] - b["fm_mhh_mixed"])) }
s29 <- list()
for (ct in sort(unique(gc$country))) {
  x <- gc[gc$country == ct, ]; e0 <- est3(x); rows <- split(seq_len(nrow(x)), x$ea)
  bs <- replicate(999, { s <- sample(names(rows), replace = TRUE); est3(x[unlist(rows[s], use.names = FALSE), ]) })
  q <- apply(bs, 1, quantile, c(.025, .975), na.rm = TRUE)
  cnt <- x |> group_by(cat) |> summarise(plots = n(), households = n_distinct(hh), eas = n_distinct(ea), .groups = "drop")
  s29[[ct]] <- data.frame(country = ct, contrast = names(e0), est = e0, lo = q[1, ], hi = q[2, ],
                          p_boot = apply(bs, 1, function(v) { v <- v[!is.na(v)]; min(1, 2 * min(mean(v <= 0), mean(v >= 0))) }), row.names = NULL) |>
    left_join(cnt, by = c(contrast = "cat"))
}
s29 <- bind_rows(s29); write.csv(s29, "output/tables/gender_split_bootstrap.csv", row.names = FALSE)
print(s29 |> mutate(across(c(est, lo, hi), ~ round(100 * .x, 1)), p_boot = round(p_boot, 3)))
# (4) maize gap by country
mz <- pr |> filter(crop == "maize")
mzr <- bind_rows(lapply(c("Pooled", "Pooled without Malawi and Tanzania", sort(unique(mz$country))), function(s) {
  x <- if (s == "Pooled") mz else if (grepl("without", s)) mz[!mz$country %in% c("Malawi", "Tanzania"), ] else mz[mz$country == s, ]
  if (sum(x$female_mgr == 1, na.rm = TRUE) < 30) return(NULL)
  x <- x[complete.cases(x[, c("improved", g4, "log_area", "w")]), ]
  des <- svydesign(ids = ~ea_id_merge, weights = ~w, data = x)
  f <- if (length(unique(x$country)) > 1) improved ~ poorest40 + female_mgr + youth_mgr + remote + country + log_area else improved ~ poorest40 + female_mgr + youth_mgr + remote + log_area
  m <- svyglm(f, design = des, family = quasibinomial()); a <- avg_slopes(m, variables = c("female_mgr", "poorest40"), wts = x$w)
  data.frame(sample = s, term = a$term, ame = a$estimate, lo = a$conf.low, hi = a$conf.high, p = a$p.value, plots = nrow(x)) }))
write.csv(mzr, "output/tables/maize_gaps_by_country.csv", row.names = FALSE); print(mzr |> mutate(across(c(ame, lo, hi), ~ round(100 * .x, 1))))
# (5) moved rule sensitivity, Malawi and Tanzania
mv <- pr |> filter(country %in% c("Malawi", "Tanzania"), !is.na(improved), !is.na(poorest40), !is.na(female_mgr), !is.na(youth_mgr), !is.na(remote), is.finite(log_area)) |> mutate(crop = factor(crop))
Xw <- function(x) cbind(poorest40 = x$poorest40, female_mgr = x$female_mgr, youth_mgr = x$youth_mgr, log_area = x$log_area, model.matrix(~ crop, x)[, -1, drop = FALSE])
s5 <- list()
for (ct in c("Malawi", "Tanzania")) for (rule in c("2 km", "5 km", "10 km", "moved plots as their own village", "no rule")) {
  x <- mv[mv$country == ct, ]
  if (rule == "moved plots as their own village") x <- x |> mutate(ea = paste(ea, moved))
  else if (rule != "no rule") x <- x[x$ea_dist_km <= as.numeric(sub(" km", "", rule)), ]
  x <- x |> mutate(w = pw / sum(pw))
  r <- lpm(x, Xw(x), "ea", c("female_mgr", "poorest40")); s5[[paste(ct, rule)]] <- mutate(r, country = ct, rule = rule, plots = nrow(x))
}
s5 <- bind_rows(s5) |> mutate(lo = est - 1.96 * se, hi = est + 1.96 * se); write.csv(s5, "output/tables/moved_rule_sensitivity.csv", row.names = FALSE)
print(s5 |> select(country, rule, term, est, lo, hi, plots) |> mutate(across(c(est, lo, hi), ~ round(100 * .x, 1))))
# (6) non-adopters in villages with no adopters
zz <- pr |> filter(!moved, !is.na(improved)) |> group_by(ea) |> mutate(no_adopter_village = all(improved == 0)) |> ungroup() |> filter(improved == 0)
z6 <- bind_rows(zz |> group_by(country) |> summarise(all = weighted.mean(no_adopter_village, pw), poorest40 = weighted.mean(no_adopter_village[poorest40 %in% 1], pw[poorest40 %in% 1]),
                female_mgr = weighted.mean(no_adopter_village[female_mgr %in% 1], pw[female_mgr %in% 1]), .groups = "drop"))
write.csv(z6, "output/tables/nonadopters_no_adopter_villages.csv", row.names = FALSE); print(as.data.frame(z6), digits = 3)
# (7) DNA EAs against other Ethiopian wave-4 maize EAs
eth <- readRDS("data/processed/dna_linked.rds")$eth; dea <- unique(as.character(eth$ea_id))
e4 <- all |> filter(country == "Ethiopia", wave == 4, crop == "maize") |> mutate(dna_ea = as.character(ea_id_merge) %in% dea | sub("^0+", "", as.character(ea_id_merge)) %in% sub("^0+", "", dea))
s7 <- e4 |> group_by(dna_ea) |> summarise(eas = n_distinct(ea_id_merge), plots = n(), improved_report = weighted.mean(improved, pw, na.rm = TRUE),
                                          poorest40 = weighted.mean(poorest40, pw, na.rm = TRUE), female_mgr = weighted.mean(female_mgr, pw, na.rm = TRUE), .groups = "drop")
reg <- e4 |> group_by(dna_ea, admin_1_name) |> summarise(plots = n(), .groups = "drop") |> group_by(dna_ea) |> mutate(share = plots / sum(plots)) |> ungroup()
write.csv(s7, "output/tables/dna_ea_comparison.csv", row.names = FALSE); write.csv(reg, "output/tables/dna_ea_regions.csv", row.names = FALSE); print(s7); print(as.data.frame(reg))
# (8) seed source by group in the Ethiopian DNA sample
s8 <- bind_rows(lapply(c("female_mgr", "poorest40"), function(g) eth |> filter(!is.na(.data[[g]])) |> group_by(level = .data[[g]]) |>
  summarise(group = g, plots = n(), saved = weighted.mean(seedlasty == 1, pw), purchased = weighted.mean(seedpurch == 1, pw), high_purity = weighted.mean(dna95, pw), .groups = "drop")))
write.csv(s8, "output/tables/eth_seed_source_by_group.csv", row.names = FALSE); print(as.data.frame(s8), digits = 3)
