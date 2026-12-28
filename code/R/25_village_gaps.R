
# Do village traits explain the poverty and gender gaps? Primary waves, six countries, and Ethiopia 2018/19.
# Run from the SOCIAL_JUSTICE folder after 20 and 21: Rscript code/R/25_village_gaps.R
# (a) Weighted linear probability models as in 20: country effects (total gap), plus village traits
#     (geography and rainfall; village wealth is left out, as it restates household poverty), and EA fixed effects.
#     Share explained by traits = 1 - gap with traits / total gap. EA bootstrap, 200 draws.
# (b) Ethiopia 2018/19: the same with the community questionnaire block added.
# (c) Fairlie decomposition (functions from 11) with a village block added, for the gaps with intervals excluding
#     zero in the main analysis: Malawi gender and poverty, Tanzania gender. 100 orders; 100 EA bootstrap draws x 5 orders.
suppressPackageStartupMessages({library(arrow); library(dplyr); library(parallel)})
RNGkind("L'Ecuyer-CMRG"); set.seed(20261222)
tr <- read.csv("data/processed/ea_traits.csv", colClasses = c(ea_id_merge = "character"))
prep <- function(x, t) x |> mutate(log_area = log(pmax(plot_area_GPS, 0.001)), ea = paste(country, ea_id_merge)) |>
  left_join(t, by = c("country", "wave", "ea_id_merge")) |>
  group_by(country) |> mutate(elevation = ifelse(is.na(elevation), median(elevation, na.rm = TRUE), elevation), w = pw / sum(pw, na.rm = TRUE)) |> ungroup() |>
  mutate(log_town = log1p(dist_town), elev_km = elevation / 1000, aez_f = factor(paste(country, aez)), rain_m = rain_mean / 1000, crop = factor(crop))
d <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(primary, !moved) |>
  prep(tr |> select(country, wave, ea_id_merge, dist_town, elevation, aez, urban_ea = urban, rain_mean, rain_cv))
grp <- c("poorest40", "female_mgr", "youth_mgr", "remote")
vill <- c("log_town", "elev_km", "aez_f", "urban_ea", "rain_m", "rain_cv")
d <- d[complete.cases(d[, c("improved", grp, "crop", "log_area", vill, "w")]), ]
wdm <- function(M, f, w) { s <- rowsum(M * w, f); sw <- rowsum(w, f); M - (s / as.vector(sw))[as.character(f), , drop = FALSE] }
coefs <- function(x, extra, fe) {
  X <- model.matrix(reformulate(c(grp, "crop", "log_area", extra)), x)[, -1, drop = FALSE]
  Z <- wdm(cbind(x$improved, X), x[[fe]], x$w); XX <- Z[, -1, drop = FALSE]
  keep <- apply(XX, 2, function(v) sum(x$w * v^2) > 1e-10); b <- lm.wfit(XX[, keep, drop = FALSE], Z[, 1], x$w)$coefficients
  out <- setNames(rep(NA_real_, length(grp)), grp); nm <- intersect(grp, names(b)); out[nm] <- b[nm]; out }
three <- function(x, extra = vill) c(total = coefs(x, character(0), "country"), traits = coefs(x, extra, "country"), within = coefs(x, character(0), "ea"))
boot <- function(x, f, B = 200) { rows <- split(seq_len(nrow(x)), x$ea); ct <- tapply(x$country, x$ea, `[`, 1)[names(rows)]; byc <- split(names(rows), ct)
  do.call(rbind, mclapply(seq_len(B), function(i) { set.seed(7000 + i); s <- unlist(lapply(byc, function(e) sample(e, length(e), TRUE)), use.names = FALSE)
    b <- x[unlist(rows[s], use.names = FALSE), ]; b$ea <- rep(seq_along(s), lengths(rows[s])); f(b) }, mc.cores = 2)) }
tab <- function(est, bs, lab, extra_lab = "traits") {
  bind_rows(lapply(grp, function(g) {
    tt <- paste0("total.", g); tw <- paste0(extra_lab, ".", g); wi <- paste0("within.", g)
    sh <- function(a, b) 1 - a / b
    data.frame(sample = lab, group = g, total = est[tt], with_traits = est[tw], within_ea = est[wi],
      share_traits = sh(est[tw], est[tt]), share_traits_lo = quantile(sh(bs[, tw], bs[, tt]), .025, na.rm = TRUE), share_traits_hi = quantile(sh(bs[, tw], bs[, tt]), .975, na.rm = TRUE),
      share_between = sh(est[wi], est[tt]), share_between_lo = quantile(sh(bs[, wi], bs[, tt]), .025, na.rm = TRUE), share_between_hi = quantile(sh(bs[, wi], bs[, tt]), .975, na.rm = TRUE), row.names = NULL) })) }
if (!file.exists("output/tables/village_gap_explained.csv")) { res <- list()
for (s in c("Pooled", sort(unique(d$country)))) { x <- if (s == "Pooled") d else d[d$country == s, ]
  x$aez_f <- droplevels(x$aez_f); res[[s]] <- tab(three(x), boot(x, three), s); cat(s, "\n") }
out <- bind_rows(res); write.csv(out, "output/tables/village_gap_explained.csv", row.names = FALSE)
print(out |> mutate(across(where(is.numeric), ~ round(.x, 3)))) }
# Ethiopia 2018/19 with community data
et <- read.csv("data/processed/ea_traits_eth_w4.csv", colClasses = c(ea_id_merge = "character"))
pe <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(country == "Ethiopia", wave == 4) |>
  prep(et |> select(-plots, -lat, -lon, urban_ea = urban)) |>
  mutate(log_tar = log1p(dist_tar_road), log_wmkt = log1p(dist_weekly_market), log_bank = log1p(dist_bank), log_ext = log1p(dist_extension))
com <- c("road_paved", "log_tar", "log_wmkt", "log_bank", "cooperative", "log_ext", "seed_source_public", "seed_source_private", "seed_dealers_more", "seed_dealers_fewer")
ve <- c("log_town", "elev_km", "aez_f", "rain_m", "rain_cv")
pe <- pe[complete.cases(pe[, c("improved", grp, "crop", "log_area", ve, com, "w")]), ]; pe$aez_f <- droplevels(pe$aez_f)
fe3 <- function(x) c(total = coefs(x, character(0), "country"), geo = coefs(x, ve, "country"), traits = coefs(x, c(ve, com), "country"), within = coefs(x, character(0), "ea"))
ee <- fe3(pe); eb <- boot(pe, fe3)
eth <- tab(ee, eb, "Ethiopia 2018/19, geography + community") |> mutate(plots = nrow(pe), eas = length(unique(pe$ea)))
eth_geo <- tab(ee, eb, "Ethiopia 2018/19, geography only", "geo")
write.csv(bind_rows(eth_geo, eth), "output/tables/village_gap_explained_eth.csv", row.names = FALSE)
print(bind_rows(eth_geo, eth) |> mutate(across(where(is.numeric), ~ round(.x, 3))))
# Fairlie with a village block
src <- readLines("code/R/11_fairlie.R"); cut <- grep("^run_all_fairlie <- function", src) - 1
eval(parse(text = src[grep("^groups0 <- list", src):cut]))
d2 <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(primary, !moved) |>
  mutate(wealth_f = factor(wealth_q), log_area = log(pmax(plot_area_GPS, 0.001)), across(c(inorganic_fertilizer, irrigated, plot_owned, plot_certificate), as.numeric)) |>
  left_join(tr |> select(country, wave, ea_id_merge, dist_town, elevation, aez, rain_mean, rain_cv), by = c("country", "wave", "ea_id_merge")) |>
  group_by(country) |> mutate(elevation = ifelse(is.na(elevation), median(elevation, na.rm = TRUE), elevation)) |> ungroup() |>
  mutate(log_town = log1p(dist_town), elev_km = elevation / 1000, aez_f = factor(aez), rain_m = rain_mean / 1000)
groups0$village <- c("log_town", "elev_km", "aez_f", "rain_m", "rain_cv")
fo <- list()
for (job in list(c("Malawi", "female_mgr"), c("Malawi", "poorest40"), c("Tanzania", "female_mgr"))) {
  s <- setup(filter(d2, country == job[1]), job[2]); x <- s$x
  f0 <- function(z, o) { r <- fairlie(z, job[2], s$gr, s$v, o); nm <- c("gap", "explained", names(s$gr)); r2 <- setNames(rep(NA, length(nm)), nm)
    z0 <- r[intersect(names(r), nm)]; r2[names(z0)] <- z0; r2 }
  e0 <- f0(x, 100); ids <- split(seq_len(nrow(x)), x$ea_id_merge)
  bs <- do.call(rbind, mclapply(1:100, function(i) { set.seed(9000 + i); z <- x[unlist(ids[sample(names(ids), replace = TRUE)], use.names = FALSE), ]
    for (cv in s$v) if (is.factor(z[[cv]])) z[[cv]] <- droplevels(z[[cv]]); tryCatch(f0(z, 5), error = function(e) rep(NA, length(e0))) }, mc.cores = 2))
  fo[[paste(job, collapse = " ")]] <- data.frame(country = job[1], group = job[2], component = names(e0), est = e0,
    lo = apply(bs, 2, quantile, .025, na.rm = TRUE), hi = apply(bs, 2, quantile, .975, na.rm = TRUE), share = e0 / e0["gap"], row.names = NULL)
  cat("fairlie", job, "\n")
}
fo <- bind_rows(fo); write.csv(fo, "output/tables/fairlie_village.csv", row.names = FALSE); print(fo |> mutate(across(where(is.numeric), ~ round(.x, 3))))

