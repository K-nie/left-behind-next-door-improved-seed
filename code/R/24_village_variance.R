
# What explains village (EA) differences in improved seed use? Primary waves, six countries.
# Run from the SOCIAL_JUSTICE folder after 03 and 21: Rscript code/R/24_village_variance.R
# Base: the additive MAIHDA model (country effects, sex, wealth group, age, remoteness; random stratum and EA intercepts).
# Village blocks added as EA-level fixed effects: geography (log distance to a town of 20,000+, elevation,
# agro-ecological zone, urban), rainfall (CHIRPS 2009-2024 annual mean and coefficient of variation),
# village wealth (weighted share of plots on the poorest 40%), crop mix (shares of the EA's plots by main crop group).
# PCV_EA = drop in EA variance from the base model. Shapley split of the variance of the base model's EA intercepts over
# the four blocks (linear, EA level). Plots more than 5 km from their EA's main point (moved households) are left out.
# Ethiopia 2018/19 (wave 4): the same with the community questionnaire block (roads, weekly market, bank,
# cooperative, extension agent, main seed supplier, change in seed dealers), plots with main crop and log area.
# Intervals: 500 EA bootstrap draws of the Shapley split; PCV values are point estimates.
suppressPackageStartupMessages({library(arrow); library(dplyr); library(lme4); library(parallel)})
RNGkind("L'Ecuyer-CMRG"); set.seed(20261222)
tr <- read.csv("data/processed/ea_traits.csv", colClasses = c(ea_id_merge = "character"))
d <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(primary, !moved) |>
  mutate(wealth3 = cut(wealth_q, c(0, 2, 3, 5), labels = c("Q1-2", "Q3", "Q4-5")), sex = ifelse(female_mgr == 1, "female", "male"),
         age = ifelse(youth_mgr == 1, "under35", "35plus"), place = ifelse(remote == 1, "remote", "nearer"), ea = paste(country, ea_id_merge)) |>
  filter(!is.na(wealth3), !is.na(female_mgr), !is.na(youth_mgr), !is.na(remote)) |>
  mutate(stratum = paste(sex, wealth3, age, place, sep = "|")) |>
  left_join(tr |> select(country, wave, ea_id_merge, dist_town, elevation, aez, urban_ea = urban, rain_mean, rain_cv, ea_poor_share),
            by = c("country", "wave", "ea_id_merge")) |>
  group_by(country) |> mutate(elevation = ifelse(is.na(elevation), median(elevation, na.rm = TRUE), elevation)) |> ungroup() |>
  mutate(log_town = log1p(dist_town), elev_km = elevation / 1000, aez_f = factor(paste(country, aez)), rain_m = rain_mean / 1000) |>
  filter(!is.na(log_town), !is.na(rain_m), !is.na(rain_cv)) |>
  group_by(ea) |> mutate(sh_maize = mean(crop == "maize"), sh_roots = mean(crop == "roots_tubers"), sh_cereal = mean(crop == "other_cereal"),
                         sh_legume = mean(crop == "legume")) |> ungroup()
blocks <- list(geography = c("log_town", "elev_km", "aez_f", "urban_ea"), rainfall = c("rain_m", "rain_cv"), wealth = "ea_poor_share",
               crops = c("sh_maize", "sh_roots", "sh_cereal", "sh_legume"))
base <- "improved ~ country + sex + wealth3 + age + place"
ctl <- glmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
fitm <- function(x, add, nAGQ = 1) glmer(as.formula(paste(base, if (length(add)) paste("+", paste(add, collapse = " + ")) else "", "+ (1 | stratum) + (1 | ea)")),
                                         data = x, family = binomial, control = ctl, nAGQ = nAGQ)
vea <- function(m) as.numeric(VarCorr(m)$ea)
specs <- list(base = character(0), geography = blocks$geography, rainfall = blocks$rainfall, wealth = blocks$wealth,
              crops = blocks$crops, geo_rain = c(blocks$geography, blocks$rainfall), all = unlist(blocks))
runall <- function(x, nAGQ = 1) { v <- sapply(specs, function(a) vea(fitm(x, a, nAGQ))); c(v, pcv = 1 - v[-1] / v[1]) }
t0 <- Sys.time(); est <- runall(d); cat("main", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n"); print(round(est, 4))
# Shapley split over blocks of the base model EA intercepts
m0 <- fitm(d, character(0)); u <- ranef(m0)$ea; eaX <- d |> distinct(ea, .keep_all = TRUE)
eaX$u <- u[match(eaX$ea, rownames(u)), 1]
r2 <- function(bl) if (!length(bl)) 0 else summary(lm(reformulate(unlist(blocks[bl]), "u"), eaX))$r.squared
B <- names(blocks); nB <- length(B)
subsets <- unlist(lapply(0:(nB - 1), function(k) combn(B, k, simplify = FALSE)), recursive = FALSE)
shapley <- function(f) sapply(B, function(b) sum(sapply(Filter(function(S) !b %in% S, subsets), function(S)
  factorial(length(S)) * factorial(nB - length(S) - 1) / factorial(nB) * (f(c(S, b)) - f(S)))))
sh <- shapley(r2)
shap <- data.frame(block = B, shapley_R2 = sh, total_R2 = r2(B))
write.csv(shap, "output/tables/village_shapley.csv", row.names = FALSE); print(shap)
# EA-level associations (odds ratios) in the full model
mf <- fitm(d, unlist(blocks)); fx <- summary(mf)$coefficients; fx <- fx[!grepl("^country|^aez_f|^\\(Inter", rownames(fx)), ]
write.csv(data.frame(term = rownames(fx), fx, row.names = NULL), "output/tables/village_fixed_effects.csv", row.names = FALSE)
# Bootstrap: 500 EA resamples of the Shapley split of EA intercepts (the GLMM refits are too slow to resample)
shb <- t(replicate(500, { k <- sample(nrow(eaX), replace = TRUE); z <- eaX[k, ]
  r2b <- function(bl) if (!length(bl)) 0 else summary(lm(reformulate(unlist(blocks[bl]), "u"), z))$r.squared
  c(shapley(r2b), total = r2b(B)) }))
shap$lo <- apply(shb, 2, quantile, .025)[B]; shap$hi <- apply(shb, 2, quantile, .975)[B]
shap <- rbind(shap, data.frame(block = "total", shapley_R2 = r2(B), total_R2 = r2(B), lo = quantile(shb[, "total"], .025), hi = quantile(shb[, "total"], .975)))
write.csv(shap, "output/tables/village_shapley.csv", row.names = FALSE); print(shap)
out <- data.frame(stat = names(est), est = est, plots = nrow(d), eas = length(unique(d$ea)), row.names = NULL)
write.csv(out, "output/tables/village_variance.csv", row.names = FALSE); print(out)
