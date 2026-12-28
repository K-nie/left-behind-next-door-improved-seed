# Intersectional multilevel analysis (MAIHDA) of improved seed, primary wave of each country.
# Run from the SOCIAL_JUSTICE folder: Rscript code/R/03_maihda.R
# Strata: manager sex x wealth group (Q1-2, Q3, Q4-5) x manager age (<35) x remoteness = 24.
# Three levels: plots within enumeration areas (EA), crossed with strata.
# Model 1: country fixed effects + random stratum and EA intercepts (unadjusted).
# Model 2: adds the four dimensions as fixed effects; the stratum variance left over measures interaction
# beyond the additive effects. Logistic, lme4. VPC = stratum variance / (stratum + EA variance + pi^2/3).
# Checks: country-specific strata (country x stratum), survey-weighted fit, without Mali, each country weighted equally.
# Stratum predictions: p_total at an EA effect of zero (the median EA) and p_observed averaged over the plots' own EAs.
# Intervals: EA cluster bootstrap, both models refitted on the same resample by the same Laplace approximation as the
# main fit, 200 draws. The bootstrap also records the stratum variances. The nAGQ = 0 fit is kept as a check.
# Plots more than 5 km from their EA's main point (moved households) are left out.
suppressPackageStartupMessages({library(arrow); library(dplyr); library(lme4); library(parallel)})
d <- read_parquet("data/processed/plots_lsms6.parquet") |>
  filter(primary, !moved) |>
  mutate(wealth3 = cut(wealth_q, c(0, 2, 3, 5), labels = c("Q1-2", "Q3", "Q4-5")),
         sex = ifelse(female_mgr == 1, "female", "male"),
         age = ifelse(youth_mgr == 1, "under35", "35plus"),
         place = ifelse(remote == 1, "remote", "nearer"),
         ea = paste(country, ea_id_merge)) |>
  filter(!is.na(wealth3), !is.na(female_mgr), !is.na(youth_mgr), !is.na(remote)) |>
  mutate(stratum = paste(sex, wealth3, age, place, sep = "|"), cstratum = paste(country, stratum))
cells <- d |> count(stratum, name = "plots")
ctl <- glmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
f1 <- improved ~ country + (1 | stratum) + (1 | ea)
f2 <- improved ~ country + sex + wealth3 + age + place + (1 | stratum) + (1 | ea)
vc <- function(m, g = "stratum") as.numeric(VarCorr(m)[[g]])
vp <- function(a, b, g = "stratum") { s1 <- vc(a, g); s2 <- vc(b, g); e1 <- vc(a, "ea"); e2 <- vc(b, "ea")
  c(VPC1 = s1 / (s1 + e1 + pi^2 / 3), VPC2 = s2 / (s2 + e2 + pi^2 / 3), PCV = (s1 - s2) / s1, EA_VPC1 = e1 / (s1 + e1 + pi^2 / 3)) }
t0 <- Sys.time()
m1 <- glmer(f1, data = d, family = binomial, control = ctl); m2 <- glmer(f2, data = d, family = binomial, control = ctl)
cat("main fits:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
summ <- data.frame(model = c("1 unadjusted", "2 additive"), stratum_var = c(vc(m1), vc(m2)), ea_var = c(vc(m1, "ea"), vc(m2, "ea")),
                   VPC = vp(m1, m2)[c("VPC1", "VPC2")], PCV = c(NA, vp(m1, m2)["PCV"]), plots = nrow(d), eas = n_distinct(d$ea))
re2 <- ranef(m2, condVar = TRUE)$stratum
re_tab <- data.frame(stratum = rownames(re2), re = re2[, 1], re_se = sqrt(attr(re2, "postVar")[1, 1, ]))
nd <- d |> distinct(stratum, sex, wealth3, age, place)
pred <- lapply(seq_len(nrow(nd)), function(i) {
  x <- d; x$stratum <- nd$stratum[i]; x$sex <- nd$sex[i]; x$wealth3 <- nd$wealth3[i]; x$age <- nd$age[i]; x$place <- nd$place[i]
  data.frame(stratum = nd$stratum[i], p_total = mean(predict(m2, x, type = "response", re.form = ~ (1 | stratum))),
             p_observed = mean(predict(m2, x, type = "response")),
             p_additive = mean(predict(m2, x, type = "response", re.form = NA))) })
strata <- nd |> left_join(bind_rows(pred), by = "stratum") |> left_join(re_tab, by = "stratum") |>
  left_join(cells, by = "stratum") |> mutate(small = plots < 30) |> arrange(p_total)
write.csv(summ, "output/tables/maihda_summary.csv", row.names = FALSE)
write.csv(strata, "output/tables/maihda_strata.csv", row.names = FALSE)
fx <- summary(m2)$coefficients
write.csv(data.frame(term = rownames(fx), fx, row.names = NULL), "output/tables/maihda_fixed_effects.csv", row.names = FALSE)
# checks
c1 <- glmer(improved ~ country + (1 | cstratum) + (1 | ea), data = d, family = binomial, control = ctl)
c2 <- glmer(improved ~ country * (sex + wealth3 + age + place) + (1 | cstratum) + (1 | ea), data = d, family = binomial, control = ctl)
d$w <- d$pw / mean(d$pw, na.rm = TRUE); dw <- filter(d, !is.na(w))
w1 <- suppressWarnings(glmer(f1, data = dw, family = binomial, weights = w, control = ctl)); w2 <- suppressWarnings(glmer(f2, data = dw, family = binomial, weights = w, control = ctl))
nm <- filter(d, country != "Mali"); n1 <- glmer(f1, data = nm, family = binomial, control = ctl); n2 <- glmer(f2, data = nm, family = binomial, control = ctl)
d$wc <- 1 / ave(rep(1, nrow(d)), d$country, FUN = sum); d$wc <- d$wc / mean(d$wc)
q1 <- suppressWarnings(glmer(f1, data = d, family = binomial, weights = wc, control = ctl)); q2 <- suppressWarnings(glmer(f2, data = d, family = binomial, weights = wc, control = ctl))
z1 <- glmer(f1, data = d, family = binomial, control = ctl, nAGQ = 0); z2 <- glmer(f2, data = d, family = binomial, control = ctl, nAGQ = 0)
chk <- rbind(data.frame(sample = "all six countries", t(vp(m1, m2))), data.frame(sample = "country-specific strata", t(vp(c1, c2, "cstratum"))),
             data.frame(sample = "survey-weighted", t(vp(w1, w2))), data.frame(sample = "without Mali", t(vp(n1, n2))),
             data.frame(sample = "each country weighted equally", t(vp(q1, q2))), data.frame(sample = "all six countries, nAGQ = 0", t(vp(z1, z2))))
write.csv(chk, "output/tables/maihda_checks.csv", row.names = FALSE); print(chk)
cat("checks done:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
# EA cluster bootstrap, same resample for both models; draws saved in batches so the run can resume
bdir <- "data/processed/maihda_boot_laplace"; dir.create(bdir, showWarnings = FALSE)
eas <- split(seq_len(nrow(d)), d$ea); ctl0 <- glmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
one <- function(i) { set.seed(1000 + i); s <- sample(names(eas), replace = TRUE)
  idx <- unlist(eas[s], use.names = FALSE); b <- d[idx, ]; b$ea <- rep(paste0("b", seq_along(s)), lengths(eas[s]))
  r <- tryCatch({ a <- glmer(f1, data = b, family = binomial, control = ctl0); bb <- glmer(f2, data = b, family = binomial, control = ctl0)
                c(vp(a, bb), stratum_var1 = vc(a), stratum_var2 = vc(bb), ea_var1 = vc(a, "ea")) },
                error = function(e) rep(NA_real_, 7)); r }
for (k in 1:10) { f <- sprintf("%s/batch_%02d.rds", bdir, k); if (file.exists(f)) next
  saveRDS(do.call(rbind, mclapply(((k - 1) * 20 + 1):(k * 20), one, mc.cores = 3)), f)
  cat("batch", k, "done", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n") }
boot_v <- do.call(rbind, lapply(list.files(bdir, full.names = TRUE), readRDS))
ci <- data.frame(stat = colnames(boot_v), lo = apply(boot_v, 2, quantile, .025, na.rm = TRUE), hi = apply(boot_v, 2, quantile, .975, na.rm = TRUE),
                 draws = colSums(!is.na(boot_v)))
write.csv(ci, "output/tables/maihda_bootstrap_ci.csv", row.names = FALSE)

