# Kenya CIMMYT-KALRO rural household panel, 2010 and 2013 (1,103 maize-growing households, both waves).
# Run from the SOCIAL_JUSTICE folder: Rscript code/R/16_kenya.R
# Outcome: household used hybrid maize seed ("hybrid use"). Groups: female farmer; poorest 40% by 2010 per-capita total income
# (baseline ranking, so later hybrid income does not move households between groups).
# Households link across waves by the 2013 id. No survey weights or cluster ids are released; models use household-clustered (CR1) errors and zone fixed effects.
suppressPackageStartupMessages({library(haven); library(dplyr); library(marginaleffects)})
k <- read_sav("data/raw/kenya/cimmyt_panel/Kenya Rural Household Panel Survey - Household and maize data 2010 & 2013 blurred.sav") |> as_factor() |>
  transmute(hh = as.character(hhid_2013), year = as.integer(year), aez = factor(aez), hybrid = as.integer(grepl("^y", tolower(as.character(hybrid)))),
            female = as.integer(tolower(as.character(gender)) == "female"), hh_size = as.numeric(hh_size), inc_pc = as.numeric(total_income) / pmax(as.numeric(hh_size), 1),
            log_maize_ha = log(pmax(as.numeric(maize_area_ha), 0.01)), HFIAS = as.numeric(HFIAS), educ = factor(educ_hoh_range),
            ext = as.integer(grepl("^y", tolower(as.character(acc_ext)))), credit = as.integer(grepl("^y", tolower(as.character(acc_cred)))), dist_mkt = as.numeric(dismarket_km)) |>
  group_by(year) |> mutate(poorest40_year = as.integer(inc_pc <= quantile(inc_pc, 0.4, na.rm = TRUE))) |> ungroup() |>
  group_by(hh) |> mutate(poor_base = poorest40_year[year == 2010][1]) |> ungroup() |> mutate(poorest40 = poor_base)
cr1 <- function(X, e, cl, w = rep(1, nrow(X)), k = ncol(X)) { cl <- as.factor(cl); G <- nlevels(cl); n <- nrow(X); p <- ncol(X); XtXi <- MASS::ginv(crossprod(X * sqrt(w)))
  u <- rowsum(X * e, cl); V <- XtXi %*% crossprod(u) %*% XtXi * G / (G - 1) * (n - 1) / (n - k); dimnames(V) <- list(colnames(X), colnames(X)); V }
# 1. access gaps: logit AMEs per year and pooled, zone fixed effects, household-clustered errors
gap <- function(x, lab) { f <- if (length(unique(x$year)) > 1) hybrid ~ female + poorest40 + log(hh_size) + log_maize_ha + aez + factor(year) else hybrid ~ female + poorest40 + log(hh_size) + log_maize_ha + aez
  m <- glm(f, binomial, data = x)
  V <- cr1(model.matrix(m), residuals(m, "response"), x$hh[as.integer(rownames(model.frame(m)))], w = fitted(m) * (1 - fitted(m)))
  s <- avg_slopes(m, variables = c("female", "poorest40"), vcov = V)
  data.frame(sample = lab, group = s$term, ame = s$estimate, lo = s$conf.low, hi = s$conf.high, p = s$p.value, n = nobs(m)) }
gaps <- bind_rows(gap(filter(k, year == 2010), "2010"), gap(filter(k, year == 2013), "2013"), gap(k, "pooled"))
gaps$p_bh <- p.adjust(gaps$p, "BH"); write.csv(gaps, "output/tables/ken_hybrid_gaps.csv", row.names = FALSE)
desc <- k |> group_by(year) |> summarise(hybrid_all = mean(hybrid), female_share = mean(female), hybrid_female = mean(hybrid[female == 1]), hybrid_male = mean(hybrid[female == 0]),
  hybrid_poor = mean(hybrid[poorest40 == 1], na.rm = TRUE), hybrid_rest = mean(hybrid[poorest40 == 0], na.rm = TRUE), n = n())
write.csv(desc, "output/tables/ken_hybrid_by_group.csv", row.names = FALSE)
zone <- k |> filter(year == 2013) |> group_by(aez) |> summarise(hybrid = mean(hybrid), n = n()) |> arrange(hybrid)
write.csv(zone, "output/tables/ken_hybrid_by_zone.csv", row.names = FALSE)
# 2. food insecurity: household fixed effects (two waves), year effect, interactions with baseline poorest 40% and female farmer
k <- k |> mutate(hyb_x_poor = hybrid * poor_base, hyb_x_female = hybrid * female) |> filter(!is.na(poor_base))
fe <- function(xs) { f <- reformulate(c(xs, "factor(year)", "factor(hh)"), "HFIAS"); m <- lm(f, k); X <- model.matrix(m)
  kk <- length(xs) + 1; V <- cr1(X, residuals(m), k$hh[as.integer(rownames(model.frame(m)))], k = kk); b <- coef(m)[xs]; se <- sqrt(diag(V)[xs])
  data.frame(term = xs, estimate = b, se = se, p = 2 * pt(-abs(b / se), nlevels(factor(k$hh)) - 1), n_hh = nlevels(factor(k$hh)),
             switchers = sum(tapply(k$hybrid, k$hh, function(v) length(unique(v)) > 1)), hfias_mean = mean(k$HFIAS), row.names = NULL) }
food <- bind_rows(fe(c("hybrid", "hh_size", "log_maize_ha")) |> mutate(model = "main"),
                  fe(c("hybrid", "hyb_x_poor", "hyb_x_female", "hh_size", "log_maize_ha")) |> mutate(model = "interactions"))
write.csv(food, "output/tables/ken_food_insecurity_fe.csv", row.names = FALSE)

