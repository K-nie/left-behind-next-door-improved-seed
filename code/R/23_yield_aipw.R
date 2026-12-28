
# Doubly robust yield gain from DNA-improved maize in Ethiopia, with sensitivity to hidden confounding.
# Run from the SOCIAL_JUSTICE folder after 04: Rscript code/R/23_yield_aipw.R
# Treatment: DNA-improved (purity >= 95%). Outcome: log crop-cut yield (kg/ha), plots with yield > 0.
# Covariates: poorest 40%, female manager, chemical and organic fertiliser, irrigation, good soil, log plot area,
# extension contact, region. Propensity: survey-weighted logit. Outcome model: weighted linear regression with treatment interactions and region effects.
# AIPW estimates of the average gain (ATE) and the gain on treated plots (ATT), overall and by poorest 40%,
# with plots outside propensity 0.05-0.95 trimmed. Inference: 1,000 EA-cluster bootstrap draws.
# Sensitivity: Cinelli and Hazlett (2020) robustness values for the dna95 coefficient in the zone fixed-effects
# regression (OLS coefficient, not the AIPW estimate), using the EA-clustered t, with partial R2 of observed covariates for comparison.
suppressPackageStartupMessages({library(dplyr)})
set.seed(20261222)
e <- readRDS("data/processed/dna_linked.rds")$eth |>
  filter(yield_kg_ha > 0, !is.na(poorest40), !is.na(female_mgr)) |>
  mutate(ly = log(yield_kg_ha), log_land = log(land_GPS * 0.4047), chem = as.integer(chemfertilizer > 0), org = as.integer(orgfertilizer > 0),
         ext = as.integer(holder_extension > 0), zone_id = factor(paste(region, zone)), region_f = factor(region))
xs <- c("poorest40", "female_mgr", "chem", "org", "irrigated_field", "soilq_good", "log_land", "ext", "region_f")
e <- e[complete.cases(e[, c("ly", "dna95", xs, "pw")]), ]
aipw <- function(z) {
  w <- z$pw / mean(z$pw)
  z$region_f <- droplevels(z$region_f); ps <- suppressWarnings(glm(reformulate(xs, "dna95"), z, family = quasibinomial(), weights = w))
  p <- predict(ps, type = "response"); k <- p > 0.05 & p < 0.95; z <- z[k, ]; p <- p[k]; w <- w[k]
  xn <- setdiff(xs, "region_f")
  mo <- lm(as.formula(paste("ly ~ dna95 * (", paste(xn, collapse = " + "), ") + region_f")), z, weights = w)
  z1 <- z; z1$dna95 <- 1; z0 <- z; z0$dna95 <- 0
  mu1 <- predict(mo, z1); mu0 <- predict(mo, z0); D <- z$dna95; Yv <- z$ly
  phi1 <- mu1 + D * (Yv - mu1) / p; phi0 <- mu0 + (1 - D) * (Yv - mu0) / (1 - p)
  att_i <- function(s) { ww <- w[s]; Ds <- D[s]; ps_ <- p[s]
    sum(ww * (Ds * (Yv[s] - mu0[s]) - (1 - Ds) * ps_ / (1 - ps_) * (Yv[s] - mu0[s]))) / sum(ww * Ds) }
  ate <- function(s) sum(w[s] * (phi1[s] - phi0[s])) / sum(w[s])
  pr <- z$poorest40 == 1
  c(ATE = ate(TRUE), ATT = att_i(TRUE), ATE_poor = ate(pr), ATE_rest = ate(!pr), ATE_diff = ate(pr) - ate(!pr),
    ATT_poor = att_i(pr), ATT_rest = att_i(!pr), kept = nrow(z), dropped = sum(!k))
}
o <- aipw(e); cl <- split(seq_len(nrow(e)), e$ea_id)
bs <- replicate(1000, aipw(e[unlist(cl[sample(names(cl), replace = TRUE)], use.names = FALSE), ]))
res <- data.frame(estimand = names(o), est = o, lo = apply(bs, 1, quantile, .025, na.rm = TRUE), hi = apply(bs, 1, quantile, .975, na.rm = TRUE), row.names = NULL)
res$pct <- ifelse(res$estimand %in% c("kept", "dropped"), NA, 100 * (exp(res$est) - 1))
write.csv(res, "output/tables/eth_yield_aipw.csv", row.names = FALSE); print(res)
# Robustness values (Cinelli and Hazlett 2020)
f <- lm(ly ~ dna95 + poorest40 + female_mgr + chem + org + irrigated_field + soilq_good + log_land + ext + zone_id, e, weights = pw / mean(pw))
co <- summary(f)$coefficients; dfr <- f$df.residual; tD <- co["dna95", 3] 
X <- model.matrix(f); w <- weights(f); e_ <- residuals(f); br <- solve(crossprod(X * w, X)); cl_ <- e$ea_id[as.integer(rownames(X))]
meat <- Reduce(`+`, lapply(split(seq_len(nrow(X)), cl_), function(i) { s <- crossprod(X[i, , drop = FALSE] * w[i], e_[i]); s %*% t(s) })); G <- length(unique(cl_))
Vc <- br %*% meat %*% br * G / (G - 1); tD <- co["dna95", 1] / sqrt(Vc["dna95", "dna95"])   # EA-clustered t (CR1)
fD <- tD / sqrt(dfr); rv <- function(fq) { fq <- max(fq, 0); 0.5 * (sqrt(fq^4 + 4 * fq^2) - fq^2) }
fstar <- qt(0.975, dfr - 1) / sqrt(dfr - 1)
pr2_y <- function(v) { t <- co[v, 3]; t^2 / (t^2 + dfr) }
dfit <- lm(dna95 ~ poorest40 + female_mgr + chem + org + irrigated_field + soilq_good + log_land + ext + zone_id, e, weights = pw / mean(pw))
cd <- summary(dfit)$coefficients; pr2_d <- function(v) { t <- cd[v, 3]; t^2 / (t^2 + dfit$df.residual) }
bench <- sapply(c("chem", "org", "irrigated_field", "soilq_good", "log_land", "ext", "poorest40", "female_mgr"), function(v) c(R2_y = pr2_y(v), R2_d = pr2_d(v)))
sens <- data.frame(estimate = co["dna95", 1], t_clustered = tD, clusters = G, df = dfr, partial_R2_D = tD^2 / (tD^2 + dfr),
                   RV_q1 = rv(fD), RV_q1_a05 = rv(abs(fD) - fstar))
write.csv(sens, "output/tables/eth_yield_sensitivity.csv", row.names = FALSE)
write.csv(data.frame(covariate = colnames(bench), t(bench)), "output/tables/eth_yield_sensitivity_benchmarks.csv", row.names = FALSE)
print(sens); print(round(t(bench), 4))

