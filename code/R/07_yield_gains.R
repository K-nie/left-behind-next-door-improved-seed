# Who gains from improved maize genetics: Ethiopia, DNA-fingerprinted plots with crop-cut yields.
# Run from the SOCIAL_JUSTICE folder after 04: Rscript code/R/07_yield_gains.R
# Yield in kg per hectare (crop cut, converted from kg per acre). Plots with zero yield are left out.
# Variety class from the DNA match: local or degraded (purity < 95%), improved OPV, hybrid (purity >= 95%).
# (a) Survey-weighted regression of log yield on variety class, DNA improved x poorest 40% and DNA improved x female manager,
#     with zone fixed effects; without (A) and with (B) plot inputs and size. Errors from the design (EA clusters).
#     Non-inferiority of each interaction at -0.10 log points: one-sided test with the design's residual degrees of freedom.
#     Minimum detectable interaction = 2.8 x SE (80% power, two-sided 5%).
# (b) Design-based rank tests (svyranktest) for the figure: poorest against rest within each DNA status, improved against not.
# (c) Two-fold Oaxaca-Blinder decomposition of the poor-rest log-yield gap with zone fixed effects; 1,000 EA bootstrap draws.
# (d) Checks: plots with zero or missing crop-cut yield by group; model A in levels (kg per hectare) with zero-yield
#     plots kept; model A with EA fixed effects in place of zone fixed effects (log yield, plots with yield > 0).
suppressPackageStartupMessages({library(dplyr); library(survey)})
set.seed(20261222)
e_all <- readRDS("data/processed/dna_linked.rds")$eth
e <- e_all |>
  filter(yield_kg_ha > 0, !is.na(poorest40), !is.na(female_mgr)) |>
  mutate(ly = log(yield_kg_ha), log_land = log(land_GPS * 0.4047), chem = as.integer(chemfertilizer > 0), org = as.integer(orgfertilizer > 0),
         ext = as.integer(holder_extension > 0), zone_id = factor(paste(region, zone)),
         vclass = factor(ifelse(dna95 == 0, "local", ifelse(variety_type == "Hybrid", "hybrid", "improved OPV")), levels = c("local", "improved OPV", "hybrid")))
des <- svydesign(ids = ~ea_id, weights = ~pw, data = e)
fA <- ly ~ vclass + dna95:poorest40 + dna95:female_mgr + poorest40 + female_mgr + zone_id
fB <- update(fA, . ~ . + chem + org + irrigated_field + soilq_good + log_land + ext)
fit <- function(f, lab) { m <- svyglm(f, design = des); co <- summary(m)$coefficients; co <- co[!grepl("^zone_id", rownames(co)), , drop = FALSE]
  data.frame(model = lab, term = rownames(co), est = co[, 1], se = co[, 2], p = co[, 4], df_resid = m$df.residual, zones = nlevels(e$zone_id), row.names = NULL) }
yl <- bind_rows(fit(fA, "A no input controls"), fit(fB, "B with input controls"))
ni <- yl |> mutate(term = sub("^poorest40:dna95$", "dna95:poorest40", sub("^female_mgr:dna95$", "dna95:female_mgr", term))) |> filter(term %in% c("dna95:poorest40", "dna95:female_mgr")) |>
  mutate(p_noninf_0.10 = pt((est + 0.10) / se, df_resid, lower.tail = FALSE), mde = 2.8 * se)
gain <- bind_rows(lapply(c("A", "B"), function(k) { f <- if (k == "A") ly ~ dna95 + poorest40 + female_mgr + zone_id else ly ~ dna95 + poorest40 + female_mgr + zone_id + chem + org + irrigated_field + soilq_good + log_land + ext
  co <- summary(svyglm(f, design = des))$coefficients; data.frame(model = k, term = "dna95 (no interactions)", est = co["dna95", 1], se = co["dna95", 2], p = co["dna95", 4]) }))
rk <- bind_rows(
  data.frame(test = "poorest vs rest, not improved", p = svyranktest(ly ~ poorest40, subset(des, dna95 == 0))$p.value),
  data.frame(test = "poorest vs rest, improved", p = svyranktest(ly ~ poorest40, subset(des, dna95 == 1))$p.value),
  data.frame(test = "improved vs not", p = svyranktest(ly ~ dna95, des)$p.value)) |> mutate(p_bh = p.adjust(p, "BH"))
xs <- c("vclass", "chem", "org", "irrigated_field", "soilq_good", "log_land", "ext")
ob <- function(z) {
  f <- reformulate(c(xs, "zone_id"), "ly"); b <- coef(lm(f, z, weights = pw)); b[is.na(b)] <- 0
  X <- model.matrix(f, z); w <- z$pw
  mA <- colSums(X[z$poorest40 == 1, , drop = FALSE] * w[z$poorest40 == 1]) / sum(w[z$poorest40 == 1])
  mB <- colSums(X[z$poorest40 == 0, , drop = FALSE] * w[z$poorest40 == 0]) / sum(w[z$poorest40 == 0])
  ex <- (mA - mB) * b[names(mA)]; ex[is.na(ex)] <- 0
  gap <- weighted.mean(z$ly[z$poorest40 == 1], w[z$poorest40 == 1]) - weighted.mean(z$ly[z$poorest40 == 0], w[z$poorest40 == 0])
  c(gap = gap, explained = sum(ex[-1]), unexplained = gap - sum(ex[-1]), location = sum(ex[grepl("zone_id", names(ex))]),
    variety = sum(ex[grepl("^vclass", names(ex))]), ex[c("chem", "org", "irrigated_field", "soilq_good", "log_land", "ext")])
}
o0 <- ob(e); cls <- split(seq_len(nrow(e)), e$ea_id)
bs <- replicate(1000, ob(e[unlist(cls[sample(names(cls), replace = TRUE)]), ]))
obt <- data.frame(component = names(o0), estimate = o0, lo = apply(bs, 1, quantile, .025, na.rm = TRUE), hi = apply(bs, 1, quantile, .975, na.rm = TRUE))
desc <- e |> group_by(dna95, poorest40) |> summarise(plots = n(), median_kg_ha = median(yield_kg_ha), q1 = quantile(yield_kg_ha, .25), q3 = quantile(yield_kg_ha, .75), .groups = "drop")
write.csv(yl, "output/tables/eth_yield_model.csv", row.names = FALSE)
write.csv(ni, "output/tables/eth_yield_noninferiority.csv", row.names = FALSE)
write.csv(gain, "output/tables/eth_yield_gain.csv", row.names = FALSE)
write.csv(rk, "output/tables/eth_yield_ranktests.csv", row.names = FALSE)
write.csv(obt, "output/tables/eth_yield_oaxaca.csv", row.names = FALSE)
write.csv(desc, "output/tables/eth_yield_quartiles.csv", row.names = FALSE)
# (d) checks
z <- e_all |> filter(!is.na(poorest40), !is.na(female_mgr)) |>
  mutate(zone_id = factor(paste(region, zone)), no_yield = is.na(yield_kg_ha) | yield_kg_ha <= 0,
         vclass = factor(ifelse(dna95 == 0, "local", ifelse(variety_type == "Hybrid", "hybrid", "improved OPV")), levels = c("local", "improved OPV", "hybrid")))
zc <- bind_rows(lapply(c("poorest40", "female_mgr"), function(g) z |> group_by(group = g, in_group = .data[[g]], dna95) |>
  summarise(plots = n(), zero_or_missing = sum(no_yield), .groups = "drop")))
zl <- z |> filter(!is.na(yield_kg_ha)) |> mutate(yield_kg_ha = pmax(yield_kg_ha, 0))
dl <- svydesign(ids = ~ea_id, weights = ~pw, data = zl)
ml <- summary(svyglm(yield_kg_ha ~ vclass + dna95:poorest40 + dna95:female_mgr + poorest40 + female_mgr + zone_id, design = dl))$coefficients
ml <- ml[!grepl("^zone_id", rownames(ml)), , drop = FALSE]
# EA fixed effects by weighted within-EA demeaning, EA-clustered (CR1) errors, t with G - 1 df
X <- model.matrix(~ vclass + dna95:poorest40 + dna95:female_mgr + poorest40 + female_mgr, e)[, -1]
wdm <- function(M, f, w) { s <- rowsum(M * w, f); sw <- rowsum(w, f); M - (s / as.vector(sw))[as.character(f), , drop = FALSE] }
Z <- wdm(cbind(e$ly, X), e$ea_id, e$pw); yy <- Z[, 1]; XX <- Z[, -1, drop = FALSE]
XX <- XX[, apply(XX, 2, function(v) sum(e$pw * v^2) > 1e-10 * sum(e$pw)), drop = FALSE]
b <- lm.wfit(XX, yy, e$pw)$coefficients; res <- yy - XX %*% b; br <- solve(crossprod(XX * e$pw, XX))
meat <- Reduce(`+`, lapply(split(seq_len(nrow(XX)), e$ea_id), function(i) { s <- crossprod(XX[i, , drop = FALSE] * e$pw[i], res[i]); s %*% t(s) }))
G <- length(unique(e$ea_id)); V <- br %*% meat %*% br * G / (G - 1); se <- sqrt(diag(V))
mec <- cbind(b, se, b / se, 2 * pt(-abs(b / se), G - 1)); rownames(mec) <- colnames(XX)
chk <- bind_rows(data.frame(model = "levels, zero-yield plots kept (kg/ha)", term = rownames(ml), est = ml[, 1], se = ml[, 2], p = ml[, 4], plots = nrow(zl)),
                 data.frame(model = "log yield, EA fixed effects", term = rownames(mec), est = mec[, 1], se = mec[, 2], p = mec[, 4], plots = nrow(e)))
rownames(chk) <- NULL
write.csv(zc, "output/tables/eth_yield_zero_counts.csv", row.names = FALSE)
write.csv(chk, "output/tables/eth_yield_checks.csv", row.names = FALSE)
print(zc); print(chk)

