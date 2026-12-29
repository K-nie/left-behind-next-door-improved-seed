# Tanzania 2019/20 (NPS sex-disaggregated data round): improved seed by who decided what to plant on the plot.
# Run from the SOCIAL_JUSTICE folder: Rscript code/R/49_tanzania_joint.R
# Decision-makers: up to three household members named for the long rainy season (AG_SEC_3A, ag3a_08b_1-3),
# with sex from the household roster (HH_SEC_B, hh_b02). Plot types: one woman, one man, women and men jointly,
# more than one person of the same sex. Improved: any crop on the plot sown with improved seed (AG_SEC_4A, ag4a_08 = 1;
# recycled improved seed counted as not improved). Model: survey-weighted linear probability model of improved seed on
# plot type (one man as reference) with EA fixed effects and errors clustered by EA; also with district fixed effects.
suppressPackageStartupMessages({library(dplyr); library(haven)})
p <- "data/raw/tanzania/nps_sdd_2019/TZA_2019_NPD-SDD_v06_M_STATA12"
hb <- read_dta(file.path(p, "HH_SEC_B.dta"), col_select = c(sdd_hhid, sdd_indid, hh_b02)) |> zap_labels() |> transmute(sdd_hhid, id = sdd_indid, female = as.integer(hh_b02 == 2))
ha <- read_dta(file.path(p, "HH_SEC_A.dta"), col_select = c(sdd_hhid, clusterid, sdd_weights, t0_district)) |> zap_labels()
a3 <- read_dta(file.path(p, "AG_SEC_3A.dta"), col_select = c(sdd_hhid, plotnum, ag3a_08b_1, ag3a_08b_2, ag3a_08b_3)) |> zap_labels()
a4 <- read_dta(file.path(p, "AG_SEC_4A.dta"), col_select = c(sdd_hhid, plotnum, ag4a_08)) |> zap_labels() |>
  group_by(sdd_hhid, plotnum) |> summarise(improved = as.integer(any(ag4a_08 == 1, na.rm = TRUE)), seeded = any(!is.na(ag4a_08)), .groups = "drop") |> filter(seeded)
dm <- a3 |> tidyr::pivot_longer(starts_with("ag3a_08b_"), values_to = "id") |> filter(!is.na(id)) |> left_join(hb, by = c("sdd_hhid", "id")) |>
  group_by(sdd_hhid, plotnum) |> summarise(n = n(), nf = sum(female == 1, na.rm = TRUE), nm = sum(female == 0, na.rm = TRUE), .groups = "drop") |>
  mutate(type = case_when(n == 1 & nf == 1 ~ "one woman", n == 1 & nm == 1 ~ "one man", nf > 0 & nm > 0 ~ "women and men",
                          nf > 1 & nm == 0 ~ "women only, more than one", nm > 1 & nf == 0 ~ "men only, more than one", TRUE ~ NA_character_))
d <- a4 |> inner_join(dm, by = c("sdd_hhid", "plotnum")) |> left_join(ha, by = "sdd_hhid") |> filter(!is.na(type), !is.na(sdd_weights), !is.na(clusterid), !is.na(t0_district)) |>
  mutate(w = sdd_weights / sum(sdd_weights))
lv <- c("one woman", "women and men", "women only, more than one", "men only, more than one")
for (l in lv) d[[l]] <- as.integer(d$type == l)
wdemean <- function(M, f, w) { s <- rowsum(M * w, f); sw <- rowsum(w, f); M - (s / as.vector(sw))[as.character(f), , drop = FALSE] }
fit <- function(x, fe) {
  X <- as.matrix(x[, lv]); Z <- wdemean(cbind(x$improved, X), x[[fe]], x$w); yy <- Z[, 1]; XX <- Z[, -1, drop = FALSE]
  keep <- apply(XX, 2, function(v) sum(x$w * v^2) > 1e-10 * sum(x$w)); XX <- XX[, keep, drop = FALSE]
  b <- lm.wfit(XX, yy, x$w)$coefficients; e <- yy - XX %*% b; br <- solve(crossprod(XX * x$w, XX))
  meat <- Reduce(`+`, lapply(split(seq_len(nrow(XX)), x$clusterid), function(i) { s <- crossprod(XX[i, , drop = FALSE] * x$w[i], e[i]); s %*% t(s) }))
  G <- length(unique(x$clusterid)); V <- br %*% meat %*% br * G / (G - 1)
  data.frame(term = colnames(XX), est = b, se = sqrt(diag(V)), row.names = NULL) |> mutate(lo = est - 1.96 * se, hi = est + 1.96 * se, p = 2 * pnorm(-abs(est / se)), plots = nrow(x), eas = G)
}
r <- bind_rows(fit(d, "clusterid") |> mutate(model = "EA fixed effects"), fit(d, "t0_district") |> mutate(model = "district fixed effects"))
sh <- d |> group_by(type) |> summarise(plots = n(), improved = weighted.mean(improved, w), .groups = "drop")
write.csv(r, "output/tables/tanzania_2019_joint_gaps.csv", row.names = FALSE); write.csv(sh, "output/tables/tanzania_2019_joint_shares.csv", row.names = FALSE)
print(sh); print(r |> mutate(across(c(est, lo, hi), ~ round(100 * .x, 1)), p = signif(p, 2)))
