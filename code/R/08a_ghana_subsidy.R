# Who received the Ghana fertiliser subsidy (GSPS Wave 1, 2009/10).
# Run from the SOCIAL_JUSTICE folder: Rscript code/R/08a_ghana_subsidy.R
# Unit: farm household (every household screened in section 4A-VI; non-users count as not receiving). Received = any plot whose chemical 1 came
# "all" or "some" from the government subsidy programme. Wealth: per-capita value of durable goods
# and livestock, weighted quintiles. Design: household weights (hhweight3), EA clusters, region strata.
# Tests: Rao-Scott chi-square for each group table; Wald F for each term of a weighted logit, for all farm households,
# for chemical fertiliser users, and for users with log farm area (section 4A-II, hectares) added. Cell counts by group.
# Descriptive incidence in 2009/10; the programme has changed since.
suppressPackageStartupMessages({library(haven); library(dplyr); library(survey)})
options(survey.lonely.psu = "adjust")
w <- function(f) read_dta(file.path("data/raw/ghana/gsps/Data/Wave 1", f))
key <- w("key_hhld_info.dta") |> zap_labels() |> transmute(FPrimary, region = regioncode, ea = paste(regioncode, districtcode, eacode), pw = hhweight3, urban = urbrur == 1)
ros <- w("s1d.dta") |> zap_labels()
head <- ros |> filter(s1d_2 == 1) |> distinct(FPrimary, .keep_all = TRUE) |> transmute(FPrimary, female_head = as.integer(s1d_1 == 2))
size <- ros |> count(FPrimary, name = "hh_size")
dur <- w("s3aiii.dta") |> zap_labels() |> group_by(FPrimary = hhno) |> summarise(dur = sum(coalesce(s3aiii_c1, 0) + coalesce(s3aiii_c2, 0) / 100))
land <- w("s4aii.dta") |> zap_labels() |> group_by(FPrimary = hhno) |> summarise(farm_ha = sum(area_ha, na.rm = TRUE))
liv <- w("s3ai.dta") |> zap_labels() |> group_by(FPrimary) |> summarise(liv = sum(coalesce(s3ai_3i, 0) + coalesce(s3ai_3ii, 0) / 100))
plots <- w("s4avi1.dta") |> as_factor() |> mutate(FPrimary = read_dta(file.path("data/raw/ghana/gsps/Data/Wave 1", "s4avi1.dta"))$FPrimary)
farm <- w("s4avi10.dta") |> zap_labels() |> distinct(FPrimary)
sub <- farm |> left_join(plots |> group_by(FPrimary) |> summarise(used_chemical = as.integer(any(s4avi_a162 == "Yes")),
            received = as.integer(any(s4avi_a166 %in% c("Yes, all", "Yes, some"))), .groups = "drop"), by = "FPrimary") |> mutate(across(c(used_chemical, received), ~coalesce(.x, 0L)))
wq <- function(x, wt, k = 5) { o <- order(x); cw <- cumsum(wt[o]) / sum(wt); g <- integer(length(x)); g[o] <- pmin(k, floor(cw * k - 1e-9) + 1L); g }
h <- sub |> left_join(key, by = "FPrimary") |> left_join(head, by = "FPrimary") |> left_join(size, by = "FPrimary") |>
  left_join(dur, by = "FPrimary") |> left_join(liv, by = "FPrimary") |> left_join(land, by = "FPrimary") |>
  mutate(wealth_pc = (coalesce(dur, 0) + coalesce(liv, 0)) / hh_size, north = as.integer(region %in% 8:10)) |>
  filter(!is.na(pw), !is.na(female_head), !is.na(wealth_pc)) |>
  mutate(quint = wq(wealth_pc, pw), poorest40 = as.integer(quint <= 2), log_land = log1p(coalesce(farm_ha, 0)))
o <- order(h$wealth_pc); ww <- h$pw[o] / sum(h$pw); h$R <- NA_real_; h$R[o] <- cumsum(ww) - ww / 2
des <- svydesign(ids = ~ea, strata = ~region, weights = ~pw, data = h, nest = TRUE)
shares <- bind_rows(lapply(c("quint", "poorest40", "female_head", "north"), function(g) {
  s <- svyby(~received + used_chemical, as.formula(paste0("~", g)), des, svymean)
  rs <- svychisq(as.formula(paste0("~received + ", g)), des, statistic = "F")
  data.frame(group = g, level = as.vector(s[[g]]), received = as.vector(s$received), se = as.vector(s$se.received), used_chemical = as.vector(s$used_chemical),
             rao_scott_F = unname(rs$statistic), rao_scott_p = rs$p.value) }))
vR <- svyvar(~R, des)[1]
ci <- svyglm(received ~ R, design = des); ci_c <- svyglm(received ~ R, design = subset(des, used_chemical == 1))
erre <- data.frame(sample = c("all farm households", "chemical users"),
  E = 8 * vR * c(coef(ci)["R"], coef(ci_c)["R"]), se = 8 * vR * c(SE(ci)["R"], SE(ci_c)["R"]))
m_all <- svyglm(received ~ poorest40 + female_head + north + urban, design = des, family = quasibinomial())
m_use <- svyglm(received ~ poorest40 + female_head + north + urban, design = subset(des, used_chemical == 1), family = quasibinomial())
m_land <- svyglm(received ~ poorest40 + female_head + north + urban + log_land, design = subset(des, used_chemical == 1), family = quasibinomial())
wald <- bind_rows(lapply(list(all = m_all, users = m_use, `users, with farm area` = m_land), function(m) bind_rows(lapply(c("poorest40", "female_head", "north", "urban"), function(t) {
  r <- regTermTest(m, as.formula(paste0("~", t))); data.frame(term = t, coef = unname(coef(m)[grep(paste0("^", t), names(coef(m)))][1]), se = unname(SE(m)[grep(paste0("^", t), names(coef(m)))][1]), F = r$Ftest[1], p = r$p[1]) }))), .id = "sample")
cells <- bind_rows(lapply(c("poorest40", "female_head"), function(g) h |> group_by(group = g, level = .data[[g]]) |>
  summarise(households = n(), users = sum(used_chemical), received = sum(received), .groups = "drop")))
write.csv(cells, "output/tables/gha_subsidy_cells.csv", row.names = FALSE)
write.csv(shares, "output/tables/gha_subsidy_shares.csv", row.names = FALSE)
write.csv(erre, "output/tables/gha_subsidy_erreygers.csv", row.names = FALSE)
write.csv(wald, "output/tables/gha_subsidy_wald.csv", row.names = FALSE)
saveRDS(h, "data/processed/gha_w1_subsidy_households.rds")

