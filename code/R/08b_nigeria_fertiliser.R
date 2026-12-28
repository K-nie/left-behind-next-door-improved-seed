# Who got fertiliser through government channels in Nigeria (GHS-Panel Wave 2, 2012/13 post-planting).
# Run from the SOCIAL_JUSTICE folder: Rscript code/R/08b_nigeria_fertiliser.R
# Unit: farm household (any plot in section 11D). Government channel = any plot whose free fertiliser
# or main purchased fertiliser came from a network contact coded Government, Parliament member,
# Government-financed lender or Parastatal. Political leader is reported as its own channel.
# Wealth: per-capita consumption (mean of the two visits), weighted quintiles.
# Design: wt_wave2 weights, EA clusters, zone strata. Tests as in 08a, with log farm area (GPS, section 11A1) added
# in a further model for fertiliser users. Cell counts by group. Descriptive incidence in 2012/13.
suppressPackageStartupMessages({library(haven); library(dplyr); library(survey)})
options(survey.lonely.psu = "adjust")
w <- function(p) read_dta(file.path("data/raw/nigeria/ghsp_w2", p)) |> as_factor() |> mutate(hhid = as.numeric(as.character(hhid)))
net <- w("Post Planting Wave 2/Agriculture/sect12_plantingw2.dta") |> transmute(hhid, code = as.character(network_cd), type = as.character(s12q2))
gov_types <- c("GOVERNMENT", "PARLIAMENT MEMBER", "GOVERNMENT- FINANCED LENDER", "PARASTATAL ORGANISATION")
fz <- w("Post Planting Wave 2/Agriculture/sect11d_plantingw2.dta") |>
  mutate(across(c(s11dq9a, s11dq9b, s11dq14), as.character))
src <- function(col) fz |> select(hhid, code = all_of(col)) |> filter(!is.na(code), code != "") |> left_join(net, by = c("hhid", "code"))
chan <- bind_rows(src("s11dq9a"), src("s11dq9b"), src("s11dq14")) |> group_by(hhid) |>
  summarise(govt = as.integer(any(type %in% gov_types)), political = as.integer(any(type == "POLITICAL LEADER")), .groups = "drop")
farm <- fz |> group_by(hhid, zone) |> summarise(used_fert = as.integer(any(s11dq1 == "Yes")), .groups = "drop") |>
  left_join(chan, by = "hhid") |> mutate(across(c(govt, political, used_fert), ~coalesce(.x, 0L)))
land <- w("Post Planting Wave 2/Agriculture/sect11a1_plantingw2.dta") |> group_by(hhid) |>
  summarise(farm_ha = sum(as.numeric(as.character(s11aq4c)), na.rm = TRUE) / 1e4, .groups = "drop")
ros <- w("Post Planting Wave 2/Household/sect1_plantingw2.dta")
hd <- ros |> filter(grepl("HEAD", s1q3)) |> distinct(hhid, .keep_all = TRUE) |>
  transmute(hhid, female_head = as.integer(s1q2 == "FEMALE"), youth_head = as.integer(as.numeric(as.character(s1q6)) < 35))
cons <- bind_rows(w("cons_agg_wave2_visit1.dta"), w("cons_agg_wave2_visit2.dta")) |>
  group_by(hhid) |> summarise(pc = mean(as.numeric(totcons) / as.numeric(hhsize), na.rm = TRUE))
wt <- w("Post Planting Wave 2/Household/secta_plantingw2.dta") |> transmute(hhid, ea = paste(state, lga, ea), pw = as.numeric(wt_wave2))
wq <- function(x, wt, k = 5) { o <- order(x); cw <- cumsum(wt[o]) / sum(wt); g <- integer(length(x)); g[o] <- pmin(k, floor(cw * k - 1e-9) + 1L); g }
h <- farm |> left_join(hd, by = "hhid") |> left_join(cons, by = "hhid") |> left_join(wt, by = "hhid") |> left_join(land, by = "hhid") |>
  filter(!is.na(pw), !is.na(pc), is.finite(pc), !is.na(female_head)) |>
  mutate(quint = wq(pc, pw), poorest40 = as.integer(quint <= 2), north = as.integer(grepl("NORTH", zone)), log_land = log1p(coalesce(farm_ha, 0)))
o <- order(h$pc); ww <- h$pw[o] / sum(h$pw); h$R <- NA_real_; h$R[o] <- cumsum(ww) - ww / 2
des <- svydesign(ids = ~ea, strata = ~zone, weights = ~pw, data = h, nest = TRUE)
shares <- bind_rows(lapply(c("quint", "poorest40", "female_head", "youth_head", "north"), function(g) {
  s <- svyby(~govt + political + used_fert, as.formula(paste0("~", g)), des, svymean)
  rs <- svychisq(as.formula(paste0("~govt + ", g)), des, statistic = "F")
  data.frame(group = g, level = as.vector(s[[g]]), govt = as.vector(s$govt), se = as.vector(s$se.govt),
             political = as.vector(s$political), used_fert = as.vector(s$used_fert),
             rao_scott_F = unname(rs$statistic), rao_scott_p = rs$p.value, row.names = NULL) }))
vR <- svyvar(~R, des)[1]
e1 <- svyglm(govt ~ R, design = des); e2 <- svyglm(govt ~ R, design = subset(des, used_fert == 1)); e3 <- svyglm(used_fert ~ R, design = des)
erre <- data.frame(outcome = c("govt channel, all farms", "govt channel, fertiliser users", "fertiliser use"),
  E = 8 * vR * c(coef(e1)["R"], coef(e2)["R"], coef(e3)["R"]), se = 8 * vR * c(SE(e1)["R"], SE(e2)["R"], SE(e3)["R"]))
m_use <- svyglm(govt ~ poorest40 + female_head + youth_head + north, design = subset(des, used_fert == 1), family = quasibinomial())
m_land <- svyglm(govt ~ poorest40 + female_head + youth_head + north + log_land, design = subset(des, used_fert == 1), family = quasibinomial())
wald <- bind_rows(lapply(list(`fertiliser users` = m_use, `fertiliser users, with farm area` = m_land), function(m) bind_rows(lapply(c("poorest40", "female_head", "youth_head", "north"), function(t) {
  r <- regTermTest(m, as.formula(paste0("~", t))); data.frame(term = t, coef = coef(m)[t], F = r$Ftest[1], p = r$p[1]) }))), .id = "sample")
cells <- bind_rows(lapply(c("poorest40", "female_head"), function(g) h |> group_by(group = g, level = .data[[g]]) |>
  summarise(households = n(), users = sum(used_fert), received_govt = sum(govt), .groups = "drop")))
write.csv(cells, "output/tables/nga_w2_govt_fertiliser_cells.csv", row.names = FALSE)
write.csv(shares, "output/tables/nga_w2_govt_fertiliser_shares.csv", row.names = FALSE)
write.csv(erre, "output/tables/nga_w2_govt_fertiliser_erreygers.csv", row.names = FALSE)
write.csv(wald, "output/tables/nga_w2_govt_fertiliser_wald.csv", row.names = FALSE)
saveRDS(h, "data/processed/nga_w2_fertiliser_households.rds")

