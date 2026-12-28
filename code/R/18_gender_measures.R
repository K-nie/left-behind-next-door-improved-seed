# Gender measures compared: plot-manager sex against household-head sex, primary wave of each LSMS-ISA country.
# Run from the SOCIAL_JUSTICE folder after 01: Rscript code/R/18_gender_measures.R
# Groups (reference: male manager in a male-headed household):
#   female manager in a male-headed household; female manager in a female-headed household, head married (usually a
#   husband living elsewhere or a co-wife); female manager in a female-headed household, head not married (widowed, divorced, single).
# Survey-weighted logit with poorest 40%, manager under 35, remoteness, main crop and log plot area; average marginal effects
# with design-based errors (EA clusters, strata). Also the head-sex gap from the same model with head sex in place of manager sex.
suppressPackageStartupMessages({library(haven); library(arrow); library(dplyr); library(survey); library(marginaleffects)})
options(survey.lonely.psu = "adjust")
ind <- read_dta("data/raw/lsms_harmonised/Individual_dataset.dta", col_select = c(country, wave, hh_id_merge, relationship_head, female, married)) |> zap_labels()
hd <- ind |> filter(relationship_head == "Head") |> group_by(country, wave, hh_id_merge) |>
  summarise(female_head = as.integer(first(female)), head_married = as.integer(first(married)), .groups = "drop")
d <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(primary) |> left_join(hd, by = c("country", "wave", "hh_id_merge")) |>
  mutate(log_area = log(pmax(plot_area_GPS, 0.001)), strataid = ifelse(is.na(strataid), paste0("r_", admin_1_name), as.character(strataid)),
         gcat = case_when(female_mgr == 0 & female_head == 0 ~ "male manager, male head",
                          female_mgr == 1 & female_head == 0 ~ "female manager, male head",
                          female_mgr == 1 & female_head == 1 & head_married == 1 ~ "female head, married",
                          female_mgr == 1 & female_head == 1 & head_married == 0 ~ "female head, not married",
                          TRUE ~ NA_character_),
         gcat = factor(gcat, levels = c("male manager, male head", "female manager, male head", "female head, married", "female head, not married")))
shares <- d |> filter(!is.na(gcat)) |> count(country, gcat) |> group_by(country) |> mutate(share = n / sum(n)) |> ungroup()
res <- list()
for (ct in unique(d$country)) {
  x <- d |> filter(country == ct, !is.na(gcat), !is.na(poorest40), !is.na(youth_mgr), !is.na(log_area), !is.na(pw)) |>
    mutate(remote = ifelse(is.na(remote), 0L, remote), remote_na = as.integer(is.na(d$remote[d$country == ct][1])))
  x <- as.data.frame(x); x$gcat <- droplevels(x$gcat)
  des <- svydesign(ids = ~ea_id_merge, strata = ~strataid, weights = ~pw, data = x, nest = TRUE)
  rem <- if (all(is.na(d$remote[d$country == ct]))) NULL else "remote"
  f1 <- reformulate(c("gcat", "poorest40", "youth_mgr", rem, "main_crop", "log_area"), "improved")
  m1 <- svyglm(f1, des, family = quasibinomial())
  a <- avg_comparisons(m1, variables = "gcat", wts = x$pw)
  res[[ct]] <- data.frame(country = ct, contrast = a$contrast, ame = a$estimate, lo = a$conf.low, hi = a$conf.high, p = a$p.value)
  f2 <- reformulate(c("female_head", "poorest40", "youth_mgr", rem, "main_crop", "log_area"), "improved")
  y <- x |> filter(!is.na(female_head)); des2 <- svydesign(ids = ~ea_id_merge, strata = ~strataid, weights = ~pw, data = y, nest = TRUE)
  b <- avg_slopes(svyglm(f2, des2, family = quasibinomial()), variables = "female_head", wts = y$pw)
  res[[paste(ct, "head")]] <- data.frame(country = ct, contrast = "female head (any manager) vs male head", ame = b$estimate, lo = b$conf.low, hi = b$conf.high, p = b$p.value)
}
gm <- bind_rows(res); gm$p_bh <- p.adjust(gm$p, "BH")
# Split of female managers in male-headed households: households where men also manage plots (mixed) against
# households where every plot is female-managed. Same model, reference male manager in a male-headed household.
d <- d |> group_by(country, hh_id_merge) |> mutate(any_male_plot = any(female_mgr == 0, na.rm = TRUE)) |> ungroup() |>
  mutate(gcat2 = case_when(gcat == "female manager, male head" & any_male_plot ~ "female manager, male head, mixed household",
                           gcat == "female manager, male head" ~ "female manager, male head, all plots female-managed",
                           TRUE ~ as.character(gcat)),
         gcat2 = factor(gcat2, levels = c("male manager, male head", "female manager, male head, mixed household",
                                          "female manager, male head, all plots female-managed", "female head, married", "female head, not married")))
res2 <- list(); cnt <- list()
for (ct in unique(d$country)) {
  x <- d |> filter(country == ct, !is.na(gcat2), !is.na(poorest40), !is.na(youth_mgr), !is.na(log_area), !is.na(pw)) |>
    mutate(remote = ifelse(is.na(remote), 0L, remote))
  x <- as.data.frame(x); x$gcat2 <- droplevels(x$gcat2)
  cnt[[ct]] <- x |> count(country, gcat2, name = "plots")
  des <- svydesign(ids = ~ea_id_merge, strata = ~strataid, weights = ~pw, data = x, nest = TRUE)
  rem <- if (all(is.na(d$remote[d$country == ct]))) NULL else "remote"
  m <- svyglm(reformulate(c("gcat2", "poorest40", "youth_mgr", rem, "main_crop", "log_area"), "improved"), des, family = quasibinomial())
  a <- avg_comparisons(m, variables = "gcat2", wts = x$pw)
  res2[[ct]] <- data.frame(country = ct, contrast = a$contrast, ame = a$estimate, lo = a$conf.low, hi = a$conf.high, p = a$p.value)
}
gs <- bind_rows(res2) |> mutate(p_bh = p.adjust(p, "BH"))
write.csv(gs, "output/tables/gaps_by_gender_measure_split.csv", row.names = FALSE)
write.csv(bind_rows(cnt), "output/tables/gender_category_split_counts.csv", row.names = FALSE)
print(gs |> mutate(across(where(is.numeric), ~ round(.x, 3))))
write.csv(gm, "output/tables/gaps_by_gender_measure.csv", row.names = FALSE); write.csv(shares, "output/tables/gender_category_shares.csv", row.names = FALSE)

