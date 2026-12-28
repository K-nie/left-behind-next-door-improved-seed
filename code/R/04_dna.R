# DNA-measured against self-reported use of improved varieties, by group.
# Run from the SOCIAL_JUSTICE folder: Rscript code/R/04_dna.R
#
# Ethiopia maize (IFPRI replication file, 491 fingerprinted plots of ESS4 2018/19).
#   DNA improved = germplasm purity of a released variety >= 95% (main, as in the source study); sweep at 70, 80, 90 and 98%.
#   Variety class from the DNA match: hybrid or improved OPV. Varietal age = 2018 minus the matched variety's release year.
#   Self-report = farmer calls the seed improved. Linked to ESS4 records: field decision-maker (s3q13) and sex (roster s1q02),
#   survey weight (pw_w4), EA, region, per-adult-equivalent consumption (main wealth) and the harmonised panel's asset index (check).
#   No field GPS in the public release, so no remoteness.
#   Yields converted from kg per acre to kg per hectare (x 2.471).
# Nigeria cassava (IITA 2015 survey, 2,479 households).
#   DNA improved = any fingerprinted plot improved (main), with the number of plots fingerprinted as a control; share of
#   plots improved (the expected value of coding one random plot) and majority of plots as checks.
#   Self-report = the household lists an improved variety planted in 2015 in the improved-variety roster (Imp_cassv_var_name).
#   Main sample = households present in that roster. Households absent from it are coded local and, separately, improved
#   to bound the result.
#   Female head from the roster; poorest 40% from an asset index (first principal component).
#
# For each sample and group: gap on the DNA measure, gap on self-report, and their difference, from logits adjusted for the
# other group, household size and region or state (average marginal effects). Intervals from 1,000 EA cluster bootstrap
# draws (95% and 90%). Equivalence (TOST) of the report-minus-DNA difference with zero at margins of 2 to 6 points.
suppressPackageStartupMessages({library(haven); library(dplyr)})
set.seed(20261222)
ess <- "data/raw/ethiopia/ess4_2018"
e <- read_dta("data/raw/ethiopia/ifpri_replication/Data_Direct_and_Indirect_Effects_of_Improved_Seed_Adoption.dta") |> zap_labels() |>
  mutate(holder_id = as.character(holder_id), parcel_id = Parcelroster__id, field_id = Fieldroster__id)
f3 <- read_dta(file.path(ess, "sect3_pp_w4.dta")) |> zap_labels() |>
  transmute(holder_id = as.character(holder_id), household_id, parcel_id = as.numeric(parcel_id), field_id = as.numeric(field_id),
            ea_id, ess_region = saq01, pw = pw_w4, manager_id = s3q13)
ros <- read_dta(file.path(ess, "sect1_hh_w4.dta")) |> zap_labels() |> transmute(household_id, manager_id = individual_id, female_mgr = as.integer(s1q02 == 2), age_mgr = s1q03a)
cons <- read_dta(file.path(ess, "cons_agg_w4.dta")) |> zap_labels()
cons_var <- intersect(c("spat_totcons_aeq", "nom_totcons_aeq"), names(cons))[1]
cons <- cons |> transmute(household_id, cons_aeq = .data[[cons_var]])
eth <- e |> left_join(f3, by = c("holder_id", "household_id", "parcel_id", "field_id")) |> left_join(ros, by = c("household_id", "manager_id")) |>
  left_join(cons, by = "household_id") |>
  mutate(dna95 = as.integer(purity_percent >= 95), dna90 = as.integer(purity_percent >= 90), sr = as.integer(SR_adopt),
         hybrid = as.integer(variety_type == "Hybrid"), female_head = 1L - as.integer(hhmale), log_hh = log(hh_size),
         yield_kg_ha = yield_CC * 2.471, region = factor(ess_region),
         dna_hyb = as.integer(dna95 == 1 & variety_type == "Hybrid"), dna_opv = as.integer(dna95 == 1 & variety_type == "OPV"),
         dna70 = as.integer(purity_percent >= 70), dna80 = as.integer(purity_percent >= 80), dna98 = as.integer(purity_percent >= 98), var_age = 2018 - year_release)
wq <- function(x, w) { o <- order(x); cw <- cumsum(w[o]) / sum(w); g <- integer(length(x)); g[o] <- floor(cw * 5 - 1e-9) + 1L; g }
# Wealth: per-adult-equivalent consumption (main), as in the six-country models; the harmonised panel's asset index
# for the same ESS4 households as a check.
# The index is turned to rise with urban residence (its sign is arbitrary; in this wave it falls with it), as in 01.
ast <- read_dta("data/raw/lsms_harmonised/Household_dataset.dta", col_select = c(country, wave, hh_id_merge, hh_asset_index, urban)) |> zap_labels() |>
  filter(country == "Ethiopia", wave == 4)
ast <- ast |> transmute(household_id = hh_id_merge, asset_index = hh_asset_index * sign(cor(hh_asset_index, urban, use = "pairwise.complete.obs")))
eth <- eth |> left_join(ast, by = "household_id") |> mutate(wealth = cons_aeq, pw = ifelse(is.na(pw), median(pw, na.rm = TRUE), pw))
eth$poorest40 <- NA_integer_; okw <- !is.na(eth$wealth); eth$poorest40[okw] <- as.integer(wq(eth$wealth[okw], eth$pw[okw]) <= 2)
eth$poorest40_asset <- NA_integer_; oka <- !is.na(eth$asset_index)
tb <- rank(coalesce(eth$cons_aeq, 0)) / (nrow(eth) + 1)   # ties in the asset index broken by consumption
eth$poorest40_asset[oka] <- as.integer(wq(eth$asset_index[oka] + tb[oka] * 1e-6 * diff(range(eth$asset_index, na.rm = TRUE)), eth$pw[oka]) <= 2)

nd <- "data/raw/nigeria/iita_cassava_dna"
rd <- function(p) read.csv(grep("^Metadata", list.files(nd, pattern = p, full.names = TRUE), value = TRUE, invert = TRUE)[1])
dplot <- rd("^DNA.csv")
dna_h <- dplot |> group_by(HouseID, EnumerationID) |>
  summarise(dna_any = max(adoption), dna_major = as.integer(mean(adoption) > 0.5), dna_share = mean(adoption), dna_plots = n(), .groups = "drop")
vr <- rd("variety_All|Variety_All")
sr <- vr |> group_by(HouseID) |> summarise(sr_improved = as.integer(any(plant_this_year == "Yes")), .groups = "drop")
hc <- rd("Household_composition")
head <- hc |> filter(hhd_Relation == "Household head") |> distinct(HouseID, .keep_all = TRUE) |> transmute(HouseID, female_head = as.integer(Sex == "Female"))
size <- hc |> count(HouseID, name = "hh_size")
ha <- rd("Household_assets") |> filter(Household_asset != "Others") |>
  transmute(HouseID, asset = make.names(Household_asset), own = as.integer(asset_own == "Yes")) |> distinct(HouseID, asset, .keep_all = TRUE) |>
  tidyr::pivot_wider(names_from = asset, values_from = own, values_fill = 0)
pc <- prcomp(ha[, -1], scale. = TRUE); ha$asset_index <- pc$x[, 1] * sign(cor(pc$x[, 1], rowSums(ha[, -1])))
st <- rd("variety_All|Variety_All") |> distinct(HouseID, StateID)
nga <- dna_h |> left_join(sr, by = "HouseID") |> mutate(in_roster = !is.na(sr_improved), sr_improved = coalesce(sr_improved, 0L)) |>
  left_join(head, by = "HouseID") |> left_join(size, by = "HouseID") |> left_join(ha[, c("HouseID", "asset_index")], by = "HouseID") |>
  left_join(rd("^GPS_data") |> distinct(HouseID, StateID), by = "HouseID") |>
  mutate(poorest40 = as.integer(asset_index <= quantile(asset_index, 0.4, na.rm = TRUE)), log_hh = log(hh_size), state = factor(StateID), pw = 1,
         log_plots = log(dna_plots), sr_hi = ifelse(in_roster, sr_improved, 1L))

ame <- function(x, y, g, ctl) {
  f <- reformulate(c(g, ctl), y)
  m <- suppressWarnings(glm(f, family = quasibinomial(), data = x, weights = pw / mean(pw)))
  a <- x; b <- x; a[[g]] <- 1; b[[g]] <- 0
  weighted.mean(predict(m, a, type = "response") - predict(m, b, type = "response"), x$pw)
}
run <- function(x, sample, g, ctl, y_dna, y_sr, cl, B = 1000, label = "main") {
  x <- x[complete.cases(x[, c(g, ctl, y_dna, y_sr, cl, "pw")]), ]
  est <- function(z) { d <- ame(z, y_dna, g, ctl); s <- ame(z, y_sr, g, ctl); c(d, s, s - d) }
  e0 <- est(x); ids <- split(seq_len(nrow(x)), x[[cl]])
  bs <- replicate(B, est(x[unlist(ids[sample(names(ids), replace = TRUE)]), ]))
  ci <- apply(bs, 1, quantile, c(.025, .975, .05, .95), na.rm = TRUE); se <- apply(bs, 1, sd, na.rm = TRUE)
  tost <- sapply(c(2, 3, 4, 5, 6) / 100, function(m) pmax(pnorm((e0 - m) / se), pnorm((-m - e0) / se)))
  colnames(tost) <- paste0("p_equiv_", 2:6, "pt")
  data.frame(sample, check = label, group = g, measure = c("DNA", "Self-report", "Self-report minus DNA"), estimate = e0,
             lo = ci[1, ], hi = ci[2, ], lo90 = ci[3, ], hi90 = ci[4, ], se, p = 2 * pnorm(-abs(e0 / se)), tost, n = nrow(x), clusters = length(ids))
}
ctl_e <- c("log_hh", "region"); ctl_n <- c("log_hh", "state", "log_plots")
ngr <- filter(nga, in_roster)
res <- list(
  run(eth, "Ethiopia maize", "poorest40", c("female_mgr", ctl_e), "dna95", "sr", "ea_id"),
  run(eth, "Ethiopia maize", "female_mgr", c("poorest40", ctl_e), "dna95", "sr", "ea_id"),
  run(eth, "Ethiopia maize", "female_head", c("poorest40", ctl_e), "dna95", "sr", "ea_id"),
  run(eth |> mutate(poorest40 = poorest40_asset), "Ethiopia maize", "poorest40", c("female_mgr", ctl_e), "dna95", "sr", "ea_id", label = "asset-index wealth"),
  run(ngr, "Nigeria cassava", "poorest40", c("female_head", ctl_n), "dna_any", "sr_improved", "EnumerationID"),
  run(ngr, "Nigeria cassava", "female_head", c("poorest40", ctl_n), "dna_any", "sr_improved", "EnumerationID"),
  run(nga, "Nigeria cassava", "poorest40", c("female_head", ctl_n), "dna_any", "sr_improved", "EnumerationID", label = "non-roster coded local"),
  run(nga, "Nigeria cassava", "female_head", c("poorest40", ctl_n), "dna_any", "sr_improved", "EnumerationID", label = "non-roster coded local"),
  run(nga, "Nigeria cassava", "poorest40", c("female_head", ctl_n), "dna_any", "sr_hi", "EnumerationID", label = "non-roster coded improved"),
  run(nga, "Nigeria cassava", "female_head", c("poorest40", ctl_n), "dna_any", "sr_hi", "EnumerationID", label = "non-roster coded improved"),
  run(ngr, "Nigeria cassava", "poorest40", c("female_head", ctl_n), "dna_major", "sr_improved", "EnumerationID", label = "DNA majority of plots"),
  run(ngr, "Nigeria cassava", "female_head", c("poorest40", ctl_n), "dna_major", "sr_improved", "EnumerationID", label = "DNA majority of plots"),
  run(ngr, "Nigeria cassava", "poorest40", c("female_head", ctl_n), "dna_share", "sr_improved", "EnumerationID", label = "DNA share of plots"),
  run(ngr, "Nigeria cassava", "female_head", c("poorest40", ctl_n), "dna_share", "sr_improved", "EnumerationID", label = "DNA share of plots"))
# Ethiopia purity sweep and variety class (DNA measure only; B = 500)
sweep <- bind_rows(lapply(c("dna70", "dna80", "dna90", "dna95", "dna98", "dna_hyb", "dna_opv"), function(y) bind_rows(
  run(eth, "Ethiopia maize", "poorest40", c("female_mgr", ctl_e), y, "sr", "ea_id", B = 500, label = y),
  run(eth, "Ethiopia maize", "female_mgr", c("poorest40", ctl_e), y, "sr", "ea_id", B = 500, label = y)) |> filter(measure == "DNA")))
# Share of plots meeting each threshold; a threshold that every plot meets (or none) gives no contrast and is marked.
thr <- sapply(c("dna70", "dna80", "dna90", "dna95", "dna98", "dna_hyb", "dna_opv"), function(y) weighted.mean(eth[[y]], eth$pw, na.rm = TRUE))
sweep <- sweep |> mutate(share_meeting = thr[check], estimable = share_meeting > 0 & share_meeting < 1)
sweep[!sweep$estimable, c("estimate", "lo", "hi", "lo90", "hi90", "se", "p")] <- NA
write.csv(sweep, "output/tables/eth_dna_purity_sweep.csv", row.names = FALSE)
# Distribution of germplasm purity by group (survey-weighted quantiles)
wqt <- function(x, w, p) { o <- order(x); cw <- cumsum(w[o]) / sum(w); x[o][findInterval(p, cw) + 1] }
pur <- eth |> filter(!is.na(purity_percent)) |> tidyr::pivot_longer(c(poorest40, female_mgr), names_to = "group", values_to = "in_group") |>
  filter(!is.na(in_group)) |> group_by(group, in_group) |>
  summarise(plots = n(), p10 = wqt(purity_percent, pw, .10), p25 = wqt(purity_percent, pw, .25), median = wqt(purity_percent, pw, .5),
            p75 = wqt(purity_percent, pw, .75), p90 = wqt(purity_percent, pw, .90),
            share_ge70 = weighted.mean(purity_percent >= 70, pw), share_ge95 = weighted.mean(purity_percent >= 95, pw), .groups = "drop")
write.csv(pur, "output/tables/eth_dna_purity_by_group.csv", row.names = FALSE)
# Varietal age by group among DNA-improved plots (survey weight x plot area)
age <- eth |> filter(dna95 == 1, !is.na(var_age)) |> mutate(w = pw * land_GPS) |>
  tidyr::pivot_longer(c(poorest40, female_mgr), names_to = "group", values_to = "in_group") |> filter(!is.na(in_group)) |>
  group_by(group, in_group) |> summarise(plots = n(), age_weighted = weighted.mean(var_age, w, na.rm = TRUE), age_median = median(var_age), .groups = "drop")
write.csv(age, "output/tables/eth_variety_age_by_group.csv", row.names = FALSE)
dna <- bind_rows(res)
# Group-specific misreporting among DNA-improved units (false negatives), same controls and bootstrap
fn <- bind_rows(
  run(filter(eth, dna95 == 1) |> mutate(fneg = 1L - sr, zero = 0L), "Ethiopia maize", "female_mgr", c("poorest40", ctl_e), "zero", "fneg", "ea_id"),
  run(filter(eth, dna95 == 1) |> mutate(fneg = 1L - sr, zero = 0L), "Ethiopia maize", "poorest40", c("female_mgr", ctl_e), "zero", "fneg", "ea_id"),
  run(filter(ngr, dna_any == 1) |> mutate(fneg = 1L - sr_improved, zero = 0L), "Nigeria cassava", "female_head", c("poorest40", ctl_n), "zero", "fneg", "EnumerationID"),
  run(filter(ngr, dna_any == 1) |> mutate(fneg = 1L - sr_improved, zero = 0L), "Nigeria cassava", "poorest40", c("female_head", ctl_n), "zero", "fneg", "EnumerationID")) |>
  filter(measure == "Self-report") |> mutate(measure = "False negative (DNA improved, reported local)")
write.csv(dna, "output/tables/dna_gaps.csv", row.names = FALSE)
write.csv(fn, "output/tables/dna_false_negatives.csv", row.names = FALSE)
s6 <- ngr |> filter(!is.na(female_head), dna_any == 1) |> group_by(female_head) |> summarise(households = n(), report_local = mean(sr_improved == 0), .groups = "drop")
write.csv(s6, "output/tables/nga_report_local_among_dna_improved.csv", row.names = FALSE)
desc <- bind_rows(eth |> summarise(sample = "Ethiopia maize", units = n(), dna = mean(dna95), sr = mean(sr), female = mean(female_mgr, na.rm = TRUE)),
                  nga |> summarise(sample = "Nigeria cassava", units = n(), dna = mean(dna_any), sr = mean(sr_improved), female = mean(female_head, na.rm = TRUE)))
write.csv(desc, "output/tables/dna_samples.csv", row.names = FALSE)
saveRDS(list(eth = eth, nga = nga), "data/processed/dna_linked.rds")

