# DNA-measured against self-reported improved seed in Ethiopia for barley, sorghum and maize (ESS 2018/19 crop-cut samples).
# Run from the SOCIAL_JUSTICE folder after 04: Rscript code/R/04c_dna_three_crops.R
# Source: Kosmowski et al. (2021), OpenICPSR project 124681 V9, file ess4_dna_new.dta (one row per fingerprinted crop-cut sample).
# DNA improved (main): matched to a released variety (variety type "Improved" or "Obsolete' improved") at germplasm purity >= 95%.
#   Checks: also counting barley samples matched to an unidentified improved reference; purity cut-off 90%.
# Self-report: ESS4 post-planting s4q11 for the same crop on the same field (2, 3 or 4 = improved; 1 = traditional).
# Poor: household in the poorest 40% of ESS4 households nationally by consumption per adult equivalent (survey weights),
#   the same rule for every crop. Maize is run again under this rule as a check on the main maize sample from 04.
# Checks: female household head in place of female manager; poorest 40% by the harmonised asset index (survey weights).
# Gaps: average marginal effects from survey-weighted logits with region and log household size; female manager and
#   poor in the same model. 1,000 bootstrap draws of EAs. Pooled three-crop model adds crop fixed effects.
suppressPackageStartupMessages({library(haven); library(dplyr)})
set.seed(20261228)
ess <- "data/raw/ethiopia/ess4_2018"
src <- "data/raw/ethiopia/dna_ess4_kosmowski/replication/replication_files/replication/replication_files/3_report_data/ess4_dna_new.dta"
d <- read_dta(src) |> zap_labels() |>
  transmute(holder_id = as.character(holder_id), household_id, ea_id, parcel_id = as.numeric(Parcelroster__id),
            field_id = as.numeric(Fieldroster__id), crop_code = s4q01b, crop = tolower(crop), variety_type, year_release,
            purity = puritypuritypercent, pw = pw_w4, region = factor(saq01))
s4 <- read_dta(file.path(ess, "sect4_pp_w4.dta")) |> zap_labels() |>
  transmute(holder_id = as.character(holder_id), parcel_id = as.numeric(parcel_id), field_id = as.numeric(field_id), crop_code = s4q01b, s4q11) |>
  group_by(holder_id, parcel_id, field_id, crop_code) |> summarise(s4q11 = max(s4q11, na.rm = TRUE), .groups = "drop") |>
  mutate(s4q11 = ifelse(is.finite(s4q11), s4q11, NA))
f3 <- read_dta(file.path(ess, "sect3_pp_w4.dta")) |> zap_labels() |>
  transmute(holder_id = as.character(holder_id), parcel_id = as.numeric(parcel_id), field_id = as.numeric(field_id), manager_id = s3q13) |>
  distinct(holder_id, parcel_id, field_id, .keep_all = TRUE)
ros <- read_dta(file.path(ess, "sect1_hh_w4.dta")) |> zap_labels() |> transmute(household_id, manager_id = individual_id, female_mgr = as.integer(s1q02 == 2))
hd <- read_dta(file.path(ess, "sect1_hh_w4.dta")) |> zap_labels() |> filter(s1q01 == 1) |> distinct(household_id, .keep_all = TRUE) |>
  transmute(household_id, female_head = as.integer(s1q02 == 2))
ast <- read_dta("data/raw/lsms_harmonised/Household_dataset.dta", col_select = c(country, wave, hh_id_merge, hh_asset_index, urban)) |> zap_labels() |>
  filter(country == "Ethiopia", wave == 4)
ast <- ast |> transmute(household_id = hh_id_merge, asset_index = hh_asset_index * sign(cor(hh_asset_index, urban, use = "pairwise.complete.obs")))
cons <- read_dta(file.path(ess, "cons_agg_w4.dta")) |> zap_labels()
cv <- intersect(c("spat_totcons_aeq", "nom_totcons_aeq"), names(cons))[1]
cons <- cons |> transmute(household_id, cons = .data[[cv]], hh_size, w = pw_w4 * hh_size) |> filter(!is.na(cons), !is.na(w))
o <- order(cons$cons); cons$poorest40 <- NA_integer_; cons$poorest40[o] <- as.integer(cumsum(cons$w[o]) / sum(cons$w) <= 0.4)
x <- d |> left_join(s4, by = c("holder_id", "parcel_id", "field_id", "crop_code")) |> left_join(f3, by = c("holder_id", "parcel_id", "field_id")) |>
  left_join(ros, by = c("household_id", "manager_id")) |> left_join(cons |> select(household_id, poorest40, hh_size), by = "household_id") |>
  left_join(hd, by = "household_id") |> left_join(ast, by = "household_id") |>
  mutate(rel = variety_type %in% c("Improved", "Obsolete' improved"),
         dna95 = as.integer(rel & purity >= 95), dna90 = as.integer(rel & purity >= 90),
         dna95_any = as.integer(variety_type != "Landrace" & purity >= 95),
         sr = ifelse(is.na(s4q11), NA_integer_, as.integer(s4q11 >= 2)), log_hh = log(hh_size),
         pw = ifelse(is.na(pw), median(pw, na.rm = TRUE), pw))
aw <- cons |> select(household_id, w) |> inner_join(ast, by = "household_id") |> filter(!is.na(asset_index))
o2 <- order(aw$asset_index); aw$poorest40_asset <- NA_integer_; aw$poorest40_asset[o2] <- as.integer(cumsum(aw$w[o2]) / sum(aw$w) <= 0.4)
x <- x |> left_join(aw |> select(household_id, poorest40_asset), by = "household_id")
saveRDS(x, "data/processed/eth_dna_three_crops.rds")   # sample-level file for 42_dna_misclassification.R
cov <- x |> group_by(crop) |> summarise(samples = n(), with_selfreport = sum(!is.na(sr)), with_manager_sex = sum(!is.na(female_mgr)),
  with_poverty = sum(!is.na(poorest40)), dna95 = weighted.mean(dna95, pw), dna95_any = weighted.mean(dna95_any, pw),
  selfreport = weighted.mean(sr, pw, na.rm = TRUE), female_mgr = weighted.mean(female_mgr, pw, na.rm = TRUE),
  poor = weighted.mean(poorest40, pw, na.rm = TRUE), .groups = "drop")
print(cov)

ame <- function(z, y, g, ctl) {
  m <- suppressWarnings(glm(reformulate(c(g, ctl), y), family = quasibinomial(), data = z, weights = pw / mean(pw)))
  a <- z; b <- z; a[[g]] <- 1; b[[g]] <- 0
  weighted.mean(predict(m, a, type = "response") - predict(m, b, type = "response"), z$pw)
}
run <- function(z, sample, g, ctl, y_dna, y_sr, B = 1000, label = "main") {
  z <- z[complete.cases(z[, c(g, ctl, y_dna, y_sr, "ea_id", "pw")]), ]
  z <- droplevels(z)
  est <- function(q) { dd <- ame(q, y_dna, g, ctl); s <- ame(q, y_sr, g, ctl); c(dd, s, s - dd) }
  e0 <- est(z); ids <- split(seq_len(nrow(z)), z$ea_id)
  bs <- replicate(B, tryCatch(est(z[unlist(ids[sample(names(ids), replace = TRUE)]), ]), error = function(e) rep(NA, 3)))
  ci <- apply(bs, 1, quantile, c(.025, .975), na.rm = TRUE); se <- apply(bs, 1, sd, na.rm = TRUE)
  data.frame(sample, check = label, group = g, measure = c("DNA", "Self-report", "Self-report minus DNA"), estimate = e0,
             lo = ci[1, ], hi = ci[2, ], se, p = 2 * pnorm(-abs(e0 / se)), n = nrow(z), clusters = length(ids),
             share_dna = weighted.mean(z[[y_dna]], z$pw), mdd80 = 2.8 * se)
}
ctl <- c("log_hh", "region")
res <- list()
for (cr in c("barley", "sorghum", "maize")) { z <- as.data.frame(x[x$crop == cr, ]); nm <- paste("Ethiopia", cr)
  lab <- if (cr == "maize") "national poverty rule (check on 04)" else "main"
  res <- c(res, list(run(z, nm, "female_mgr", c("poorest40", ctl), "dna95", "sr", label = lab),
                     run(z, nm, "poorest40", c("female_mgr", ctl), "dna95", "sr", label = lab)))
  if (cr == "barley") res <- c(res, list(run(z, nm, "female_mgr", c("poorest40", ctl), "dna95_any", "sr", label = "unidentified improved counted"),
                                         run(z, nm, "poorest40", c("female_mgr", ctl), "dna95_any", "sr", label = "unidentified improved counted"))) }
z3 <- as.data.frame(x) |> mutate(crop = factor(crop))
res <- c(res, list(run(z3, "Ethiopia three crops", "female_mgr", c("poorest40", ctl, "crop"), "dna95", "sr"),
                   run(z3, "Ethiopia three crops", "poorest40", c("female_mgr", ctl, "crop"), "dna95", "sr"),
                   run(z3, "Ethiopia three crops", "female_head", c("poorest40", ctl, "crop"), "dna95", "sr", label = "female household head"),
                   run(z3 |> mutate(poorest40 = poorest40_asset), "Ethiopia three crops", "poorest40", c("female_mgr", ctl, "crop"), "dna95", "sr", label = "asset-index wealth")))
out <- bind_rows(res)
write.csv(cov, "output/tables/eth_dna_three_crops_coverage.csv", row.names = FALSE)
write.csv(out, "output/tables/eth_dna_three_crops_gaps.csv", row.names = FALSE)
print(out |> mutate(across(where(is.numeric), ~ round(.x, 3))))
