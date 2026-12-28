# Regional checks for Tables S2b and S2c.
# Run from the SOCIAL_JUSTICE folder after 17_regions.R: Rscript code/R/17c_region_tests.R
# S2b: Spearman correlation between regional improved-seed share and regional share of plots on the poorest 40%,
#      mapped regions (8 or more EAs and 30 or more plots), by country and for all regions together.
#      p-values from the t approximation (exact = FALSE).
# S2c: survey-weighted shares by manager sex and wealth group within regions with 200 or more plots and 8 or more EAs,
#      each group with 30 or more plots. Gender gap = female minus male manager; poverty gap = poorest 40% minus the rest.
#      Two-sided sign tests of the count of regions with a negative gap (regions with a gap of exactly zero left out).
suppressPackageStartupMessages({library(dplyr)})
r <- read.csv("output/tables/improved_by_region.csv") |> filter(!thin)
sp <- function(d) { t <- suppressWarnings(cor.test(d$improved, d$poorest40, method = "spearman", exact = FALSE))
  data.frame(n = nrow(d), rho = unname(t$estimate), p = t$p.value) }
cors <- bind_rows(cbind(country = "All", sp(r)),
                  bind_rows(lapply(split(r, r$country), function(d) cbind(country = d$country[1], sp(d)))))
write.csv(cors, "output/tables/region_poverty_correlation.csv", row.names = FALSE)

x <- readRDS("data/processed/plots_primary_regions.rds")
wm <- function(y, w, keep) if (sum(keep, na.rm = TRUE) >= 30) weighted.mean(y[which(keep)], w[which(keep)]) else NA_real_
g <- x |> group_by(country, region) |>
  summarise(n = n(), eas = n_distinct(ea_id_merge),
            male = wm(improved, pw, female_mgr == 0), female = wm(improved, pw, female_mgr == 1),
            rest = wm(improved, pw, poorest40 == 0), poor = wm(improved, pw, poorest40 == 1), .groups = "drop") |>
  filter(n >= 200, eas >= 8, !is.na(male), !is.na(female), !is.na(rest), !is.na(poor)) |>
  transmute(country, region, n, eas, gender_gap = female - male, poverty_gap = poor - rest)
write.csv(g, "output/tables/region_within_gaps.csv", row.names = FALSE)
nz <- function(v) sum(v != 0)
write.csv(data.frame(regions = nrow(g), female_lower = sum(g$gender_gap < 0), poor_lower = sum(g$poverty_gap < 0),
                     gender_gap_le_minus10 = sum(g$gender_gap <= -0.10), poverty_gap_le_minus10 = sum(g$poverty_gap <= -0.10),
                     sign_test_p_gender = binom.test(sum(g$gender_gap < 0), nz(g$gender_gap))$p.value,
                     sign_test_p_poverty = binom.test(sum(g$poverty_gap < 0), nz(g$poverty_gap))$p.value),
          "output/tables/region_within_gaps_summary.csv", row.names = FALSE)
