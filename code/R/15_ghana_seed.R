# Ghana: share of cultivated crop plots sown with a named improved variety, GSPS Wave 3 (2018/19), by region.
# Run from the SOCIAL_JUSTICE folder: Rscript code/R/15_ghana_seed.R
# The GSPS seed module lists 125 named varieties (CRI and CSIR releases, registered hybrids, seed brands).
# Improved = at least one listed variety named for the crop on the plot. Local seed is recorded as
# "Other"; "Do not know", "Refused" and blank answers are left out. As a check, improved is restricted to
# names found in the Ghana national release register (data/raw/variety_registers).
# This differs from the LSMS-ISA question (farmer classes the seed as improved or traditional), so Ghana is
# shown at region level in Figure 1 and is not pooled with the other countries. The public release has no
# EA coordinates or district names, so regions are the finest level that can be mapped. Unweighted.
# Regions follow the 10 regions of 2018; the 16 regions of geoBoundaries ADM1 are merged back to them.
suppressPackageStartupMessages({library(haven); library(dplyr); library(sf)})
sf_use_s2(FALSE)
x <- read_dta("data/raw/ghana/gsps/Data/Wave 3/04k_seedquestions.dta")
vars <- grep("^seedvariety_[0-9]+$", names(x), value = TRUE)
vn <- data.frame(code = as.integer(sub("seedvariety_", "", vars)), name = vapply(x[vars], function(v) attr(v, "label"), ""))
reg <- read.csv("data/raw/variety_registers/variety_release_years.csv") |> filter(country == "Ghana")
norm <- function(s) gsub("[^a-z0-9]", "", tolower(sub("^(CRI|CSIR)[- ]", "", s)))
vn$in_register <- norm(vn$name) %in% norm(reg$variety_name)
codes <- function(s) suppressWarnings(as.integer(strsplit(trimws(s), " +")[[1]]))
x <- x |> filter(as.character(as_factor(cultivated)) %in% c("Yes", "2")) |>
  mutate(cl = lapply(as.character(seedvariety), codes),
         known = vapply(cl, function(v) any(!is.na(v) & (v %in% 1:125 | v == -666)), TRUE),
         improved = vapply(cl, function(v) as.integer(any(v %in% 1:125, na.rm = TRUE)), 1L),
         improved_reg = vapply(cl, function(v) as.integer(any(v %in% vn$code[vn$in_register], na.rm = TRUE)), 1L)) |>
  filter(known)
h <- read_dta("data/raw/ghana/gsps/Data/Wave 3/00_hh_info.dta") |> transmute(FPrimary, region = as.character(as_factor(region)))
x <- left_join(x, h, by = "FPrimary")
gha <- x |> group_by(region) |> summarise(plots = n(), households = n_distinct(FPrimary), improved = mean(improved), improved_register = mean(improved_reg), .groups = "drop")
nat <- x |> summarise(region = "Ghana", plots = n(), households = n_distinct(FPrimary), improved = mean(improved), improved_register = mean(improved_reg))
write.csv(bind_rows(gha, nat), "output/tables/gha_w3_improved_by_region.csv", row.names = FALSE)
write.csv(vn, "output/tables/gha_w3_variety_list.csv", row.names = FALSE)
old <- c("Western North Region" = "Western Region", "Ahafo Region" = "Brong Ahafo Region", "Bono East Region" = "Brong Ahafo Region",
         "Bono Region" = "Brong Ahafo Region", "Savannah Region" = "Northern Region", "North East Region" = "Northern Region", "Oti Region" = "Volta Region")
a1 <- st_read("data/raw/spatial/geoboundaries/GHA/geoBoundaries-GHA-ADM1_simplified.geojson", quiet = TRUE) |> st_make_valid() |>
  mutate(region = ifelse(shapeName %in% names(old), old[shapeName], shapeName)) |> group_by(region) |> summarise(.groups = "drop") |>
  left_join(gha, by = "region")
saveRDS(a1, "data/processed/gha_regions_2018.rds")


# Bounds on improved-variety use from a name-by-name crosswalk (data/raw/variety_registers/gha_gsps_name_crosswalk.csv).
# The crosswalk classes each GSPS name as released variety, commercial hybrid, brand or programme label, landrace or local
# name, or unclear, by matching spellings and short forms against Ghana's release lists (for example Obatampa = Obatanpa).
# Lower bound: released varieties and commercial hybrids. Upper bound: any named variety (the measure used in the maps).
cw <- read.csv("data/raw/variety_registers/gha_gsps_name_crosswalk.csv")
low_codes <- cw$code[cw$class %in% c("released variety", "commercial hybrid")]
xb <- x |> mutate(lower = vapply(cl, function(v) as.integer(any(v %in% low_codes, na.rm = TRUE)), 1L))
bnd <- bind_rows(xb |> group_by(region) |> summarise(plots = n(), lower = mean(lower), upper = mean(improved), register_string_match = mean(improved_reg), .groups = "drop"),
                 xb |> summarise(region = "Ghana", plots = n(), lower = mean(lower), upper = mean(improved), register_string_match = mean(improved_reg)))
write.csv(bnd, "output/tables/gha_w3_improved_bounds.csv", row.names = FALSE)
