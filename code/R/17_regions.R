# Region assignment and regional shares, primary wave of each LSMS-ISA country.
# Run from the SOCIAL_JUSTICE folder after 01: Rscript code/R/17_regions.R
# Boundaries: the geoBoundaries CGAZ composite ADM1 file for all six countries (the gbOpen Ethiopia file lacks five
# regions, and the simplified gbOpen Tanzania file leaves gaps between regions). Niger's file merges Tahoua with Agadez and Zinder with Diffa.
# Each plot goes to the region containing its (offset) point; points that fall outside every region of their country
# go to the nearest one. All plots of an EA then take the region of the EA's own location (see below). Shares are survey-weighted with design-based standard errors (EA clusters, strata).
# Regions with fewer than 8 EAs or 30 plots are flagged as too thin to map.
suppressPackageStartupMessages({library(arrow); library(dplyr); library(sf); library(survey)})
sf_use_s2(FALSE); options(survey.lonely.psu = "adjust")
iso <- c(Ethiopia = "ETH", Malawi = "MWI", Mali = "MLI", Niger = "NER", Nigeria = "NGA", Tanzania = "TZA")
cg <- st_read("/vsizip/data/raw/spatial/geoboundaries/CGAZ/geoBoundariesCGAZ_ADM1.zip/geoBoundariesCGAZ_ADM1.shp",
              query = "SELECT * FROM geoBoundariesCGAZ_ADM1 WHERE shapeGroup IN ('ETH','MWI','MLI','NER','NGA','TZA')", quiet = TRUE) |> st_make_valid()
st_geometry(cg) <- "geometry"
adm <- bind_rows(lapply(names(iso), function(ct) {
  a <- cg[cg$shapeGroup == iso[ct], ]
  st_make_valid(a) |> transmute(country = ct, region = shapeName) }))
saveRDS(adm, "data/processed/adm1_six.rds")
d <- read_parquet("data/processed/plots_lsms6.parquet") |> filter(primary, !is.na(lat_modified))
pts <- st_as_sf(d, coords = c("lon_modified", "lat_modified"), crs = 4326, remove = FALSE); pts$region <- NA_character_; pts$snapped <- FALSE
for (ct in names(iso)) {
  i <- which(pts$country == ct); a <- adm[adm$country == ct, ]
  w <- suppressMessages(st_within(pts[i, ], a)); j <- vapply(w, function(v) if (length(v)) v[1] else NA_integer_, 1L)
  miss <- is.na(j); if (any(miss)) j[miss] <- suppressMessages(st_nearest_feature(pts[i[miss], ], a))
  pts$region[i] <- a$region[j]; pts$snapped[i] <- miss }
# Every plot of an EA takes the region of the EA's own location: the most common region among its plots that are not
# moved (within 5 km of the EA's main point). Moved households keep their EA code but carry their new location.
x <- st_drop_geometry(pts) |> group_by(country, ea_id_merge) |>
  mutate(region = { r <- region[!moved]; if (!length(r)) r <- region; names(sort(table(r), decreasing = TRUE))[1] }) |> ungroup()
saveRDS(x, "data/processed/plots_primary_regions.rds")
reg <- bind_rows(lapply(names(iso), function(ct) {
  y <- filter(x, country == ct, !is.na(pw)) |> mutate(across(c(pw, ea_id_merge, strataid, improved, poorest40, region), ~ as.vector(haven::zap_labels(.x)))) |> as.data.frame(); y$strata2 <- ifelse(is.na(y$strataid), paste0("r_", y$admin_1_name), as.character(y$strataid))
  des <- svydesign(ids = ~ea_id_merge, strata = ~strata2, weights = ~pw, data = y, nest = TRUE)
  est <- function(v) t(vapply(sort(unique(y$region)), function(r) tryCatch({ m <- svymean(as.formula(paste0("~", v)), subset(des, region == r), na.rm = TRUE); c(as.numeric(coef(m))[1], as.numeric(SE(m))[1]) }, error = function(e) c(NA_real_, NA_real_)), numeric(2)))
  a <- est("improved"); b <- est("poorest40")
  data.frame(country = ct, region = rownames(a), improved = a[, 1], improved_se = a[, 2], poorest40 = b[, 1]) }))
cnt <- x |> group_by(country, region) |> summarise(plots = n(), eas = n_distinct(ea_id_merge), snapped_share = mean(snapped), .groups = "drop")
reg <- left_join(cnt, reg, by = c("country", "region")) |> mutate(thin = eas < 8 | plots < 30)
write.csv(reg, "output/tables/improved_by_region.csv", row.names = FALSE)

