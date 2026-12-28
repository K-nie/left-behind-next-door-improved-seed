# Fetch the 2015 travel-time-to-cities raster (Weiss et al. 2018) from the
# Malaria Atlas Project and crop it to each study country.
# Crop = ADM0 bounding box + 0.5 degree margin, no mask, so EA buffers that
# cross a border keep their values.
suppressMessages({library(malariaAtlas); library(terra); library(sf)})
ds <- "Accessibility__201501_Global_Travel_Time_to_Cities"
out <- "data/raw/spatial/accessibility"
for (iso in c("ETH", "KEN", "NGA", "GHA")) {
  b <- st_read(sprintf("data/raw/spatial/geoboundaries/%s/geoBoundaries-%s-ADM0.geojson", iso, iso), quiet = TRUE)
  bb <- st_bbox(b)
  ext <- matrix(c(bb["xmin"] - 0.5, bb["ymin"] - 0.5, bb["xmax"] + 0.5, bb["ymax"] + 0.5), nrow = 2,
                dimnames = list(c("x", "y"), c("min", "max")))
  r <- getRaster(dataset_id = ds, extent = ext)
  f <- file.path(out, sprintf("travel_time_cities_2015_%s.tif", iso))
  writeRaster(r, f, overwrite = TRUE)
  cat(iso, f, paste(dim(r), collapse = "x"), paste(round(as.vector(ext(r)), 3), collapse = ","), "\n")
}
