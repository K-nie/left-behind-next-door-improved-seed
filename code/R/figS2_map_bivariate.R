# Figure S2. improved seed share against the share of plots on the poorest 40% of households, by region.
# Run from the SOCIAL_JUSTICE folder after 17: Rscript code/R/figS2_map_bivariate.R
source("code/R/theme_paper.R"); suppressPackageStartupMessages({library(dplyr); library(sf); library(patchwork)})
sf_use_s2(FALSE)
aea <- "+proj=aea +lat_1=20 +lat_2=-23 +lat_0=0 +lon_0=25 +datum=WGS84 +units=m"
adm <- readRDS("data/processed/adm1_six.rds") |> left_join(read.csv("output/tables/improved_by_region.csv"), by = c("country", "region")) |> st_transform(aea)
ok <- !adm$thin & !is.na(adm$improved) & !is.na(adm$poorest40)
bi <- quantile(adm$improved[ok], c(0, 1/3, 2/3, 1)); bp <- quantile(adm$poorest40[ok], c(0, 1/3, 2/3, 1))
adm$ci <- cut(adm$improved, bi, labels = FALSE, include.lowest = TRUE); adm$cp <- cut(adm$poorest40, bp, labels = FALSE, include.lowest = TRUE)
pal <- c("1-1" = "#e8e8e8", "2-1" = "#ace4e4", "3-1" = "#5ac8c8", "1-2" = "#dfb0d6", "2-2" = "#a5add3", "3-2" = "#5698b9",
         "1-3" = "#be64ac", "2-3" = "#8c62aa", "3-3" = "#3b4994")
adm$cls <- ifelse(ok, paste(adm$ci, adm$cp, sep = "-"), NA)
sbar <- function(shp, km = 200) { bb <- st_bbox(shp); w <- bb["xmax"] - bb["xmin"]; h <- bb["ymax"] - bb["ymin"]; x0 <- bb["xmin"] + 0.03 * w; y0 <- bb["ymin"] - 0.04 * h
  list(annotate("segment", x = x0, xend = x0 + km * 1000, y = y0, yend = y0, linewidth = 0.6), annotate("text", x = x0 + km * 500, y = y0 - 0.045 * h, label = paste(km, "km"), size = 2.85)) }
bmap <- function(ct, tag, km = 200) { s <- adm[adm$country == ct, ]
  ggplot(s) + geom_sf(aes(fill = cls), colour = "grey55", linewidth = 0.2) + scale_fill_manual(values = pal, na.value = "white", guide = "none") +
    sbar(s, km) + coord_sf(crs = aea, clip = "off") + labs(tag = tag) + theme_void(base_size = 9) }
kd <- expand.grid(ci = 1:3, cp = 1:3); kd$fill <- pal[paste(kd$ci, kd$cp, sep = "-")]
key <- ggplot(kd, aes(ci, cp, fill = fill)) + geom_tile(colour = "white", linewidth = 0.6) + scale_fill_identity() + coord_equal() +
  scale_x_continuous(breaks = 1:3, labels = sprintf("%.0f-%.0f", 100 * bi[1:3], 100 * bi[2:4])) +
  scale_y_continuous(breaks = 1:3, labels = sprintf("%.0f-%.0f", 100 * bp[1:3], 100 * bp[2:4])) +
  labs(x = "Improved seed (%)", y = "Poorest 40% (%)", tag = "g") + theme_minimal(base_size = 9) +
  theme(panel.grid = element_blank(), axis.text = element_text(colour = "black"), plot.tag = element_text(face = "bold", size = 9))
fig <- (bmap("Mali", "a") + bmap("Niger", "b") + bmap("Nigeria", "c")) / (bmap("Ethiopia", "d") + bmap("Tanzania", "e") + bmap("Malawi", "f", 100)) /
  (key + plot_spacer() + plot_spacer()) + plot_layout(heights = c(1, 1, 0.55)) & theme(plot.tag = element_text(face = "bold", size = 9))
# Shows: Bivariate map: a-f regions of six countries classed by terciles of improved-seed share and of plots on the poorest 40%; g key.
# Changed: corrected regions (geoBoundaries CGAZ), regions with fewer than 8 EAs left white, drawn with ggplot2 and sf, true scale bars.
# Methods:
# 1. Primary-wave LSMS-ISA plots placed in first-level regions by EA point (17_regions.R); regions with fewer than 8 EAs or 30 plots left white.
# 2. Two survey-weighted shares per region: plots with improved seed, and plots on households in the national poorest 40% (relative within each country).
# 3. Each share cut at its terciles across the mapped regions of the six countries.
# 4. Stevens blue-pink bivariate palette; Africa Albers equal-area projection; scale bars 200 km (100 km for Malawi).
ggsave("output/figures/figS2_map_bivariate.png", fig, width = 174, height = 160, units = "mm", dpi = 600, bg = "white")

