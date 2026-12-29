# Figure 1. Improved seed use by village in the six LSMS-ISA countries (Ghana and Kenya are in Fig. S1).
# Run from the SOCIAL_JUSTICE folder after 01 and 17b: Rscript code/R/fig1_village_map.R
source("code/R/theme_paper.R")
suppressPackageStartupMessages({library(dplyr); library(sf); library(rnaturalearth)})
sf_use_s2(FALSE)
aea <- "+proj=aea +lat_1=20 +lat_2=-23 +lat_0=0 +lon_0=25 +datum=WGS84 +units=m"
e <- read.csv("data/processed/ea_improved_seed_6countries.csv") |> filter(plots >= 5)
pts <- st_as_sf(e, coords = c("lon", "lat"), crs = 4326) |> st_transform(aea) |> arrange(improved)
zero <- pts[pts$improved == 0, ]; pos <- pts[pts$improved > 0, ]
print(e |> group_by(country) |> summarise(villages = n(), zero = round(mean(improved == 0) * 100), med = round(median(improved) * 100)))
afr <- ne_countries(continent = "Africa", scale = "medium", returnclass = "sf") |> st_make_valid()
afr$name[afr$name == "United Republic of Tanzania"] <- "Tanzania"
lsms <- c("Ethiopia", "Malawi", "Mali", "Niger", "Nigeria", "Tanzania")
afr$role <- factor(ifelse(afr$name %in% lsms, "LSMS-ISA panel", "Not in study"), levels = c("LSMS-ISA panel", "Not in study"))
afr <- st_transform(afr, aea)
adm <- readRDS("data/processed/adm1_six.rds") |> st_transform(aea)
seqpal <- c("#9ECAE1", "#6BAED6", "#3182BD", "#08519C", "#08306B")   # lightest class kept darker than the open grey circles for zero
box <- function(cn, pad = 0.04) { b <- st_bbox(afr[afr$name %in% cn, ]); w <- b["xmax"] - b["xmin"]; h <- b["ymax"] - b["ymin"]
  c(b["xmin"] - pad * w, b["xmax"] + pad * w, b["ymin"] - pad * h, b["ymax"] + pad * h) }
sbar <- function(bb, km = 500, right = FALSE) { x0 <- if (right) bb[2] - 0.06 * (bb[2] - bb[1]) - km * 1000 else bb[1] + 0.04 * (bb[2] - bb[1]); y0 <- bb[3] + 0.04 * (bb[4] - bb[3])
  list(annotate("segment", x = x0, xend = x0 + km * 1000, y = y0, yend = y0, linewidth = 0.6),
       annotate("text", x = x0 + km * 500, y = y0 + 0.035 * (bb[4] - bb[3]), label = paste(km, "km"), size = 2.6)) }
reg <- function(cn, right = FALSE) { bb <- box(cn)
  p <- ggplot() + geom_sf(data = afr, fill = "grey96", colour = "grey70", linewidth = 0.2) +
    geom_sf(data = afr[afr$name %in% lsms, ], fill = "white", colour = NA) +
    geom_sf(data = adm, fill = NA, colour = "grey82", linewidth = 0.15)
  p + geom_sf(data = afr[afr$name %in% lsms, ], fill = NA, colour = "grey35", linewidth = 0.3) +
    geom_sf(data = zero, aes(shape = "No improved seed"), size = 0.55, colour = "grey45", stroke = 0.3) +
    geom_sf(data = pos, aes(colour = improved * 100), size = 0.75, shape = 16) +
    scale_shape_manual(values = c("No improved seed" = 1), name = NULL, guide = guide_legend(order = 2, override.aes = list(size = 1.6))) +
    scale_colour_gradientn(colours = seqpal, limits = c(0, 100), name = "Village plots with\nimproved seed (%)", guide = guide_colourbar(order = 1, barheight = unit(18, "mm"), barwidth = unit(2.5, "mm"))) +
    sbar(bb, right = right) + coord_sf(crs = aea, xlim = bb[1:2], ylim = bb[3:4], expand = FALSE) + theme_void(base_size = 8) +
    theme(panel.border = element_rect(fill = NA, colour = "grey60", linewidth = 0.3), legend.title = element_text(size = 7), legend.text = element_text(size = 7)) }
pw <- reg(c("Mali", "Niger", "Nigeria"))
pe <- reg(c("Ethiopia", "Tanzania", "Malawi"), right = TRUE)
bw <- box(c("Mali", "Niger", "Nigeria")); be <- box(c("Ethiopia", "Tanzania", "Malawi"))
rect <- st_sf(geometry = st_sfc(st_polygon(list(rbind(c(bw[1], bw[3]), c(bw[2], bw[3]), c(bw[2], bw[4]), c(bw[1], bw[4]), c(bw[1], bw[3])))),
                                st_polygon(list(rbind(c(be[1], be[3]), c(be[2], be[3]), c(be[2], be[4]), c(be[1], be[4]), c(be[1], be[3])))), crs = aea), lab = c("a", "b"))
pa <- ggplot(afr) + geom_sf(aes(fill = role), colour = "white", linewidth = 0.15) + geom_sf(data = rect, fill = NA, colour = "black", linewidth = 0.35) +
  scale_fill_manual(values = c("LSMS-ISA panel" = "#9AA9BC", "Not in study" = "#F1F1F1"), name = NULL) +
  coord_sf(crs = aea) + theme_void(base_size = 8) + theme(legend.position = "bottom", legend.direction = "vertical", legend.key.size = unit(2.8, "mm"), legend.text = element_text(size = 7))
tg <- function(p, l) p + labs(tag = l)
leg <- cowplot::get_legend(pw + theme(legend.position = "right", legend.box = "vertical", legend.spacing.y = unit(1.5, "mm"), legend.key.size = unit(3, "mm")))
pa <- pa + guides(fill = guide_legend(ncol = 1)) + theme(legend.position = "bottom")
top <- tg(pw + theme(legend.position = "none"), "a") + tg(pe + theme(legend.position = "none"), "b") + plot_layout(widths = c(bw[2] - bw[1], (be[2] - be[1]) * (bw[4] - bw[3]) / (be[4] - be[3])))
pa <- pa + theme(legend.position = "right")
bottom <- tg(pa, "c") + wrap_elements(full = leg) + plot_layout(widths = c(1.6, 1))
fig <- (top / bottom) + plot_layout(heights = c(1.6, 0.55)) & theme(plot.tag = element_text(face = "bold", size = 9))
# Shows: Village map: a West Africa and b East Africa, one dot per village coloured by share of plots with improved seed (0-100%), open grey = none; c locator of the six countries.
# Changed: bottom row tightened (locator with its key, then the colour key; no empty block). Earlier: Ghana regions and the Kenya panel moved to Fig. S1; moved households left out of village shares.
# Methods:
# 1. LSMS-ISA primary-wave enumeration areas with five or more plots, placed at their (displaced) survey coordinates; Mali, Niger, Nigeria, Ethiopia, Tanzania and Malawi.
# 2. Plots more than 5 km from their EA's main point (households that moved) are left out.
# 3. Each dot is the share of the village's plots with improved seed (farmer report); villages with none are open grey circles, drawn under the rest; higher shares drawn on top.
# 4. Thin grey lines are first-level regions (geoBoundaries); Africa Albers equal-area projection; scale bars 500 km.
ggsave("output/figures/fig1_village_map.png", fig, width = 174, height = 112, units = "mm", dpi = 600, bg = "white")
graphics.off()
