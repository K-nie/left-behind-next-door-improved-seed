# Figure 1. Share of plots with improved seed by first-level region.
# Run from the SOCIAL_JUSTICE folder after 15, 16 and 17: Rscript code/R/fig1_map.R
source("code/R/theme_paper.R")
suppressPackageStartupMessages({library(dplyr); library(sf); library(rnaturalearth); library(patchwork)})
sf_use_s2(FALSE)
aea <- "+proj=aea +lat_1=20 +lat_2=-23 +lat_0=0 +lon_0=25 +datum=WGS84 +units=m"
adm <- readRDS("data/processed/adm1_six.rds"); reg <- read.csv("output/tables/improved_by_region.csv")
adm <- left_join(adm, reg, by = c("country", "region")) |> st_transform(aea)
ok <- !adm$thin & !is.na(adm$improved)
q <- quantile(adm$improved[ok], seq(0, 1, 0.2)); q[1] <- 0; q[6] <- q[6] + 1e-9
lab <- sprintf("%.0f-%.0f%%", 100 * q[1:5], 100 * q[2:6])
adm$cls <- factor(ifelse(ok, as.character(cut(adm$improved, q, labels = lab, include.lowest = TRUE)), "Too few EAs or plots"), levels = c(lab, "Too few EAs or plots"))
pal <- setNames(c("#FDE725", "#5EC962", "#21918C", "#3B528B", "#440154", "#D9D9D9"), levels(adm$cls))
gh <- readRDS("data/processed/gha_regions_2018.rds") |> st_transform(aea)
gq <- quantile(gh$improved_register, c(0, 1/3, 2/3, 1)); gq[4] <- gq[4] + 1e-9
glab <- sprintf("%.0f-%.0f%%", 100 * gq[1:3], 100 * gq[2:4]); gh$cls <- cut(gh$improved_register, gq, labels = glab, include.lowest = TRUE)
gpal <- setNames(c("#FEE6CE", "#FDAE6B", "#E6550D"), glab)
afr <- ne_countries(continent = "Africa", scale = "medium", returnclass = "sf") |> st_make_valid()
afr$name[afr$name == "United Republic of Tanzania"] <- "Tanzania"
lsms <- c("Ethiopia", "Malawi", "Mali", "Niger", "Nigeria", "Tanzania")
afr$role <- factor(ifelse(afr$name %in% lsms, "LSMS-ISA panel", ifelse(afr$name == "Ghana", "Ghana GSPS", ifelse(afr$name == "Kenya", "Kenya maize panel", "Not in study"))),
                   levels = c("LSMS-ISA panel", "Ghana GSPS", "Kenya maize panel", "Not in study"))
afr <- st_transform(afr, aea)
sbar <- function(shp, km = 200) { b <- st_bbox(shp); w <- b["xmax"] - b["xmin"]; h <- b["ymax"] - b["ymin"]
  x0 <- b["xmin"] + 0.03 * w; y0 <- b["ymin"] - 0.04 * h
  list(annotate("segment", x = x0, xend = x0 + km * 1000, y = y0, yend = y0, linewidth = 0.6),
       annotate("text", x = x0 + km * 500, y = y0 - 0.045 * h, label = paste(km, "km"), size = 2.85)) }
rmap <- function(ct, km = 200) { s <- adm[adm$country == ct, ]
  ggplot(s) + geom_sf(aes(fill = cls), colour = "white", linewidth = 0.25, show.legend = TRUE) + scale_fill_manual(values = pal, drop = FALSE, name = "Plots with improved seed") +
    sbar(s, km) + coord_sf(crs = aea, expand = TRUE, clip = "off") + theme_void(base_size = 9) + theme(legend.position = "none") }
pa <- ggplot(afr) + geom_sf(aes(fill = role), colour = "white", linewidth = 0.15) +
  scale_fill_manual(values = c("LSMS-ISA panel" = "#9AA9BC", "Ghana GSPS" = "#FDAE6B", "Kenya maize panel" = "#C9A9C6", "Not in study" = "#F1F1F1"), name = NULL) +
  coord_sf(crs = aea) + theme_void(base_size = 9) + theme(legend.position = c(0.22, 0.25), legend.key.size = unit(3, "mm"), legend.text = element_text(size = 8))
pe <- ggplot(gh) + geom_sf(aes(fill = cls), colour = "white", linewidth = 0.25) + scale_fill_manual(values = gpal, name = "Ghana: plots with a\nregistered variety") +
  sbar(gh, 100) + coord_sf(crs = aea, clip = "off") + theme_void(base_size = 9) +
  theme(legend.position = "right", legend.key.size = unit(3, "mm"), legend.text = element_text(size = 8), legend.title = element_text(size = 8))
kz <- read.csv("output/tables/ken_hybrid_by_zone.csv"); kz$aez <- factor(kz$aez, levels = kz$aez[order(kz$hybrid)])
pi_ <- ggplot(kz, aes(hybrid * 100, aez)) + geom_col(fill = "#8C6BB1", width = 0.65) +
  geom_text(aes(label = sprintf("%.0f", hybrid * 100)), hjust = -0.2, size = 2.85) +
  scale_x_continuous(limits = c(0, 108), breaks = c(0, 50, 100), expand = c(0, 0)) +
  labs(x = "Kenya: maize growers using hybrid seed (%)", y = NULL) + theme_paper(7) + theme(panel.grid.major.x = element_blank())
leg <- cowplot::get_legend(rmap("Mali") + theme(legend.position = "right", legend.key.size = unit(3, "mm"), legend.text = element_text(size = 8), legend.title = element_text(size = 8)))
tg <- function(p, l) p + labs(tag = l)
fig <- (tg(pa, "a") + tg(rmap("Mali"), "b") + tg(rmap("Niger"), "c")) / (tg(rmap("Nigeria"), "d") + tg(pe, "e") + tg(rmap("Ethiopia"), "f")) / (tg(rmap("Tanzania"), "g") + tg(rmap("Malawi", 100), "h") + tg(pi_, "i")) / (wrap_elements(full = leg) + plot_spacer() + plot_spacer()) + plot_layout(heights = c(1, 1, 1, 0.35)) & theme(plot.tag = element_text(face = "bold", size = 9))
# Shows: Improved seed by region: a locator; b-d, f-h six LSMS-ISA countries in quintile classes; e Ghana on its own scale; i Kenya hybrid use by zone, 62% to 93%.
# Changed: Ghana mapped at the lower bound (registered varieties). Earlier: drawn with ggplot2 and sf; Ethiopia regions from the geoBoundaries composite file; quintile classes; regions with fewer than 8 EAs grey; Ghana and Kenya on their own scales; scale bars drawn in projected metres.
# Methods:
# 1. LSMS-ISA primary-wave plots placed in first-level regions (geoBoundaries CGAZ ADM1) by their EA point (17_regions.R).
# 2. Survey-weighted share of plots with improved seed (farmer report) per region; regions with fewer than 8 EAs or 30 plots in grey.
# 3. Classes are quintiles of the mapped regional shares across the six countries.
# 4. Ghana: GSPS Wave 3, share of crop plots whose variety matches the release register (lower bound; Table S3 gives both bounds), terciles of its 10 regions (unweighted).
# 5. Kenya: share of 1,103 maize-growing households using hybrid seed in 2013, by agro-ecological zone (no zone boundaries are public).
# 6. Africa Albers equal-area projection; scale bars 200 km (100 km for Ghana and Malawi).
ggsave("output/figures/fig1_map.png", fig, width = 174, height = 230, units = "mm", dpi = 600, bg = "white")

