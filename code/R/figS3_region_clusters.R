# Figure S3. Regions clustered by their improved-seed shares within groups.
# Run from the SOCIAL_JUSTICE folder after 01: Rscript code/R/figS3_region_clusters.R
suppressPackageStartupMessages({library(arrow); library(dplyr); library(sf); library(ComplexHeatmap); library(circlize); library(grid)})
sf_use_s2(FALSE)
iso <- c(Ethiopia = "ETH", Malawi = "MWI", Mali = "MLI", Niger = "NER", Nigeria = "NGA", Tanzania = "TZA")
x <- readRDS("data/processed/plots_primary_regions.rds")   # region assignment from 17_regions.R
wm <- function(y, w, keep) if (sum(keep, na.rm = TRUE) >= 30) weighted.mean(y[which(keep)], w[which(keep)]) else NA_real_
prof <- x |> group_by(country, region) |> summarise(n = n(), eas = n_distinct(ea_id_merge),
  `All plots` = weighted.mean(improved, pw), `Male manager` = wm(improved, pw, female_mgr == 0), `Female manager` = wm(improved, pw, female_mgr == 1),
  `Rest` = wm(improved, pw, poorest40 == 0), `Poorest 40%` = wm(improved, pw, poorest40 == 1), .groups = "drop") |>
  filter(n >= 200, eas >= 8) |> filter(if_all(`All plots`:`Poorest 40%`, ~ !is.na(.x)))
write.csv(prof, "output/tables/region_profiles.csv", row.names = FALSE)
M <- as.matrix(prof[, c("All plots", "Male manager", "Female manager", "Rest", "Poorest 40%")]) * 100
rownames(M) <- paste0(prof$region, " (", iso[prof$country], ")")
hc <- hclust(dist(M), method = "ward.D2"); cl <- cutree(hc, 4)
ccol <- c(Ethiopia = "#8C6D31", Malawi = "#5E81AC", Mali = "#BF616A", Niger = "#D08770", Nigeria = "#A3BE8C", Tanzania = "#B48EAD")
ra <- rowAnnotation(Country = prof$country, col = list(Country = ccol), show_annotation_name = FALSE,
                    annotation_legend_param = list(title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 8)), simple_anno_size = unit(2.5, "mm"))
col_fun <- colorRamp2(c(0, 25, 50, 75), c("#FDE725", "#5EC962", "#21918C", "#440154"))
ht <- Heatmap(M, name = "Plots with\nimproved seed (%)", col = col_fun, cluster_rows = hc, row_split = 4, row_title = NULL,
  row_dend_width = unit(18, "mm"), cluster_columns = FALSE, column_split = factor(c("All", "Sex", "Sex", "Wealth", "Wealth"), levels = c("All", "Sex", "Wealth")),
  column_title_gp = gpar(fontsize = 8), column_names_gp = gpar(fontsize = 8), column_names_rot = 30,
  row_names_gp = gpar(fontsize = 8), rect_gp = gpar(col = "white", lwd = 0.5), left_annotation = ra, width = unit(5 * 8, "mm"),
  heatmap_legend_param = list(title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 8)))
# Shows: Region clusters: rows first-level regions with 200 or more plots, columns improved-seed share overall and by manager sex and wealth; Ward clustering splits regions into four access profiles.
# Methods:
# 1. Primary-wave LSMS-ISA plots assigned to first-level regions by EA point (17_regions.R, geoBoundaries CGAZ).
# 2. Survey-weighted share of plots with improved seed per region, overall and within male- and female-managed plots and within the poorest 40% and the rest.
# 3. Regions kept if they have 200 or more plots, 8 or more EAs and at least 30 plots in every subgroup.
# 4. Ward (ward.D2) hierarchical clustering on Euclidean distance between the five shares in percentage points; tree cut into four groups.
# 5. Labels give the region and the country's ISO code. This is a clustering of access profiles, not a phylogeny.
png("output/figures/figS3_region_clusters.png", width = 129, height = 40 + 3.8 * nrow(M), units = "mm", res = 600)
draw(ht, merge_legend = TRUE, padding = unit(c(2, 2, 2, 2), "mm")); dev.off()

