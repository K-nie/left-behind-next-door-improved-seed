# Figure S4. Heatmap of adjusted gaps in improved seed use, every country-wave.
# Run from the SOCIAL_JUSTICE folder after 02 and 16: Rscript code/R/figS4_gaps_heatmap.R
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ComplexHeatmap); library(circlize); library(grid)})
a <- read.csv("output/tables/gaps_ame_by_country_wave.csv") |> transmute(country, wave = as.character(wave), group, ame, p_bh)
wy <- c(Ethiopia = "2011,2013,2015,2018,2021", Malawi = "2010,2013,2016,2019", Mali = "2014,2017", Niger = "2011,2014", Nigeria = "2010,2012,2015,2018", Tanzania = "2008,2010,2012,2014")
k <- read.csv("output/tables/ken_hybrid_gaps.csv") |> filter(sample != "pooled") |>
  transmute(country = "Kenya", wave = sample, group = recode(group, female = "female_mgr"), ame, p_bh)
a <- bind_rows(a, k) |> mutate(row = paste(country, "wave", wave), row = ifelse(country == "Kenya", paste("Kenya", wave), row))
grp <- c(female_mgr = "Female manager", poorest40 = "Poorest 40%", youth_mgr = "Manager under 35", remote = "Remote plot")
M <- a |> select(row, group, ame) |> pivot_wider(names_from = group, values_from = ame); rn <- M$row; M <- as.matrix(M[, names(grp)]) * 100; rownames(M) <- rn
P <- a |> select(row, group, p_bh) |> pivot_wider(names_from = group, values_from = p_bh); P <- as.matrix(P[, names(grp)]); rownames(P) <- rn
colnames(M) <- grp; ctry <- sub(" .*", "", rn)
col_fun <- colorRamp2(c(-15, 0, 15), c("#B5473A", "white", "#2C5F8A"))
ht <- Heatmap(M, name = "Gap (points)", col = col_fun, na_col = "grey90", cluster_rows = FALSE, cluster_columns = FALSE,
  row_split = factor(ctry, levels = unique(ctry)), row_title_rot = 0, row_title_gp = gpar(fontsize = 8, fontface = "bold"),
  row_labels = sub("^[A-Za-z]+ ", "", rn), row_names_gp = gpar(fontsize = 8), column_names_gp = gpar(fontsize = 8), column_names_rot = 30,
  rect_gp = gpar(col = "white", lwd = 1), width = unit(4 * 11, "mm"),
  cell_fun = function(j, i, x, y, w, h, fill) if (!is.na(M[i, j])) grid.text(sprintf("%.1f", M[i, j]), x, y,
    gp = gpar(fontsize = 8, fontface = ifelse(P[i, j] < 0.05, "bold", "plain"), col = ifelse(abs(M[i, j]) > 10, "white", "black"))),
  heatmap_legend_param = list(title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 8), at = c(-15, -10, -5, 0, 5, 10, 15)))
# Shows: Gap heatmap: rows country-waves in seven countries, columns four groups, cells adjusted gap in points; female gaps reach -12.0 in Malawi and poverty gaps are negative in most rows.
# Methods:
# 1. Average marginal effects from survey-weighted logits per country-wave (LSMS-ISA) with all four groups, main crop and log plot area; Kenya from household logits with zone effects.
# 2. Cells print the gap in percentage points; bold marks BH-adjusted p < 0.05 within each table.
# 3. Diverging colours centred on zero and capped at +-15 points; grey cells were not estimated (Kenya has no age or remoteness).
# 4. Kenya rows are survey years; LSMS-ISA rows are panel waves.
png("output/figures/figS4_gaps_heatmap.png", width = 129, height = 150, units = "mm", res = 600)
draw(ht, heatmap_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm")); dev.off()

