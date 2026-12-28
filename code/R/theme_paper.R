# Shared figure theme for the paper. Sourced by the fig*.R scripts.
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
theme_paper <- function(base = 9) theme_classic(base_size = base) +
  theme(axis.text = element_text(colour = "black", size = base - 1), axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3), strip.background = element_blank(),
        strip.text = element_text(size = base, hjust = 0), legend.title = element_text(size = base - 1),
        legend.text = element_text(size = base - 1), legend.key.size = unit(3.5, "mm"),
        plot.tag = element_text(face = "bold", size = base + 1), panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.25))
lab_grp <- c(poorest40 = "Poorest 40%", female_mgr = "Female manager", youth_mgr = "Manager under 35", remote = "Remote plot",
             female_head = "Female head")

# One palette across figures: blue is kept for DNA; groups have fixed colours; filled black = BH-adjusted p < 0.05.
pal_group <- c("Poorest 40%" = "#B5473A", "Female manager" = "#7B3294", "Female head" = "#7B3294", "Manager under 35" = "#E08E45", "Remote plot" = "#4D9221", Rest = "#8C8C8C", "Male manager" = "#8C8C8C")
pal_measure <- c(DNA = "#2C5F8A", "Farmer report" = "#E08E45")
col_sig <- "black"
