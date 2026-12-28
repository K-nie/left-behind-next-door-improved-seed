# Figure 3. Improved seed use by village, predicted use by social stratum, and what village traits explain.
# Run from the SOCIAL_JUSTICE folder after 03 and 24: Rscript code/R/fig3_where_who.R
source("code/R/theme_paper.R"); suppressPackageStartupMessages(library(dplyr))
e <- read.csv("data/processed/ea_improved_seed_6countries.csv") |> filter(plots >= 5)
m <- read.csv("output/tables/maihda_strata.csv")
ord <- e |> group_by(country) |> summarise(med = median(improved), n = n()) |> arrange(med)
print(ord); print(range(m$p_observed))
lev <- paste0(ord$country, "\n(", ord$n, ")")
A <- e |> left_join(ord, by = "country") |> transmute(x = factor(paste0(country, "\n(", n, ")"), levels = lev), y = improved * 100)
pa <- ggplot(A, aes(x, y)) +
  geom_point(position = position_jitter(width = 0.28, height = 0, seed = 2), size = 0.35, alpha = 0.45, shape = 16, colour = "grey45") +
  geom_boxplot(width = 0.45, outlier.shape = NA, fill = NA, linewidth = 0.3, colour = "black") +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0.01, 0.02))) +
  labs(x = NULL, y = "Plots with improved seed (%)", tag = "a") + theme_paper() + theme(panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.25))
lab_w <- c("Q1-2" = "poorest 40%", Q3 = "middle 20%", "Q4-5" = "richest 40%"); cap <- function(x) paste0(toupper(substr(x, 1, 1)), substring(x, 2))
B <- m |> mutate(lab = paste0(ifelse(sex == "female", "Female", "Male"), ", ", lab_w[wealth3], ", ", ifelse(age == "under35", "under 35", "35+"), ", ", place),
                 lab = factor(lab, levels = lab[order(p_observed)]), wealth = factor(cap(lab_w[wealth3]), levels = cap(lab_w)))
xmax_b <- ceiling(max(B$p_observed) * 100 / 5) * 5
pb <- ggplot(B, aes(p_observed * 100, lab)) +
  geom_segment(aes(x = 0, xend = p_observed * 100, yend = lab), linewidth = 0.3, colour = "grey75") +
  geom_point(aes(shape = sex, fill = wealth), size = 1.8, stroke = 0.3) +
  scale_shape_manual(values = c(female = 21, male = 24), labels = c(female = "Female manager", male = "Male manager"), name = NULL) +
  scale_fill_manual(values = c("Poorest 40%" = "#B5473A", "Middle 20%" = "#E6A498", "Richest 40%" = "white"), name = NULL) +
  guides(fill = guide_legend(override.aes = list(shape = 21), order = 2), shape = guide_legend(order = 1)) +
  scale_x_continuous(limits = c(0, xmax_b), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Predicted plots with improved seed (%)", y = NULL, tag = "b") +
  theme_paper(8) + theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "mm"), axis.text.y = element_text(size = 6.5))
vv <- read.csv("output/tables/village_variance.csv") |> filter(grepl("^pcv\\.", stat)) |> mutate(block = sub("^pcv\\.", "", stat)) |>
  filter(block %in% c("geography", "rainfall", "wealth", "crops", "all")) |>
  mutate(block = factor(c(geography = "Geography", rainfall = "Rainfall", wealth = "Village wealth", crops = "Crop mix", all = "All traits")[block],
                        levels = rev(c("Geography", "Rainfall", "Village wealth", "Crop mix", "All traits"))))
print(vv |> select(block, est))
pc <- ggplot(vv, aes(est * 100, block)) +
  geom_col(width = 0.55, fill = "grey45") +
  geom_text(aes(label = sprintf("%.1f", est * 100)), hjust = -0.25, size = 2.4) +
  scale_x_continuous(limits = c(0, 12), breaks = c(0, 5, 10), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Drop in village variance (%)", y = NULL, tag = "c") + theme_paper(8)
fig <- wrap_elements(full = pa) / wrap_elements(full = pb + pc + plot_layout(widths = c(1.5, 1))) + plot_layout(heights = c(1, 1.3))
# Shows: Village use and stratum predictions: a village shares by country; b predicted use for 24 strata at the plots' own EAs; c drop in village variance with each block of village traits, 9.6% for all.
# Changed: c shows the drop in village variance (log-odds scale) in place of the Shapley split, and adds crop mix.
# Methods:
# 1. a: share of plots with improved seed in each enumeration area with five or more plots, primary waves; boxes show medians and quartiles.
# 2. b: predicted use for each of 24 strata of sex, wealth, age and remoteness from the multilevel model (plots in EAs, crossed with strata), averaged over all plots with their own EA effects.
# 3. b: strata ordered by predicted use.
# 4. c: proportional drop in the EA variance of the additive multilevel model when each block of village traits, or all of them, enters as fixed effects (point estimates).
ggsave("output/figures/fig3_where_who.png", fig, width = 174, height = 165, units = "mm", dpi = 600)
graphics.off()
