# Figure 2. Adjusted gaps in improved seed use by group, primary wave of each country.
# Run from the SOCIAL_JUSTICE folder after 02: Rscript code/R/fig2_gaps.R
source("code/R/theme_paper.R"); suppressPackageStartupMessages(library(dplyr))
g <- read.csv("output/tables/gaps_ame_by_country_wave.csv") |> filter(primary) |>
  mutate(group = factor(lab_grp[group], levels = lab_grp[c("female_mgr", "poorest40", "remote", "youth_mgr")]),
         country = paste0(country, " (", trimws(format(plots, big.mark = ",")), ")"), sig = ifelse(p_bh < 0.05, "BH-adjusted p < 0.05", "Not significant"))
ord <- g |> filter(group == "Female manager") |> arrange(desc(ame)) |> pull(country)
g$country <- factor(g$country, levels = ord)
print(g |> select(country, group, ame, lo, hi, p_bh) |> mutate(across(where(is.numeric), ~round(.x, 3))))
p <- ggplot(g, aes(ame * 100, country)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_errorbar(aes(xmin = lo * 100, xmax = hi * 100), width = 0, orientation = "y", linewidth = 0.4, colour = "grey35") +
  geom_point(aes(shape = sig, fill = sig), size = 1.9, stroke = 0.35) +
  scale_shape_manual(values = c("BH-adjusted p < 0.05" = 21, "Not significant" = 21), name = NULL) +
  scale_fill_manual(values = c("BH-adjusted p < 0.05" = col_sig, "Not significant" = "white"), name = NULL) +
  facet_wrap(~group, nrow = 1) + scale_y_discrete(expand = expansion(add = c(0.6, 1.3))) +
  labs(x = "Difference in share of plots with improved seed (percentage points)", y = "Country (plots)", tag = NULL) +
  theme_paper() + theme(legend.position = "bottom", strip.text = element_text(face = "plain"))
# panel letters through tags on facets
p <- p + geom_text(data = data.frame(group = factor(levels(g$group), levels = levels(g$group)), lab = letters[1:4]),
                   aes(x = -Inf, y = Inf, label = lab), hjust = -0.3, vjust = 1.2, fontface = "bold", size = 3.2, inherit.aes = FALSE)
# Changed: country labels carry plot counts; wave codes removed (primary waves given in the caption).
# Shows: Access gaps forest plot: adjusted difference in improved-seed share (points) for four groups, six countries. Largest gaps are female managers in Malawi (-12.0) and Tanzania (-8.3), remote plots in Ethiopia (-8.6).
# Methods:
# 1. Plots from the primary wave of each country (harmonised LSMS-ISA panel).
# 2. Survey-weighted logit of improved seed on the four groups, main crop and log plot area (EA clusters, strata).
# 3. Points are average marginal effects; bars are 95% confidence intervals.
# 4. Filled points remain significant after Benjamini-Hochberg correction across all country-wave-group tests.
ggsave("output/figures/fig2_gaps.png", p, width = 174, height = 70, units = "mm", dpi = 600)

