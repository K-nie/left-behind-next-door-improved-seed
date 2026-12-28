# Figure S7. Access gaps for maize (seed) against cassava (cuttings), Nigeria Wave 4.
# Run from the SOCIAL_JUSTICE folder after 06: Rscript code/R/figS7_crops.R
source("code/R/theme_paper.R"); suppressPackageStartupMessages({library(dplyr); library(tidyr)})
c5 <- read.csv("output/tables/gaps_maize_vs_cassava.csv") |>
  mutate(group = factor(lab_grp[group], levels = rev(lab_grp[c("female_mgr", "poorest40", "remote", "youth_mgr")])), excl = diff_lo > 0 | diff_hi < 0)
long <- c5 |> select(group, Maize = gap_maize, Cassava = gap_cassava) |> pivot_longer(-group, names_to = "crop", values_to = "gap")
pa <- ggplot(long, aes(gap * 100, group)) + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_line(aes(group = group), colour = "grey70", linewidth = 0.5) + geom_point(aes(colour = crop, shape = crop), size = 2) +
  scale_colour_manual(values = c(Maize = "#C9A227", Cassava = "#5B3A8C"), name = NULL) + scale_shape_manual(values = c(Maize = 16, Cassava = 17), name = NULL) +
  labs(x = "Adjusted gap (percentage points)", y = NULL, tag = "a") + theme_paper() + theme(legend.position = "bottom")
pb <- ggplot(c5, aes(diff * 100, group)) + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_errorbar(aes(xmin = diff_lo * 100, xmax = diff_hi * 100), width = 0, orientation = "y", linewidth = 0.4, colour = "grey35") +
  geom_point(aes(fill = excl), shape = 21, size = 1.9, stroke = 0.35) +
  scale_fill_manual(values = c(`TRUE` = "black", `FALSE` = "white"), labels = c(`TRUE` = "Interval excludes 0", `FALSE` = "Interval includes 0"), name = NULL) +
  labs(x = "Cassava minus maize (percentage points)", y = NULL, tag = "b") + theme_paper() + theme(legend.position = "bottom", axis.text.y = element_blank())
# Shows: Nigeria W4: gaps for maize and cassava by group (a) and cassava minus maize with 95% interval (b). Remote difference +21.2; others include zero.
# Methods:
# 1. Maize and cassava plot-crops with improved status, Nigeria Wave 4 (only country with 300+ of each).
# 2. Weighted logit per crop with the four groups and log plot area; average marginal effects.
# 3. b: difference with 95% interval from 500 EA bootstrap draws within strata.
fig <- pa + pb
ggsave("output/figures/figS7_crops.png", fig, width = 174, height = 60, units = "mm", dpi = 600)

