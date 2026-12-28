# Figure 6. Improved seed and household food security: within-household estimates and the event study.
# Run from the SOCIAL_JUSTICE folder after 10 and 22: Rscript code/R/fig6_food.R
source("code/R/theme_paper.R"); suppressPackageStartupMessages(library(dplyr))
fs <- read.csv("output/tables/food_security_fe.csv") |> filter(term == "imp_share") |>
  mutate(lab = paste0(country, " (", trimws(format(households, big.mark = ",")), ")"), lo = est - 1.96 * se, hi = est + 1.96 * se,
         sig = factor(ifelse(p_bh < 0.05, "BH-adjusted p < 0.05", "Not significant"), levels = c("BH-adjusted p < 0.05", "Not significant")))
mk <- function(y, xl, tg) { d <- filter(fs, outcome == y); d$lab <- factor(d$lab, levels = rev(d$lab))
  ggplot(d, aes(est, lab)) + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.5, ymax = 1.5, fill = "grey94") +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", linewidth = 0.4, colour = "grey35") +
    geom_point(aes(fill = sig), shape = 21, size = 1.9, stroke = 0.35) +
    scale_fill_manual(values = c("BH-adjusted p < 0.05" = col_sig, "Not significant" = "white"), name = NULL, limits = c("BH-adjusted p < 0.05", "Not significant"), drop = FALSE) +
    labs(x = xl, y = NULL, tag = tg) + theme_paper() + theme(legend.position = "bottom") }
pa <- mk("HDDS", "Dietary diversity (food groups)", "a")
pb <- mk("log_pc_cons", "Log per-capita consumption", "b") + guides(fill = "none")
es <- read.csv("output/tables/event_study_hdds.csv") |> filter(!is.na(est), !(panel == "Pooled" & l != 0)) |>
  mutate(panel = factor(ifelse(panel == "Pooled", "Pooled, three panels", panel), levels = c("Pooled, three panels", "Ethiopia 2011-2015", "Nigeria", "Tanzania")), lw = factor(l))
print(es |> select(panel, l, est, lo, hi, switchers) |> mutate(across(c(est, lo, hi), ~round(.x, 2))))
pc <- ggplot(es, aes(l, est, colour = panel, shape = panel)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") + geom_vline(xintercept = -0.5, linetype = "dashed", linewidth = 0.3, colour = "grey55") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.4, position = position_dodge(0.5)) +
  geom_point(size = 1.9, fill = "white", stroke = 0.4, position = position_dodge(0.5)) +
  scale_colour_manual(values = c("Pooled, three panels" = "black", "Ethiopia 2011-2015" = "#2C5F8A", Nigeria = "#4D9221", Tanzania = "#E08E45"), name = NULL) +
  scale_shape_manual(values = c("Pooled, three panels" = 16, "Ethiopia 2011-2015" = 21, Nigeria = 22, Tanzania = 24), name = NULL) +
  scale_x_continuous(breaks = -1:1) +
  labs(x = "Survey waves since first use of improved seed", y = "Change in food groups", tag = "c") + theme_paper() +
  theme(legend.position = "right", panel.grid.major.x = element_blank())
fig <- (pa + pb + plot_layout(guides = "collect") & theme(legend.position = "bottom")) / (plot_spacer() + pc + plot_spacer() + plot_layout(widths = c(0.15, 1, 0.15))) + plot_layout(heights = c(1, 0.9))
# Shows: Diet and seed: a, b household-FE effects of improved seed share on dietary diversity (pooled +0.38, BH p < 0.001) and log consumption (pooled +0.05, ns); c event study, pooled first-use change +0.11 (-0.10 to 0.32), Nigeria placebo +0.38.
# Changed: c pooled series named as the three panels it covers (Malawi has two waves of diet data, so no event study);
# earlier: c below a and b; pooled event-study points only at first use (waves -1 and 1 come from Nigeria alone).
# Methods:
# 1. Households observed in two or more waves (Ethiopia, Malawi, Nigeria, Tanzania; harmonised LSMS-ISA panel); Malawi has no consumption aggregate.
# 2. a, b: area-weighted share of plots under improved seed, household and region-by-wave fixed effects, household size and log farm area; 95% intervals from EA-clustered errors; BH within each outcome.
# 3. c: de Chaisemartin-D'Haultfoeuille estimator for households switching into improved seed, against households not yet treated; wave -1 is a placebo.
# 4. c: normal 95% intervals from 500 bootstrap draws of baseline EAs; Ethiopia and Tanzania have only the first-use wave.
ggsave("output/figures/fig6_food.png", fig, width = 174, height = 140, units = "mm", dpi = 600)
graphics.off()
