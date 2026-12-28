# Figure 4. Crop-cut maize yields by DNA status and wealth, Ethiopia.
# Run from the SOCIAL_JUSTICE folder after 04 and 07: Rscript code/R/fig4_yields.R
source("code/R/theme_paper.R"); suppressPackageStartupMessages({library(dplyr); library(ggsignif)})
e <- readRDS("data/processed/dna_linked.rds")$eth |> filter(yield_kg_ha > 0, !is.na(poorest40)) |>
  mutate(dna = factor(ifelse(dna95 == 1, "Improved", "Not improved"), levels = c("Not improved", "Improved")),
         wealth = factor(ifelse(poorest40 == 1, "Poorest 40%", "Rest"), levels = c("Poorest 40%", "Rest")))
wt_bh <- read.csv("output/tables/eth_yield_ranktests.csv")$p_bh; names(wt_bh) <- c("ni", "im", "dn"); print(signif(wt_bh, 3))
fmt <- function(p) sapply(p, function(q) if (q < 0.001) "p < 0.001" else if (q < 0.01) sprintf("p = %.3f", q) else sprintf("p = %.2f", q))
e <- e |> mutate(pos = as.numeric(dna) * 2 - 2 + as.numeric(wealth))   # 1 NI-poor, 2 NI-rest, 3 Im-poor, 4 Im-rest   # 1 NI-poor, 2 NI-rest, 3 Im-poor, 4 Im-rest
top <- log10(max(e$yield_kg_ha))
sig <- data.frame(xmin = c(1, 3, 1.5), xmax = c(2, 4, 3.5), y = c(top + 0.08, top + 0.08, top + 0.28), lab = fmt(wt_bh), id = 1:3)
gcol <- pal_group[c("Poorest 40%", "Rest")]
pa <- ggplot(e, aes(pos, yield_kg_ha, fill = wealth, colour = wealth)) +
  gghalves::geom_half_violin(aes(group = pos), side = "r", position = position_nudge(x = 0.08), width = 0.8, linewidth = 0.25, alpha = 0.45, colour = NA) +
  geom_boxplot(aes(group = pos), width = 0.12, outlier.shape = NA, linewidth = 0.3, fill = "white", colour = "grey20") +
  geom_point(position = position_jitter(width = 0.06, height = 0, seed = 1), size = 0.3, alpha = 0.35, shape = 16,
             aes(x = pos - 0.2)) +
  geom_signif(data = sig, aes(xmin = xmin, xmax = xmax, annotations = lab, y_position = y, group = id), manual = TRUE, inherit.aes = FALSE,
              textsize = 2.85, tip_length = 0.01, size = 0.3, vjust = -0.3) +
  scale_x_continuous(breaks = c(1.5, 3.5), labels = levels(e$dna), expand = expansion(add = 0.35)) +
  scale_y_log10(labels = scales::label_number(big.mark = ","), expand = expansion(mult = c(0.03, 0.12))) +
  scale_fill_manual(values = gcol, name = NULL) + scale_colour_manual(values = gcol, guide = "none") +
  labs(x = "Maize variety status (DNA, purity ≥ 95%)", y = "Crop-cut yield (kg/ha, log scale)", tag = "a") +
  theme_paper() + theme(legend.position = "bottom", panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.25))
co <- read.csv("output/tables/eth_yield_model.csv") |> filter(model == "A no input controls")
k <- co |> filter(term %in% c("vclassimproved OPV", "vclasshybrid", "dna95:poorest40", "dna95:female_mgr")) |>
  mutate(lab = recode(term, "vclassimproved OPV" = "Improved OPV", vclasshybrid = "Hybrid", "dna95:poorest40" = "Improved x poorest 40%", "dna95:female_mgr" = "Improved x female manager"),
         lab = factor(lab, levels = rev(c("Improved OPV", "Hybrid", "Improved x poorest 40%", "Improved x female manager"))),
         Estimate = est, lo = est - qt(0.975, df_resid) * se, hi = est + qt(0.975, df_resid) * se)
pb <- ggplot(k, aes(Estimate, lab)) +
  annotate("rect", xmin = -0.1, xmax = Inf, ymin = 0.5, ymax = 2.5, fill = "grey92") +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", linewidth = 0.4, colour = "grey30") + geom_point(size = 2) +
  labs(x = "Effect on log yield", y = NULL, tag = "b") + theme_paper()
# Shows: Ethiopia yields: a crop-cut yield by DNA status and wealth with design-based rank-test p-values; b variety-class and interaction coefficients. Improved vs not p = 0.002; poor-rest p = 0.69 in both DNA groups.
# Changed: rank tests design-based (svyranktest); b uses one variety-class variable (local, improved OPV, hybrid) and shades the non-inferiority region above -0.10.
# Methods:
# 1. 489 fingerprinted ESS4 maize plots with yield > 0; yields converted from kg/acre to kg/ha; improved = purity >= 95%.
# 2. a: half violins, boxes (median, quartiles) and plots; brackets give BH-adjusted design-based Wilcoxon p-values (EA clusters, weights).
# 3. b: survey-weighted regression of log yield with zone fixed effects, no input controls; 95% intervals with the design's degrees of freedom.
# 4. b: variety classes are against local or degraded seed; the shaded region behind the interactions marks values above -0.10 log points, the non-inferiority margin.
fig <- pa + pb + plot_layout(widths = c(1, 1))
ggsave("output/figures/fig4_yields.png", fig, width = 174, height = 80, units = "mm", dpi = 600)

