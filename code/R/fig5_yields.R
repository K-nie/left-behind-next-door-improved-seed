# Figure 5. Maize yields in Ethiopia by DNA status: data, estimates from four designs, and sensitivity to hidden confounding.
# Run from the SOCIAL_JUSTICE folder after 04, 07 and 23: Rscript code/R/fig5_yields.R
source("code/R/theme_paper.R"); suppressPackageStartupMessages({library(dplyr); library(ggsignif)})
e <- readRDS("data/processed/dna_linked.rds")$eth |> filter(yield_kg_ha > 0, !is.na(poorest40)) |>
  mutate(dna = factor(ifelse(dna95 == 1, "High-purity", "Lower-purity"), levels = c("Lower-purity", "High-purity")),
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
  labs(x = "Maize purity by DNA (high-purity ≥ 95%)", y = "Crop-cut yield (kg/ha, log scale)", tag = "a") +
  theme_paper() + theme(legend.position = "bottom", panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.25))
g <- read.csv("output/tables/eth_yield_gain.csv"); a <- read.csv("output/tables/eth_yield_aipw.csv")
ea <- read.csv("output/tables/natural_units_components.csv") |> filter(quantity == "gain_ea")
dfr <- c(A = 61, B = 55)
L <- bind_rows(
  g |> transmute(lab = ifelse(model == "A", "Zone fixed effects", "Zone fixed effects + inputs"), est, lo = est - qt(0.975, dfr[model]) * se, hi = est + qt(0.975, dfr[model]) * se, kind = "Regression"),
  ea |> transmute(lab = "EA fixed effects", est = estimate, lo, hi, kind = "Regression"),
  a |> filter(estimand %in% c("ATE", "ATT", "ATE_poor", "ATE_rest")) |>
    transmute(lab = c(ATE = "Doubly robust, all plots", ATT = "Doubly robust, improved plots", ATE_poor = "Doubly robust, poorest 40%", ATE_rest = "Doubly robust, rest")[estimand], est, lo, hi, kind = "Doubly robust")) |>
  mutate(lab = factor(lab, levels = rev(lab)))
print(L)
pb <- ggplot(L, aes(est, lab)) + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", linewidth = 0.4, colour = "grey30") +
  geom_point(aes(shape = kind), size = 2, fill = "black", stroke = 0.4) + scale_shape_manual(values = c(Regression = 21, "Doubly robust" = 24), name = NULL) +
  labs(x = "Log-yield gain, high-purity", y = NULL, tag = "b") + theme_paper() + theme(legend.position = "bottom")
sv <- read.csv("output/tables/eth_yield_sensitivity.csv"); bm <- read.csv("output/tables/eth_yield_sensitivity_benchmarks.csv")
se <- sv$estimate / sv$t_clustered; dfv <- sv$df
adj <- function(r2d, r2y) sv$estimate - se * sqrt(dfv) * sqrt(r2y * r2d / (1 - r2d))
adj_t <- function(r2d, r2y) adj(r2d, r2y) / (se * sqrt((1 - r2y) / (1 - r2d)) * sqrt(dfv / (dfv - 1)))
G <- expand.grid(r2d = seq(0, 0.16, length.out = 321), r2y = seq(0, 0.16, length.out = 321)); G$z <- adj(G$r2d, G$r2y); G$tz <- adj_t(G$r2d, G$r2y)
tcrit <- qt(0.975, dfv - 1)
lv <- c(0.2, 0.1, 0)
pos <- data.frame(lev = lv, r2d = 0.155) |> mutate(r2y = ((sv$estimate - lev) / (se * sqrt(dfv)))^2 * (1 - r2d) / r2d) |> filter(r2y < 0.16)
bl <- bm |> mutate(lab = c(chem = "Chemical fertiliser", org = "Organic fertiliser", irrigated_field = "Irrigation", soilq_good = "Good soil",
                              log_land = "Plot area (log)", ext = "Extension", poorest40 = "Poorest 40%", female_mgr = "Female manager")[covariate])
print(pos); print(adj(bl$R2_d, bl$R2_y))
zx <- 0.036; zy <- 0.012
lb <- data.frame(covariate = c("chem", "poorest40", "soilq_good", "irrigated_field", "female_mgr", "ext", "org"),
                 tx = c(0.0313, 0.0237, 0.0026, 0.0073, 0.0118, 0.0110, 0.0012), ty = c(0.0070, 0.0090, 0.0078, 0.0030, 0.0021, 0.0004, 0.0010),
                 hj = c(1, 0.5, 0, 0, 0, 0, 0)) |> left_join(bl, by = "covariate")
pc <- ggplot(G, aes(r2d, r2y)) +
  geom_contour(aes(z = z), breaks = setdiff(lv, 0), colour = "grey55", linewidth = 0.3) +
  geom_contour(aes(z = z), breaks = 0, colour = "#B5473A", linewidth = 0.6) +
  geom_contour(aes(z = tz), breaks = tcrit, colour = "#B5473A", linewidth = 0.45, linetype = "dashed") +
  geom_text(data = pos, aes(label = sprintf("%.1f", lev)), size = 2.5, nudge_y = 0.006, colour = ifelse(pos$lev == 0, "#B5473A", "grey35")) +
  geom_point(data = bl, aes(R2_d, R2_y), size = 1.4) +
  annotate("text", x = bl$R2_d[bl$covariate == "log_land"] + 0.004, y = bl$R2_y[bl$covariate == "log_land"], label = "Plot area (log)", size = 2.3, hjust = 0) +
  annotate("rect", xmin = 0, xmax = zx, ymin = 0, ymax = zy, fill = NA, colour = "grey30", linewidth = 0.3, linetype = "dotted") +
  coord_cartesian(xlim = c(0, 0.16), ylim = c(0, 0.16), expand = FALSE) +
  labs(x = expression("Confounder partial " * R^2 * " with DNA status"), y = expression("Confounder partial " * R^2 * " with log yield"), tag = "c") + theme_paper() + theme(panel.grid.major.x = element_blank())
pd <- ggplot(G[G$r2d <= zx * 1.01 & G$r2y <= zy * 1.01, ], aes(r2d, r2y)) +
  geom_contour(aes(z = z), breaks = setdiff(lv, 0), colour = "grey55", linewidth = 0.3) +
  geom_contour(aes(z = tz), breaks = tcrit, colour = "#B5473A", linewidth = 0.45, linetype = "dashed") +
  geom_point(data = bl[bl$covariate != "log_land", ], aes(R2_d, R2_y), size = 1.4) +
  geom_text(data = lb, aes(tx, ty, label = lab, hjust = hj), size = 2.3) +
  coord_cartesian(xlim = c(0, zx), ylim = c(0, zy), expand = FALSE) +
  labs(x = expression("Confounder partial " * R^2 * " with DNA status"), y = expression("Confounder partial " * R^2 * " with log yield"), tag = "d") + theme_paper() + theme(panel.grid.major.x = element_blank())
# Shows: Ethiopia yields: a crop-cut yield by DNA status and wealth with rank-test p-values; b gains from zone FE (0.27, 0.24), EA FE (0.14) and doubly robust designs (0.28 all, 0.17 improved, 0.42 poorest 40%, 0.20 rest); c bias-adjusted gain contours; d zoom of the dotted box with seven covariates labelled.
# Changed: b axis title shortened; Organic fertiliser label moved next to its point. Earlier: labels in d placed next to their points; DNA status named high-purity and lower-purity. Earlier: b adds the EA fixed-effects gain; c adds the contour where the gain loses 5% significance and labels all eight measured covariates (seven in the zoom panel d).
# Methods:
# 1. 489 fingerprinted ESS4 maize plots with yield > 0; yields in kg/ha; improved = DNA purity >= 95%.
# 2. a: half violins, boxes (median, quartiles) and plots; brackets give BH-adjusted design-based Wilcoxon p-values (EA clusters, weights).
# 3. b: circles, survey-weighted regressions of log yield on DNA status with zone fixed effects, without and with input controls; t intervals with the design's degrees of freedom.
# 4. b: triangles, augmented inverse probability weighting with overlap trimming (0.05-0.95), 95% intervals from 1,000 EA bootstrap draws.
# 5. b: EA fixed effects by weighted within-EA demeaning, 95% interval from 2,000 EA bootstrap draws.
# 6. c: Cinelli-Hazlett omitted-variable bias contours of the gain in the regression with inputs, EA-clustered standard error; solid red line = no gain; dashed red line = gain no longer significant at 5%; points = observed partial R2 of all measured covariates.
fig <- (pa + pb + plot_layout(widths = c(1, 1))) / (pc + pd + plot_layout(widths = c(1, 1))) + plot_layout(heights = c(1, 1))
ggsave("output/figures/fig5_yields.png", fig, width = 174, height = 160, units = "mm", dpi = 600)
graphics.off()
