# Figure S15 (Figure 4 in earlier drafts). Yield gains from improved seed within households, by estimator, country and group.
# Run from the SOCIAL_JUSTICE folder after 36: Rscript code/R/fig4_yield_panel.R
source("code/R/theme_paper.R"); suppressPackageStartupMessages(library(dplyr))
fe <- read.csv("output/tables/yield_panel_twfe.csv"); cs <- read.csv("output/tables/yield_panel_crosssection.csv")
dm <- read.csv("output/tables/yield_panel_didm.csv"); gd <- read.csv("output/tables/yield_panel_didm_groupdiff.csv")
ctry <- c("Pooled", "Ethiopia", "Malawi", "Mali", "Nigeria", "Tanzania")
labs_est <- c("Across households", "Same household and crop", "Switchers only")
a <- bind_rows(
  cs |> filter(term == "D") |> transmute(country, est = est, lo = est - 1.96 * se, hi = est + 1.96 * se, model = "Across households"),
  fe |> filter(model == "main", term == "D") |> transmute(country, est = est, lo = est - 1.96 * se, hi = est + 1.96 * se, model = "Same household and crop"),
  dm |> filter(group == "All") |> transmute(country = sample, est, lo, hi, model = "Switchers only"))
a <- a |> mutate(model = factor(model, levels = labs_est), row = factor(country, levels = rev(ctry)), y = as.numeric(row) + c(0.22, 0, -0.22)[as.integer(model)])
nsw <- dm |> filter(group == "All") |> transmute(country = sample, n = switchers)
ylab_a <- sapply(rev(ctry), function(c) sprintf("%s (%s)", c, format(nsw$n[nsw$country == c], big.mark = ",")))
pal_est <- c("Across households" = "#8C8C8C", "Same household and crop" = "#2C5F8A", "Switchers only" = "#E08E45")
pa <- ggplot(a, aes(est, y, colour = model)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 5.5, ymax = 6.5, fill = "grey94") +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", linewidth = 0.4) + geom_point(size = 1.9) +
  scale_y_continuous(breaks = 1:6, labels = ylab_a, expand = expansion(add = 0.2)) +
  scale_colour_manual(values = pal_est, name = NULL) + coord_cartesian(xlim = c(-1.2, 1.2)) +
  labs(x = "Gain in log yield", y = NULL, tag = "a") + theme_paper() + theme(legend.position = "bottom", legend.direction = "vertical")
b <- bind_rows(
  fe |> filter(model == "interact", term %in% c("Dfem", "Dpoor"), country == "Pooled") |>
    transmute(contrast = ifelse(term == "Dfem", "Women's units", "Poorest 40%"), est, lo = est - 1.96 * se, hi = est + 1.96 * se, model = "Same household and crop"),
  fe |> filter(model == "inputs", term %in% c("Dfem", "Dpoor"), country == "Pooled") |>
    transmute(contrast = ifelse(term == "Dfem", "Women's units", "Poorest 40%"), est, lo = est - 1.96 * se, hi = est + 1.96 * se, model = "With fertiliser and irrigation"),
  gd |> transmute(contrast = ifelse(grepl("^Female", contrast), "Women's units", "Poorest 40%"), est, lo, hi, model = "Switchers only")) |>
  mutate(model = factor(model, levels = c("Same household and crop", "With fertiliser and irrigation", "Switchers only")),
         row = factor(contrast, levels = c("Poorest 40%", "Women's units")), y = as.numeric(row) + c(0.2, 0, -0.2)[as.integer(model)])
nf <- dm$switchers[dm$sample == "Pooled" & dm$group == "Female"]; np <- dm$switchers[dm$sample == "Pooled" & dm$group == "Poor"]
ylab_b <- c(sprintf("Poorest 40%% (%s)", format(np, big.mark = ",")), sprintf("Women's units (%s)", nf))
pb <- ggplot(b, aes(est, y, colour = model)) + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", linewidth = 0.4) + geom_point(size = 1.9) +
  scale_y_continuous(breaks = 1:2, labels = ylab_b, expand = expansion(add = 0.4)) +
  scale_colour_manual(values = c(pal_est[2:3], "With fertiliser and irrigation" = "#6BAED6")[c("Same household and crop", "With fertiliser and irrigation", "Switchers only")], name = NULL) +
  labs(x = "Difference in gain (log yield)", y = NULL, tag = "b") + theme_paper() + theme(legend.position = "bottom", legend.direction = "vertical")
print(a |> select(country, model, est, lo, hi) |> mutate(across(where(is.numeric), ~ round(.x, 2))), row.names = FALSE)
print(b |> select(contrast, model, est, lo, hi) |> mutate(across(where(is.numeric), ~ round(.x, 2))), row.names = FALSE)
# Changed: rows in b name the group only (the comparison group differs by estimator and is given in the legend of Fig. S15).
# Shows: Yield gains from improved seed: a gain in log yield by country and estimator; b difference in gain for women and the poorest 40%. Pooled gain 0.38 across households, 0.14 within household-crop, 0.05 switchers only; women minus men -0.23 within household-crop, -0.09 switchers only.
# Methods:
# 1. LSMS-ISA plots of Ethiopia, Malawi, Mali, Nigeria and Tanzania with positive yield, pooled to household x crop x wave (area-weighted yield, kg/ha).
# 2. Improved = at least half the crop's area under improved seed; women = every plot of the crop managed by women; poorest 40% fixed in the household's first wave.
# 3. Across households: region-by-wave fixed effects; same household and crop: household-by-crop and region-by-wave fixed effects, log area; b adds the two interactions, and fertiliser and irrigation in one model.
# 4. Switchers only: joiners and leavers between consecutive waves against units that keep their status, weighted by switcher counts (de Chaisemartin and D'Haultfoeuille 2020).
# 5. Numbers in parentheses are switches between consecutive waves (a: all, by country; b: in the poorest 40% and in women's units).
# 6. Intervals are 95%, from EA-clustered errors or from 500 bootstrap draws of baseline EAs (switchers only); the x axis of a is cut at +/-1.2.
fig <- (pa | pb) + plot_layout(widths = c(1.25, 1))
ggsave("output/figures/fig4_yield_panel.png", fig, width = 174, height = 105, units = "mm", dpi = 600)
graphics.off()
