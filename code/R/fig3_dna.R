# Figure 3. Access gaps measured by DNA and by farmer report on the same farms.
# Run from the SOCIAL_JUSTICE folder after 04: Rscript code/R/fig3_dna.R
source("code/R/theme_paper.R"); suppressPackageStartupMessages(library(dplyr))
d <- read.csv("output/tables/dna_gaps.csv") |> filter(check == "main") |>
  mutate(grp = recode(group, poorest40 = "Poorest 40%", female_mgr = "Female plot manager", female_head = "Female household head"),
         row = factor(paste0(sample, "\n", grp), levels = rev(c("Ethiopia maize\nPoorest 40%", "Nigeria cassava\nPoorest 40%",
              "Ethiopia maize\nFemale plot manager", "Ethiopia maize\nFemale household head", "Nigeria cassava\nFemale household head"))),
         measure = factor(measure, levels = c("Farmer report", "DNA", "Self-report minus DNA"), labels = c("Farmer report", "DNA", "Report minus DNA")))
d$measure[is.na(d$measure)] <- "Farmer report"
d <- read.csv("output/tables/dna_gaps.csv") |> filter(check == "main") |>
  mutate(grp = recode(group, poorest40 = "Poorest 40%", female_mgr = "Female plot manager", female_head = "Female household head"),
         row = factor(paste0(sample, "\n", grp), levels = rev(c("Ethiopia maize\nPoorest 40%", "Nigeria cassava\nPoorest 40%",
              "Ethiopia maize\nFemale plot manager", "Ethiopia maize\nFemale household head", "Nigeria cassava\nFemale household head"))),
         measure = recode(measure, "Self-report" = "Farmer report", "Self-report minus DNA" = "Report minus DNA"))
g <- filter(d, measure != "Report minus DNA") |> mutate(measure = factor(measure, levels = c("Farmer report", "DNA")))
df <- filter(d, measure == "Report minus DNA")
print(d |> select(row, measure, estimate, lo, hi, p, p_equiv_5pt) |> mutate(across(c(estimate, lo, hi), ~round(.x * 100, 1)), across(c(p, p_equiv_5pt), ~signif(.x, 2))))
w <- tidyr::pivot_wider(g, id_cols = row, names_from = measure, values_from = estimate)
yoff <- c("Farmer report" = -0.13, DNA = 0.13)
g$y <- as.numeric(g$row) + yoff[as.character(g$measure)]
pa <- ggplot(g, aes(estimate * 100, y, colour = measure, shape = measure)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_segment(data = w, aes(x = `Farmer report` * 100, xend = DNA * 100, y = as.numeric(row) - 0.13, yend = as.numeric(row) + 0.13),
               inherit.aes = FALSE, colour = "grey55", linewidth = 0.9) +
  geom_errorbar(aes(xmin = lo * 100, xmax = hi * 100), width = 0, orientation = "y", linewidth = 0.35, alpha = 0.6) +
  geom_point(size = 2.3, fill = "white", stroke = 0.7) +
  scale_y_continuous(breaks = seq_along(levels(g$row)), labels = levels(g$row), expand = expansion(add = 0.4)) +
  scale_colour_manual(values = c(DNA = "#2C5F8A", "Farmer report" = "#E08E45"), name = NULL) +
  scale_shape_manual(values = c(DNA = 16, "Farmer report" = 21), name = NULL) +
  guides(colour = guide_legend(reverse = TRUE), shape = guide_legend(reverse = TRUE)) +
  labs(x = "Adjusted gap (percentage points)", y = NULL, tag = "a") + theme_paper() + theme(legend.position = "bottom")
rowguide <- geom_hline(yintercept = seq_along(levels(g$row)), colour = "grey90", linewidth = 0.3)
pa <- pa + rowguide
pb <- ggplot(df, aes(estimate * 100, as.numeric(row))) + rowguide +
  annotate("rect", xmin = -5, xmax = 5, ymin = -Inf, ymax = Inf, fill = "grey92") +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_errorbar(aes(xmin = lo * 100, xmax = hi * 100), width = 0, orientation = "y", linewidth = 0.45, colour = "grey30") +
  geom_point(size = 2, colour = "black") +
  scale_y_continuous(breaks = seq_along(levels(g$row)), labels = NULL, expand = expansion(add = 0.4), limits = c(0.6, length(levels(g$row)) + 0.4)) +
  labs(x = "Report minus DNA (pp)", y = NULL, tag = "b") + theme_paper() + theme(axis.ticks.y = element_blank())
pa <- pa + scale_y_continuous(breaks = seq_along(levels(g$row)), labels = levels(g$row), expand = expansion(add = 0.4), limits = c(0.6, length(levels(g$row)) + 0.4))
pc_d <- read.csv("output/tables/eth_purity_continuous.csv") |> filter(stat == "thr") |>
  mutate(level = as.numeric(level), grp = factor(lab_grp[group], levels = c("Poorest 40%", "Female manager")))
pc <- ggplot(pc_d, aes(level, estimate * 100, colour = grp, fill = grp)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_ribbon(aes(ymin = band_lo * 100, ymax = band_hi * 100), alpha = 0.12, colour = NA) +
  geom_ribbon(aes(ymin = lo * 100, ymax = hi * 100), alpha = 0.25, colour = NA) +
  geom_line(linewidth = 0.6) + geom_point(size = 1) +
  facet_wrap(~grp, nrow = 1) + scale_colour_manual(values = pal_group, guide = "none") + scale_fill_manual(values = pal_group, guide = "none") +
  scale_x_continuous(breaks = c(85, 90, 95, 99)) +
  labs(x = "Purity threshold for high-purity (%)", y = "Gap in share of plots (pp)", tag = "c") + theme_paper() + theme(strip.text = element_text(face = "plain"))
# Shows: DNA vs report: a adjusted gaps on DNA and farmer report, Ethiopia maize and Nigeria cassava; b report minus DNA, rows as in a; c Ethiopian gap against the purity threshold, 85-99%. Poverty gaps by DNA -13.8 (Ethiopia) and -4.7 (Nigeria).
# Changed: b drawn on the rows of a with row guides; c added (threshold curve with pointwise and joint bands).
# Methods:
# 1. Ethiopia: 491 ESS4 maize plots fingerprinted (IFPRI); DNA improved = purity >= 95%; manager sex and consumption from linked ESS4 records; survey weights.
# 2. Nigeria: IITA 2015 cassava survey, 1,851 households in the improved-variety roster; DNA improved = any fingerprinted plot improved; number of plots fingerprinted controlled.
# 3. Average marginal effects from logits with the other group, household size and region or state.
# 4. 95% intervals from 1,000 EA bootstrap draws; grey band in b marks the 5-point equivalence margin.
# 5. c: gap in the share of Ethiopian plots at or above each purity threshold; darker band pointwise 95%, lighter band joint 95% over all thresholds (sup-t).
fig <- (pa + pb + plot_layout(widths = c(1.5, 1))) / pc + plot_layout(heights = c(1.15, 1))
ggsave("output/figures/fig3_dna.png", fig, width = 174, height = 140, units = "mm", dpi = 600)
graphics.off()

