# Figure 3. Gaps in improved variety use measured by DNA and by farmer report on the same farms, by sample and pooled.
# Run from the SOCIAL_JUSTICE folder after 04, 04c and 37: Rscript code/R/fig3_dna_pooled.R
source("code/R/theme_paper.R"); suppressPackageStartupMessages(library(dplyr))
m <- read.csv("output/tables/dna_gaps.csv") |> filter(check == "main", group %in% c("poorest40", "female_mgr", "female_head")) |>
  filter(!(sample == "Ethiopia maize" & group == "female_head")) |> select(sample, group, measure, estimate, lo, hi)
b <- read.csv("output/tables/eth_dna_three_crops_gaps.csv") |> filter(check == "main", sample != "Ethiopia maize") |>
  select(sample, group, measure, estimate, lo, hi)
p <- read.csv("output/tables/dna_pooled.csv") |> filter(spec == "main") |> transmute(sample = "Pooled", group, measure, estimate = fe, lo = fe_lo, hi = fe_hi)
d <- bind_rows(m, b) |> mutate(group = recode(group, poorest40 = "poor", female_mgr = "female", female_head = "female")) |> bind_rows(p) |>
  mutate(grp = factor(recode(group, poor = "Poorest 40%", female = "Women"), levels = c("Poorest 40%", "Women")),
         sample = recode(sample, "Ethiopia three crops" = "Ethiopia, three crops", "Pooled" = "Pooled, Ethiopia and Nigeria",
                         "Ethiopia maize" = "Ethiopia maize", "Ethiopia barley" = "Ethiopia barley", "Ethiopia sorghum" = "Ethiopia sorghum"),
         measure = recode(measure, "Self-report" = "Farmer report", "Self-report minus DNA" = "Report minus DNA"))
lev <- c("Ethiopia maize", "Ethiopia barley", "Ethiopia sorghum", "Ethiopia, three crops", "Nigeria cassava", "Pooled, Ethiopia and Nigeria")
d$row <- factor(d$sample, levels = rev(lev)); d$pooled <- d$sample == "Pooled, Ethiopia and Nigeria"
g <- filter(d, measure != "Report minus DNA") |> mutate(measure = factor(measure, levels = c("Farmer report", "DNA")))
g$y <- as.numeric(g$row) + c("Farmer report" = -0.15, DNA = 0.15)[as.character(g$measure)]
df <- filter(d, measure == "Report minus DNA")
print(d |> select(grp, row, measure, estimate, lo, hi) |> mutate(across(c(estimate, lo, hi), ~ round(.x * 100, 1))) |> arrange(grp, row, measure), row.names = FALSE)
shade <- data.frame(ymin = 0.5, ymax = 1.5)
pa <- ggplot(g, aes(estimate * 100, y, colour = measure)) +
  geom_rect(data = shade, aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = "grey94") +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_errorbar(aes(xmin = lo * 100, xmax = hi * 100), width = 0, orientation = "y", linewidth = 0.4) +
  geom_point(aes(shape = interaction(measure, pooled)), size = 2.1, fill = "white", stroke = 0.7) +
  facet_wrap(~grp, nrow = 1) +
  scale_y_continuous(breaks = seq_along(levels(d$row)), labels = levels(d$row), expand = expansion(add = 0.1)) +
  scale_colour_manual(values = pal_measure, guide = "none") +
  scale_shape_manual(values = c("DNA.FALSE" = 16, "Farmer report.FALSE" = 21, "DNA.TRUE" = 18, "Farmer report.TRUE" = 23),
                     breaks = c("DNA.FALSE", "Farmer report.FALSE", "DNA.TRUE", "Farmer report.TRUE"),
                     labels = c("DNA, one sample", "Farmer report, one sample", "DNA, pooled", "Farmer report, pooled"), name = NULL,
                     guide = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(colour = unname(pal_measure[c("DNA", "Farmer report", "DNA", "Farmer report")]), size = 2.3, linetype = 0))) +
  labs(x = "Adjusted gap (percentage points)", y = NULL, tag = "a") + theme_paper() + theme(legend.position = "bottom")
pb <- ggplot(df, aes(estimate * 100, as.numeric(row))) +
  geom_rect(data = shade, aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = "grey94") +
  annotate("rect", xmin = -5, xmax = 5, ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.5) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_errorbar(aes(xmin = lo * 100, xmax = hi * 100), width = 0, orientation = "y", linewidth = 0.45, colour = "grey25") +
  geom_point(aes(shape = pooled), size = 2.1, colour = "black") +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 18), breaks = c("FALSE", "TRUE"), labels = c("One sample", "Pooled"), name = NULL,
                     guide = guide_legend(nrow = 1, override.aes = list(size = 2.3))) +
  facet_wrap(~grp, nrow = 1) +
  scale_y_continuous(breaks = seq_along(levels(d$row)), labels = levels(d$row), expand = expansion(add = 0.1)) +
  labs(x = "Farmer report minus DNA (percentage points)", y = NULL, tag = "b") + theme_paper() + theme(legend.position = "bottom")
# Shows: DNA against farmer report: a adjusted gaps for the poorest 40% and women by DNA and report, five samples and their pooled estimate; b report minus DNA. Pooled DNA poverty gap -5.1 pp (-8.6 to -1.6); pooled gender gap 0.7 pp (-3.8 to 5.2).
# Changed: legends now key the pooled diamonds (one sample against pooled) in a and b; pooled rows show the main pool only (the checks are in Table S43b).
# Methods:
# 1. Ethiopia: ESS 2018/19 crop-cut samples fingerprinted against released varieties; maize 491 plots (IFPRI linkage), barley 250, sorghum 364, and the three crops together (1,105 plots, crop fixed effects); DNA improved = a released variety at purity >= 95%.
# 2. Nigeria: IITA 2015 cassava survey, 1,851 roster households; DNA improved = any fingerprinted plot matched to an improved clone.
# 3. Gaps are average marginal effects from logits with the other group, household size and region or state; women are plot managers in Ethiopia and household heads in Nigeria.
# 4. Intervals are 95% from 1,000 EA bootstrap draws; pooled rows (diamonds, shaded) are inverse-variance averages of the Ethiopian three-crop and Nigerian estimates, keyed in the legends.
# 5. The grey band in b marks +/-5 percentage points.
fig <- pa / pb + plot_layout(heights = c(1, 1))
ggsave("output/figures/fig3_dna_pooled.png", fig, width = 174, height = 150, units = "mm", dpi = 600)
graphics.off()
