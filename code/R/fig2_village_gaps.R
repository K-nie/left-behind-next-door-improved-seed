# Figure 2. Gaps in improved seed use within countries and within villages, by group and country, primary waves.
# Run from the SOCIAL_JUSTICE folder after 20: Rscript code/R/fig2_village_gaps.R
source("code/R/theme_paper.R"); suppressPackageStartupMessages({library(dplyr); library(tidyr)})
w <- read.csv("output/tables/within_village_gaps.csv") |>
  filter(sample %in% c("Pooled", "Pooled without Malawi and Tanzania", "Ethiopia", "Malawi", "Mali", "Niger", "Nigeria", "Tanzania")) |>
  mutate(sample = ifelse(sample == "Pooled without Malawi and Tanzania", "Pooled without\nMalawi, Tanzania", sample))
lab_n <- w |> distinct(sample, plots) |> mutate(lab = paste0(sample, " (", trimws(format(plots, big.mark = ",")), ")"))
d <- w |> left_join(select(lab_n, sample, lab), by = "sample") |>
  select(lab, sample, group, total, total_lo, total_hi, within, within_lo, within_hi) |>
  pivot_longer(c(total, within), names_to = "model", values_to = "est") |>
  mutate(lo = ifelse(model == "total", total_lo, within_lo), hi = ifelse(model == "total", total_hi, within_hi),
         model = factor(ifelse(model == "total", "Within country", "Within village"), levels = c("Within country", "Within village")),
         group = factor(lab_grp[group], levels = lab_grp[c("female_mgr", "poorest40", "remote", "youth_mgr")])) |>
  filter(!is.na(est), !(group == "Remote plot" & model == "Within village"))
ord <- w |> filter(group == "female_mgr", !grepl("^Pooled", sample)) |> arrange(desc(total)) |> pull(sample)
d$lab <- factor(d$lab, levels = c(lab_n$lab[lab_n$sample == "Pooled"], lab_n$lab[lab_n$sample == "Pooled without\nMalawi, Tanzania"], lab_n$lab[match(ord, lab_n$sample)]))
print(d |> filter(sample == "Pooled") |> select(group, model, est, lo, hi) |> mutate(across(where(is.numeric), ~round(.x * 100, 1))))
dodge <- position_dodge(width = 0.55)
p <- ggplot(d, aes(est * 100, lab, group = model)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = nlevels(d$lab) - 1.5, ymax = nlevels(d$lab) + 0.5, fill = "grey94") +
  geom_errorbar(aes(xmin = lo * 100, xmax = hi * 100), width = 0, orientation = "y", linewidth = 0.4, colour = "grey35", position = dodge) +
  geom_point(aes(fill = model), shape = 21, size = 1.8, stroke = 0.35, position = dodge) +
  scale_fill_manual(values = c("Within country" = "white", "Within village" = "black"), name = NULL) +
  facet_wrap(~group, nrow = 1, labeller = as_labeller(setNames(paste0("bold(", letters[1:4], ")~~'", levels(d$group), "'"), levels(d$group)), label_parsed)) + scale_y_discrete(limits = rev) +
  labs(x = "Difference in share of plots with improved seed (percentage points)", y = NULL) +
  theme_paper() + theme(legend.position = "bottom", strip.text = element_text(face = "plain", size = 7.5))
# Shows: Gap forest plot: a female manager, b poorest 40%, c remote plot, d manager under 35; pooled, pooled without Malawi and Tanzania, and six countries; open = within country, filled = within village.
# Changed: moved households left out; pooled row without Malawi and Tanzania added; panel letters moved into the strips, outside the plotting area.
# Methods:
# 1. Plots from the primary wave of each country (harmonised LSMS-ISA panel); plots more than 5 km from their EA's main point (moved households) left out.
# 2. Weighted linear probability models of improved seed on the four groups, main crop and log plot area.
# 3. Open points: country fixed effects; filled points: enumeration-area fixed effects, by weighted demeaning.
# 4. Lines are 95% intervals from 200 bootstrap draws of EAs within countries.
# 5. Remoteness is set at the EA, so it has no within-village estimate; the two pooled rows are shaded.
ggsave("output/figures/fig2_village_gaps.png", p, width = 174, height = 88, units = "mm", dpi = 600)
graphics.off()
