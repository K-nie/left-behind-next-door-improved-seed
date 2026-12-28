# Figure S6. Predicted improved seed use for 24 intersectional strata (MAIHDA).
# Run from the SOCIAL_JUSTICE folder after 03: Rscript code/R/figS6_maihda.R
source("code/R/theme_paper.R"); suppressPackageStartupMessages({library(dplyr); library(tidyr)})
s <- read.csv("output/tables/maihda_strata.csv") |>
  mutate(rank = rank(p_total, ties.method = "first"), lo = re - 1.96 * re_se, hi = re + 1.96 * re_se,
         Sex = ifelse(sex == "female", "Female", "Male"))
pa <- ggplot(s, aes(p_total * 100, rank)) +
  geom_segment(aes(x = p_additive * 100, xend = p_total * 100, yend = rank), colour = "grey60", linewidth = 0.3) +
  geom_point(aes(x = p_additive * 100), shape = 124, size = 2.2, colour = "grey40") +
  geom_point(aes(colour = Sex), size = 1.8) +
  scale_colour_manual(values = c(Female = pal_group[["Female manager"]], Male = pal_group[["Male manager"]]), guide = "none") +
  scale_y_continuous(breaks = NULL, expand = expansion(add = 0.7)) +
  labs(x = "Predicted use (%)", y = NULL, tag = "a") + theme_paper() +
  theme(legend.position = "bottom", axis.line.y = element_blank())
mat <- s |> transmute(rank, Sex = Sex, Wealth = as.character(wealth3), Age = ifelse(age == "under35", "Under 35", "35 and over"),
                      Place = ifelse(place == "remote", "Remote", "Nearer")) |>
  pivot_longer(-rank, names_to = "dim", values_to = "val") |> mutate(dim = factor(dim, levels = c("Sex", "Wealth", "Age", "Place")))
pal_m <- c(Female = pal_group[["Female manager"]], Male = pal_group[["Male manager"]], `Q1-2` = "#F0E442", Q3 = "#9CCB86", `Q4-5` = "#2A7F62",
           `Under 35` = "#CFCFCF", `35 and over` = "#5A5A5A", Remote = "#E08E45", Nearer = "#F6D7B8")
pm <- ggplot(mat, aes(dim, rank, fill = val)) + geom_tile(colour = "white", linewidth = 0.4, width = 0.95) +
  scale_fill_manual(values = pal_m, breaks = names(pal_m), name = NULL) +
  scale_y_continuous(breaks = NULL, expand = expansion(add = 0.2)) + scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, tag = "b") + theme_paper() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), legend.position = "bottom",
        legend.key.size = unit(2.6, "mm"), legend.text = element_text(size = 8), panel.grid.major.x = element_blank()) +
  guides(fill = guide_legend(ncol = 3, byrow = FALSE))
ck <- read.csv("output/tables/maihda_checks.csv"); ci <- read.csv("output/tables/maihda_bootstrap_ci.csv")
ck$lo <- ifelse(ck$sample == "all six countries", ci$lo[ci$stat == "PCV"], NA); ck$hi <- ifelse(ck$sample == "all six countries", ci$hi[ci$stat == "PCV"], NA)
ck$sample <- factor(ck$sample, levels = rev(c("all six countries", "country-specific strata", "survey-weighted", "without Mali")), labels = rev(c("Main model", "Country-specific strata", "Survey-weighted", "Without Mali")))
pc <- ggplot(ck, aes(PCV * 100, sample)) + geom_errorbar(aes(xmin = lo * 100, xmax = hi * 100), width = 0, orientation = "y", linewidth = 0.4, colour = "grey35") +
  geom_point(size = 1.8) + scale_x_continuous(limits = c(50, 100)) +
  labs(x = "Additive share (%)", y = NULL, tag = "c") + theme_paper()
# Changed: three-level model (plots in EAs, crossed with strata); c now shows the share of stratum variance explained by additive effects across checks.
# Shows: MAIHDA strata: a predicted share by stratum (6.4% to 11.6%), b stratum make-up, c variance share explained by additive effects, 100% main (60 to 100), 96-100% in checks.
# Methods:
# 1. Primary-wave plots of six countries (54,581 plots in 2,068 EAs), 24 strata of manager sex x wealth group x age x remoteness.
# 2. Logistic multilevel model with country fixed effects, the four dimensions as fixed effects, and random intercepts for stratum and EA (lme4).
# 3. a: average predicted probability at a typical EA over the country mix, with (dot) and without (bar) the stratum effect.
# 4. c: proportional change in stratum variance (PCV) from the unadjusted to the additive model; interval from 200 EA cluster bootstrap draws (main model).
fig <- pa + pm + pc + plot_layout(widths = c(1.1, 0.75, 0.9))
ggsave("output/figures/figS6_maihda.png", fig, width = 174, height = 100, units = "mm", dpi = 600)

