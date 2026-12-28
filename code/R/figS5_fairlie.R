# Figure S5. Fairlie decomposition of gender and poverty gaps in improved seed use.
# Run from the SOCIAL_JUSTICE folder after 11: Rscript code/R/figS5_fairlie.R
source("code/R/theme_paper.R"); suppressPackageStartupMessages(library(dplyr))
lab <- c(plot_size = "Plot size", inputs = "Fertiliser and irrigation", tenure = "Tenure", education = "Education",
         hh_size = "Household size", crop = "Main crop", location = "Location", wealth = "Wealth quintile")
fd <- read.csv("output/tables/fairlie_decomposition.csv") |> mutate(estimate = -estimate)   # disadvantaged minus advantaged, as in Figures 2-3
fr <- fd |> filter(component %in% names(lab), !is.na(estimate)) |> mutate(component = factor(lab[component], levels = lab))
gap <- fd |> filter(component == "gap") |> mutate(what = "Total gap")
pal <- c("Plot size" = "#4477AA", "Fertiliser and irrigation" = "#66CCEE", "Tenure" = "#228833", "Education" = "#CCBB44",
         "Household size" = "#EE6677", "Main crop" = "#AA3377", "Location" = "#BBBBBB", "Wealth quintile" = "#332288")
one <- function(g, tag) ggplot(filter(fr, group == g), aes(estimate * 100, country, fill = component)) + geom_col(width = 0.6) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_point(data = filter(gap, group == g), aes(estimate * 100, country, shape = what), inherit.aes = FALSE, size = 2, fill = "black") +
  scale_fill_manual(values = pal, limits = unname(lab), name = NULL, guide = guide_legend(nrow = 2, order = 2)) + scale_shape_manual(values = c("Total gap" = 23), name = NULL, guide = guide_legend(order = 1)) +
  scale_x_continuous(limits = c(-15, 8)) +
  labs(x = "Contribution to the gap (percentage points)", y = NULL, tag = tag) + theme_paper()
fig <- (one("female_mgr", "a") + guides(shape = guide_legend(order = 1, override.aes = list(fill = "black", size = 2.5)))) + (one("poorest40", "b") + guides(fill = "none", shape = "none")) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
# Shows: Fairlie decomposition: contributions to the female-minus-male (a) and poorest-minus-rest (b) gaps in six countries; covariates explain 30% of Malawi's and 28% of Tanzania's gender gaps and 78% of Malawi's poverty gap.
# Changed: sign now disadvantaged minus advantaged (as Figures 2-3); components from the same matched draws as the totals; weighted matching.
# Methods:
# 1. Primary-wave plots; pooled survey-weighted logit of improved seed with the group indicator and the covariate groups (wealth quintile added to the gender decomposition).
# 2. Fairlie (2005) matching decomposition, weighted matching, 100 random variable orders; bars are mean contributions and sum to the explained part.
# 3. Gaps are the disadvantaged minus the advantaged group; a positive total means the disadvantaged group uses more improved seed.
# 4. Intervals (in fairlie_decomposition.csv) from 200 EA bootstrap draws.
ggsave("output/figures/figS5_fairlie.png", fig, width = 174, height = 85, units = "mm", dpi = 600)

