# Figure S8. Self-reported adoption against DNA fingerprints.
# Run from the SOCIAL_JUSTICE folder after 04: Rscript code/R/figS8_alluvial.R
source("code/R/theme_paper.R"); suppressPackageStartupMessages({library(dplyr); library(ggalluvial)})
n <- readRDS("data/processed/dna_linked.rds")$nga |> filter(!is.na(female_head), in_roster) |>
  mutate(head = factor(ifelse(female_head == 1, "Female-headed", "Male-headed"), levels = c("Male-headed", "Female-headed")),
         DNA = factor(ifelse(dna_any == 1, "Improved", "Local"), levels = c("Improved", "Local")),
         Report = factor(ifelse(sr_improved == 1, "Improved", "Local"), levels = c("Improved", "Local")))
al <- n |> count(head, DNA, Report) |> group_by(head) |> mutate(share = n / sum(n)) |> ungroup()
print(al)
pa <- ggplot(al, aes(axis1 = DNA, axis2 = Report, y = share * 100)) +
  geom_alluvium(aes(fill = interaction(DNA, Report, sep = " to ")), width = 0.4, alpha = 0.85, knot.pos = 0.35) +
  geom_stratum(width = 0.4, fill = "grey96", colour = "grey30", linewidth = 0.3) +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 2.85) +
  scale_x_discrete(limits = c("DNA", "Farmer report"), expand = c(0.2, 0.2)) +
  scale_fill_manual(values = c("Improved to Improved" = "#2C5F8A", "Improved to Local" = "#E08E45",
                               "Local to Improved" = "#B3B3B3", "Local to Local" = "#DADADA"),
                    name = "DNA to farmer report") + guides(fill = guide_legend(nrow = 2, title.position = "top")) +
  facet_wrap(~head, labeller = as_labeller(c("Male-headed" = "a   Male-headed", "Female-headed" = "b   Female-headed"))) + labs(y = "Households (%)", x = NULL, tag = "a") +
  theme_paper() + theme(legend.position = "bottom", panel.grid.major.x = element_blank(), strip.text = element_text(face = "bold", size = 9))
fig <- pa + labs(tag = NULL)
# Shows: Nigeria cassava: alluvial of household DNA status to self-report, male- and female-headed roster households. Of DNA-improved households, 19% of male-headed and 25% of female-headed report a local variety.
# Changed: roster households only (non-roster households have no self-report).
# Methods:
# 1. Nigeria: IITA 2015 cassava survey, households in the improved-variety roster with head sex; household DNA status = any fingerprinted plot improved.
# 2. Self-report: household named an improved variety planted in 2015.
ggsave("output/figures/figS8_alluvial.png", fig, width = 129, height = 85, units = "mm", dpi = 600)

