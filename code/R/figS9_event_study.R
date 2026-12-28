
# Figure S9. Event study of household dietary diversity around the first season with improved seed. Run after 22.
source("code/R/theme_paper.R"); suppressPackageStartupMessages(library(dplyr))
e <- read.csv("output/tables/event_study_hdds.csv") |> filter(!is.na(est)) |>
  mutate(panel = factor(panel, levels = c("Pooled", "Ethiopia 2011-2015", "Nigeria", "Tanzania")),
         lab = paste0(panel, " (", switchers, ")"))
print(e |> select(panel, l, est, lo, hi, switchers) |> mutate(across(where(is.numeric), ~ round(.x, 3))))
p <- ggplot(e, aes(l, est)) + geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_vline(xintercept = -0.5, linewidth = 0.3, linetype = 2, colour = "grey60") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.4) + geom_point(size = 1.8) +
  facet_wrap(~panel, nrow = 1) + scale_x_continuous(breaks = -1:1, limits = c(-1.5, 1.5)) +
  labs(x = "Survey waves since first use of improved seed", y = "Change in food groups") +
  theme_paper() + theme(strip.text = element_text(face = "plain"))
p <- p + geom_text(data = data.frame(panel = factor(levels(e$panel), levels = levels(e$panel)), lab = letters[1:4]),
                   aes(x = -Inf, y = Inf, label = lab), hjust = -0.3, vjust = 1.2, fontface = "bold", size = 3.2, inherit.aes = FALSE)
# Shows: Diet event study: dot plot of change in dietary diversity at waves -1, 0 and 1 around first improved seed use, pooled and three panels. Pooled change at first use 0.11 food groups (CI -0.10 to 0.32).
# Changed: shorter y-axis title so it is not cut off.
# Methods:
# 1. Households observed in consecutive waves with dietary diversity, in Ethiopia 2011-2015, Nigeria and Tanzania.
# 2. Switchers start using improved seed in wave F; controls stay untreated through the wave compared.
# 3. Points are differences in the change from wave F-1, switchers minus controls, weighted by switchers per cohort.
# 4. Wave -1 is a placebo comparing F-2 with F-1. Bars are 95% intervals from 500 bootstrap draws of baseline EAs.
ggsave("output/figures/figS9_event_study.png", p, width = 174, height = 65, units = "mm", dpi = 600)

