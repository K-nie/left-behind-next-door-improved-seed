# Figure 7. Who receives subsidised or government fertiliser: concentration curves by wealth and shares by head sex.
# Run from the SOCIAL_JUSTICE folder after 08a and 08b: Rscript code/R/fig7_subsidy.R
source("code/R/theme_paper.R"); suppressPackageStartupMessages(library(dplyr))
gh <- readRDS("data/processed/gha_w1_seed_households.rds") |> transmute(w = pw, rank = wealth_pc, sub = received, use = used_chemical, seed = seed_imp)
ng <- readRDS("data/processed/nga_w2_fertiliser_households.rds") |> transmute(w = pw, rank = pc, sub = govt, use = used_fert)
cc <- function(d, v) { d <- d |> filter(!is.na(rank), !is.na(.data[[v]]), !is.na(w)) |> arrange(rank)
  data.frame(x = c(0, cumsum(d$w) / sum(d$w)), y = c(0, cumsum(d$w * d[[v]]) / sum(d$w * d[[v]]))) }
ci <- function(d, v) { d <- d |> filter(!is.na(rank), !is.na(.data[[v]]), !is.na(w)); d$R <- with(d, { o <- order(rank); r <- numeric(length(rank)); cw <- cumsum(w[o]) / sum(w); r[o] <- cw - w[o] / (2 * sum(w)); r })
  mu <- weighted.mean(d[[v]], d$w); 2 * sum(d$w * (d[[v]] - mu) * (d$R - weighted.mean(d$R, d$w))) / sum(d$w) / mu }
C <- bind_rows(cc(gh, "seed") |> mutate(country = "Ghana 2009/10", what = "Improved seed"), cc(gh, "sub") |> mutate(country = "Ghana 2009/10", what = "Subsidised fertiliser"), cc(gh, "use") |> mutate(country = "Ghana 2009/10", what = "Any chemical fertiliser"),
               cc(ng, "sub") |> mutate(country = "Nigeria 2012/13", what = "Government fertiliser"), cc(ng, "use") |> mutate(country = "Nigeria 2012/13", what = "Any fertiliser"))
idx <- data.frame(country = c("Ghana 2009/10", "Ghana 2009/10", "Nigeria 2012/13", "Nigeria 2012/13"), what = c("Subsidised fertiliser", "Any chemical fertiliser", "Government fertiliser", "Any fertiliser"),
                  C = c(ci(gh, "sub"), ci(gh, "use"), ci(ng, "sub"), ci(ng, "use"))); print(idx)
C <- C |> mutate(kind = factor(ifelse(what == "Improved seed", "Improved seed", ifelse(grepl("^Any", what), "Fertiliser use", "Subsidy or government channel")), levels = c("Subsidy or government channel", "Fertiliser use", "Improved seed")))
idx <- rbind(idx, data.frame(country = "Ghana 2009/10", what = "Improved seed", C = ci(gh, "seed")))
print(idx)
mkc <- function(cn, tg) { d <- filter(C, country == cn); k <- filter(idx, country == cn)
  lab <- with(k, setNames(C, ifelse(what == "Improved seed", "Seed", ifelse(grepl("^Any", what), "Fertiliser", "Received"))))
  lab <- lab[intersect(c("Received", "Fertiliser", "Seed"), names(lab))]
  ggplot(d, aes(x * 100, y * 100, linetype = kind, colour = kind)) + geom_abline(slope = 1, intercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_step(linewidth = 0.5) +
    annotate("text", x = 3, y = 97 - 8 * seq_along(lab) + 8, hjust = 0, size = 2.3, label = sprintf("%s, C = %.2f", names(lab), lab)) +
    scale_linetype_manual(values = c("Subsidy or government channel" = "solid", "Fertiliser use" = "22", "Improved seed" = "solid"),
                          labels = c("Subsidy or government channel" = "Subsidised or government fertiliser", "Fertiliser use" = "Any fertiliser use", "Improved seed" = "Improved seed (Ghana)"), name = NULL, drop = FALSE) +
    scale_colour_manual(values = c("Subsidy or government channel" = "black", "Fertiliser use" = "black", "Improved seed" = "#2C5F8A"),
                        labels = c("Subsidy or government channel" = "Subsidised or government fertiliser", "Fertiliser use" = "Any fertiliser use", "Improved seed" = "Improved seed (Ghana)"), name = NULL, drop = FALSE) +
    coord_equal(xlim = c(0, 100), ylim = c(0, 100), expand = FALSE) +
    labs(x = paste0(sub(" .*", "", cn), ": wealth rank (%)"), y = "Cumulative share (%)", tag = tg) + theme_paper() +
    theme(legend.position = "bottom", legend.direction = "vertical", panel.grid.major.x = element_blank()) }
pa <- mkc("Ghana 2009/10", "a"); pb <- mkc("Nigeria 2012/13", "b") + labs(y = NULL) + guides(linetype = "none", colour = "none")
gs <- read.csv("output/tables/gha_subsidy_shares.csv"); ns <- read.csv("output/tables/nga_w2_govt_fertiliser_shares.csv")
H <- bind_rows(gs |> filter(group == "female_head") |> transmute(country = "Ghana 2009/10", sex = level, share = received, se, p = rao_scott_p),
               ns |> filter(group == "female_head") |> transmute(country = "Nigeria 2012/13", sex = level, share = govt, se, p = rao_scott_p)) |>
  mutate(sex = factor(ifelse(sex == 1, "Female head", "Male head"), levels = c("Male head", "Female head")), lo = pmax(0, share - 1.96 * se), hi = share + 1.96 * se)
print(H)
H$country <- factor(sub(" .*", "", H$country)); pt <- H |> group_by(country) |> summarise(p = first(p), y = max(hi) * 100 + 1.2)
cl <- bind_rows(read.csv("output/tables/gha_subsidy_cells.csv") |> transmute(country = "Ghana", group, level, households, received),
                read.csv("output/tables/nga_w2_govt_fertiliser_cells.csv") |> transmute(country = "Nigeria", group, level, households, received = received_govt)) |>
  filter(group == "female_head") |> mutate(sex = factor(ifelse(level == 1, "Female head", "Male head"), levels = c("Male head", "Female head")), country = factor(country, levels = levels(H$country)))
H <- H |> left_join(cl |> select(country, sex, households, received), by = c("country", "sex"))
pc <- ggplot(H, aes(country, share * 100, shape = sex)) +
  geom_errorbar(aes(ymin = lo * 100, ymax = hi * 100), width = 0, linewidth = 0.4, position = position_dodge(0.6)) +
  geom_point(size = 2, fill = "white", stroke = 0.4, position = position_dodge(0.6)) +
  geom_text(data = pt, aes(country, y, label = sprintf("p = %.3f", p)), inherit.aes = FALSE, size = 2.6) +
  geom_text(aes(y = -2.3, label = paste0(received, "/\n", formatC(households, big.mark = ",", format = "d"))), position = position_dodge(0.6), size = 2, lineheight = 0.9, colour = "grey30") +
  scale_shape_manual(values = c("Male head" = 16, "Female head" = 21), name = NULL) +
  scale_y_continuous(limits = c(-3.6, 16), breaks = seq(0, 15, 5), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Households receiving (%)", tag = "c") + theme_paper() + theme(legend.position = "bottom", panel.grid.major.x = element_blank())
fig <- (pa + pb + plot_layout(guides = "collect") & theme(legend.position = "bottom")) | pc
fig <- wrap_elements(full = (pa + pb + plot_layout(guides = "collect") & theme(legend.position = "bottom"))) + pc + plot_layout(widths = c(2.2, 1))
# Shows: Subsidy incidence: a, b concentration curves of subsidised (Ghana) or government (Nigeria) fertiliser and of any fertiliser use against wealth rank; c receipt by head sex, men 11.5% vs women 6.1% (Ghana), 2.6% vs 0.3% (Nigeria).
# Changed: no in-plot titles; country names moved into axis labels.
# Changed: Ghana panel adds the concentration curve of improved seed use in the same households (blue).
# Methods:
# 1. Ghana: GSPS Wave 1 farm households; subsidy = fertiliser from the subsidy programme on any plot; improved seed = any major-season seed named MoFA, branded, other improved, NGO or private extension, or GM; wealth = per-capita assets.
# 2. Nigeria: GHS-Panel Wave 2 farm households; government channel = fertiliser from a government source; wealth = per-capita consumption.
# 3. a, b: survey-weighted cumulative share of receiving (solid) or using (dashed) households against the cumulative share of households ranked from poorest; the diagonal is equal shares; C is the weighted concentration index.
# 4. c: survey-weighted shares with 95% design-based intervals; p-values from Rao-Scott chi-square tests.
# 5. c: numbers under the points are receiving households over all farm households in the sample.
ggsave("output/figures/fig7_subsidy.png", fig, width = 174, height = 95, units = "mm", dpi = 600)
graphics.off()
