# Pooled DNA gaps by gender and poverty across the DNA samples: Ethiopia (maize, barley and sorghum, one model with crop
# fixed effects, from 04c) and Nigeria (cassava, from 04). One estimate per country, so the samples are independent.
# Run from the SOCIAL_JUSTICE folder after 04 and 04c: Rscript code/R/37_dna_pooled.R
# Main: female plot manager (Ethiopia) and female household head (Nigeria, where plot managers are not recorded);
#   poorest 40% by consumption (Ethiopia) and by the asset index (Nigeria).
# Checks: female household head in both samples; poorest 40% by the asset index in both samples.
# Pooling: inverse-variance fixed effect (main) and DerSimonian-Laird random effects (check). Cochran's Q and I2.
# Equivalence: two one-sided tests (TOST) against margins of 3 and 5 percentage points; p is the larger one-sided p.
#   Smallest margin passed at 5%: |estimate| + 1.645 SE (the edge of the 90% interval). 90% intervals reported.
# Hartung-Knapp interval as a further check: t with k - 1 = 1 degree of freedom, variance factor floored at 1.
# Nigerian roster bounds: the pool repeated with Nigeria's non-roster households coded local and coded improved.
# Minimum detectable difference at 80% power and 5% two-sided: 2.8 x SE.
suppressPackageStartupMessages(library(dplyr))
e3 <- read.csv("output/tables/eth_dna_three_crops_gaps.csv") |> filter(sample == "Ethiopia three crops")
ng <- read.csv("output/tables/dna_gaps.csv") |> filter(sample == "Nigeria cassava", check == "main", group %in% c("poorest40", "female_head"))
pick <- function(d, lab) d |> select(sample, group, measure, estimate, se, n, clusters) |> mutate(spec = lab)
specs <- list(
  main = bind_rows(pick(filter(e3, check == "main"), "main"), pick(ng, "main")),
  head = bind_rows(pick(filter(e3, check == "female household head"), "female household head in both"), pick(filter(ng, group == "female_head"), "female household head in both")),
  asset = bind_rows(pick(filter(e3, check == "asset-index wealth"), "asset-index wealth in both"), pick(filter(ng, group == "poorest40"), "asset-index wealth in both")),
  rlocal = bind_rows(pick(filter(e3, check == "main"), "Nigeria non-roster coded local"),
                     pick(read.csv("output/tables/dna_gaps.csv") |> filter(sample == "Nigeria cassava", check == "non-roster coded local"), "Nigeria non-roster coded local")),
  rimp = bind_rows(pick(filter(e3, check == "main"), "Nigeria non-roster coded improved"),
                   pick(read.csv("output/tables/dna_gaps.csv") |> filter(sample == "Nigeria cassava", check == "non-roster coded improved"), "Nigeria non-roster coded improved")))
x <- bind_rows(specs) |> mutate(group = recode(group, female_mgr = "female", female_head = "female", poorest40 = "poor"))
pool <- function(e, s) {
  w <- 1 / s^2; fe <- sum(w * e) / sum(w); sfe <- sqrt(1 / sum(w)); Q <- sum(w * (e - fe)^2); k <- length(e)
  t2 <- max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w))); wr <- 1 / (s^2 + t2); re <- sum(wr * e) / sum(wr); sre <- sqrt(1 / sum(wr))
  tost <- function(m) max(pnorm((fe + m) / sfe, lower.tail = FALSE), pnorm((fe - m) / sfe))
  q <- max(1, sum(w * (e - fe)^2) / (k - 1)); tk <- qt(0.975, k - 1)   # variance factor floored at 1 (Knapp-Hartung ad hoc rule)
  data.frame(fe, fe_se = sfe, fe_lo = fe - 1.96 * sfe, fe_hi = fe + 1.96 * sfe, fe_lo90 = fe - 1.645 * sfe, fe_hi90 = fe + 1.645 * sfe,
             fe_p = 2 * pnorm(-abs(fe / sfe)), mdd80 = 2.8 * sfe, min_margin_passed = abs(fe) + 1.645 * sfe,
             hk_lo = fe - tk * sqrt(q / sum(w)), hk_hi = fe + tk * sqrt(q / sum(w)),
             p_equiv_3pt = tost(0.03), p_equiv_5pt = tost(0.05),
             re, re_se = sre, re_lo = re - 1.96 * sre, re_hi = re + 1.96 * sre, Q, Q_p = pchisq(Q, k - 1, lower.tail = FALSE),
             I2 = ifelse(Q > 0, max(0, (Q - (k - 1)) / Q), 0), tau2 = t2, samples = k, weight_nigeria = w[2] / sum(w))   # Nigeria is the second sample in every specification
}
out <- x |> group_by(spec, group, measure) |> group_modify(~ pool(.x$estimate, .x$se)) |> ungroup()
# per-sample equivalence for report minus DNA
xe <- x |> filter(spec == "main") |> mutate(p_equiv_5pt = pmax(pnorm((estimate + 0.05) / se, lower.tail = FALSE), pnorm((estimate - 0.05) / se)))
write.csv(xe, "output/tables/dna_pooled_inputs.csv", row.names = FALSE)
write.csv(out, "output/tables/dna_pooled.csv", row.names = FALSE)
print(out |> select(spec, group, measure, fe, fe_lo, fe_hi, fe_p, mdd80, p_equiv_3pt, p_equiv_5pt, Q_p, weight_nigeria) |>
  mutate(across(where(is.numeric), ~ round(.x, 3))) |> as.data.frame())
