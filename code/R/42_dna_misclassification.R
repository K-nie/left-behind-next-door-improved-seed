# Farmer report against DNA by group: counts of the four DNA-by-report cells, sensitivity (report improved
# among DNA-improved), specificity (report local among DNA-local), and DNA and report shares, for poor and other
# households and for women and men. Run after 04 and 04c: Rscript code/R/42_dna_misclassification.R
# Ethiopia: maize, barley and sorghum samples with report and DNA (95% purity rule), survey-weighted;
#   female = plot manager. Nigeria: cassava roster households, unweighted; female = household head.
# Intervals: 1,000 bootstrap draws over EAs (Ethiopia) and enumeration areas (Nigeria), 2.5 and 97.5 percentiles.
# Group difference in sensitivity and specificity reported with the same bootstrap.
suppressPackageStartupMessages(library(dplyr))
set.seed(20261229)
eth <- readRDS("data/processed/eth_dna_three_crops.rds") |> filter(!is.na(sr), !is.na(dna95)) |>
  transmute(sample = "Ethiopia three crops", cl = as.character(ea_id), w = pw, dna = dna95, rep = sr, poor = poorest40, female = female_mgr)
nga <- readRDS("data/processed/dna_linked.rds")$nga |> filter(in_roster) |>
  transmute(sample = "Nigeria cassava", cl = as.character(EnumerationID), w = 1, dna = dna_any, rep = sr_improved, poor = poorest40, female = female_head)
cells <- function(z) c(dna_share = weighted.mean(z$dna, z$w), report_share = weighted.mean(z$rep, z$w),
                       sensitivity = weighted.mean(z$rep[z$dna == 1], z$w[z$dna == 1]),
                       specificity = weighted.mean(1 - z$rep[z$dna == 0], z$w[z$dna == 0]))
one <- function(d, g) {
  d <- d[!is.na(d[[g]]), ]
  est <- function(z) { a <- cells(z[z[[g]] == 1, ]); b <- cells(z[z[[g]] == 0, ]); c(a, b, a - b) }
  e0 <- est(d); ids <- split(seq_len(nrow(d)), d$cl)
  bs <- replicate(1000, est(d[unlist(ids[sample(names(ids), replace = TRUE)]), ]))
  ci <- apply(bs, 1, quantile, c(.025, .975), na.rm = TRUE)
  lev <- c(paste(g, "yes"), paste(g, "no"), paste(g, "yes minus no"))
  out <- data.frame(sample = d$sample[1], group = g, level = rep(lev, each = 4), stat = names(e0), estimate = e0, lo = ci[1, ], hi = ci[2, ], row.names = NULL)
  n4 <- d |> mutate(level = ifelse(.data[[g]] == 1, paste(g, "yes"), paste(g, "no"))) |> count(level, dna, rep) |>
    mutate(cell = paste0("dna", dna, "_report", rep)) |> select(level, cell, n) |> tidyr::pivot_wider(names_from = cell, values_from = n, values_fill = 0)
  out |> left_join(n4, by = "level")
}
r <- bind_rows(one(eth, "poor"), one(eth, "female"), one(nga, "poor"), one(nga, "female"))
write.csv(r, "output/tables/dna_misclassification.csv", row.names = FALSE)
print(r |> filter(stat %in% c("sensitivity", "specificity")) |> mutate(across(c(estimate, lo, hi), ~ round(.x, 3))) |> select(sample:hi))
