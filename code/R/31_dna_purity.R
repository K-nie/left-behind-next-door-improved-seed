# Ethiopian DNA measure treated as germplasm purity, and detectable differences in both DNA samples.
# Run from the SOCIAL_JUSTICE folder after 04: Rscript code/R/31_dna_purity.R
# (1) Purity (share of the matched released variety's germplasm) as a continuous outcome: fractional logit average
#     marginal effects by group, and differences in survey-weighted 25th, 50th and 75th percentiles between groups.
# (2) Gap in the share of plots at or above each purity threshold from 85% to 99%, with pointwise 95% intervals and a
#     joint (sup-t) band over all thresholds.
# (3) DNA status (purity >= 95%) by whether seed was saved from last season and whether it was purchased.
# (4) Minimum detectable differences (80% power, 5% two-sided test: 2.80 x bootstrap SE) for every DNA-sample gap.
# Controls as in 04: the other group, log household size and region. Intervals from 1,000 EA cluster bootstrap draws.
suppressPackageStartupMessages(library(dplyr))
RNGkind("Mersenne-Twister", "Inversion", "Rejection"); set.seed(20261226)
eth <- readRDS("data/processed/dna_linked.rds")$eth |> filter(!is.na(purity_percent), !is.na(female_mgr), !is.na(poorest40)) |>
  mutate(purity = purity_percent / 100)
ctl <- c("log_hh", "region")
ame <- function(x, y, g, others) {
  m <- suppressWarnings(glm(reformulate(c(g, others, ctl), y), family = quasibinomial(), data = x, weights = pw / mean(pw)))
  a <- x; b <- x; a[[g]] <- 1; b[[g]] <- 0
  weighted.mean(predict(m, a, type = "response") - predict(m, b, type = "response"), x$pw)
}
wqt <- function(x, w, p) { o <- order(x); cw <- cumsum(w[o]) / sum(w); x[o][pmin(findInterval(p, cw) + 1, length(x))] }
qdiff <- function(x, g, p) wqt(x$purity_percent[x[[g]] == 1], x$pw[x[[g]] == 1], p) - wqt(x$purity_percent[x[[g]] == 0], x$pw[x[[g]] == 0], p)
thr <- 85:99
stat <- function(x) {
  out <- c()
  for (g in c("poorest40", "female_mgr")) {
    o <- setdiff(c("poorest40", "female_mgr"), g)
    out[paste(g, "frac")] <- 100 * ame(x, "purity", g, o)
    for (p in c(.25, .5, .75)) out[paste(g, "q", p)] <- qdiff(x, g, p)
    for (t in thr) { x$y <- as.integer(x$purity_percent >= t); out[paste(g, "thr", t)] <- ame(x, "y", g, o) }
  }
  out
}
e0 <- stat(eth); ids <- split(seq_len(nrow(eth)), eth$ea_id)
bs <- replicate(1000, stat(eth[unlist(ids[sample(names(ids), replace = TRUE)]), ]))
se <- apply(bs, 1, sd, na.rm = TRUE); ci <- apply(bs, 1, quantile, c(.025, .975), na.rm = TRUE)
tab <- data.frame(key = names(e0), estimate = e0, lo = ci[1, ], hi = ci[2, ], se = se, row.names = NULL) |>
  tidyr::separate(key, c("group", "stat", "level"), sep = " ", fill = "right")
# joint band over thresholds, per group: critical value of max |t| across thresholds
for (g in c("poorest40", "female_mgr")) {
  k <- paste(g, "thr", thr); z <- (bs[k, ] - e0[k]) / se[k]
  cv <- quantile(apply(abs(z), 2, max, na.rm = TRUE), .95)
  r <- tab$group == g & tab$stat == "thr"
  tab$band_lo[r] <- e0[k] - cv * se[k]; tab$band_hi[r] <- e0[k] + cv * se[k]; tab$band_cv[r] <- cv
}
# At the 95% threshold, use the main run of 04 (1,000 EA draws) for the pointwise interval, so that text, Fig. 4 and the tables agree
dm <- read.csv("output/tables/dna_gaps.csv") |> filter(sample == "Ethiopia maize", check == "main", measure == "DNA", group %in% c("poorest40", "female_mgr"))
for (g in dm$group) { r <- tab$group == g & tab$stat == "thr" & tab$level == "95"; tab$lo[r] <- dm$lo[dm$group == g]; tab$hi[r] <- dm$hi[dm$group == g] }
tab$share_meeting <- NA
for (t in thr) tab$share_meeting[tab$stat == "thr" & tab$level == t] <- weighted.mean(eth$purity_percent >= t, eth$pw)
tab$units <- ifelse(tab$stat == "thr", "proportion", "percentage points of purity")
write.csv(tab, "output/tables/eth_purity_continuous.csv", row.names = FALSE)
print(tab |> filter(stat != "thr" | level %in% c(85, 90, 95, 99)) |> mutate(across(where(is.numeric), ~ round(.x, 3))))
# (3) saved and purchased seed
rs <- eth |> mutate(saved = factor(seedlasty, 0:1, c("not saved", "saved from last season")), bought = factor(seedpurch, 0:1, c("not purchased", "purchased"))) |>
  group_by(saved, bought) |> summarise(plots = n(), share_dna95 = weighted.mean(dna95, pw), median_purity = wqt(purity_percent, pw, .5),
                                       share_report_improved = weighted.mean(sr, pw), .groups = "drop")
write.csv(rs, "output/tables/eth_dna_by_seed_source.csv", row.names = FALSE); print(as.data.frame(rs), digits = 3)
# (4) minimum detectable differences
d <- read.csv("output/tables/dna_gaps.csv") |> mutate(mdd = 2.80 * se)
write.csv(d |> select(sample, check, group, measure, estimate, se, mdd, n), "output/tables/dna_mdd.csv", row.names = FALSE)
print(d |> filter(check == "main") |> select(sample, group, measure, estimate, mdd) |> mutate(across(where(is.numeric), ~ round(100 * .x, 1))))
# (5) Ethiopian DNA and farmer-report gaps without survey weights (the fingerprinted plots are a subsample of ESS4 EAs)
uw <- eth |> mutate(pw = 1)
ame2 <- function(x, y, g, o) {
  m <- suppressWarnings(glm(reformulate(c(g, o, ctl), y), family = quasibinomial(), data = x))
  a <- x; b <- x; a[[g]] <- 1; b[[g]] <- 0; mean(predict(m, a, type = "response") - predict(m, b, type = "response"))
}
st2 <- function(x) unlist(lapply(c("poorest40", "female_mgr"), function(g) { o <- setdiff(c("poorest40", "female_mgr"), g)
  d <- ame2(x, "dna95", g, o); s <- ame2(x, "sr", g, o); setNames(c(d, s, s - d), paste(g, c("DNA", "Farmer report", "Report minus DNA"))) }))
u0 <- st2(uw); ub <- replicate(1000, st2(uw[unlist(ids[sample(names(ids), replace = TRUE)]), ]))
uq <- apply(ub, 1, quantile, c(.025, .975), na.rm = TRUE)
ut <- data.frame(key = names(u0), estimate = u0, lo = uq[1, ], hi = uq[2, ], row.names = NULL) |> tidyr::separate(key, c("group", "measure"), sep = " ", extra = "merge")
write.csv(ut, "output/tables/eth_dna_unweighted.csv", row.names = FALSE); print(ut |> mutate(across(where(is.numeric), ~ round(100 * .x, 1))))
