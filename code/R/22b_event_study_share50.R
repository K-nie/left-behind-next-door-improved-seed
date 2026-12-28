# Event study of household dietary diversity around the first season with at least half the plot area under improved seed (check of 22).
# Event study of household dietary diversity around the first season with improved seed.
# Run from the SOCIAL_JUSTICE folder after 10: Rscript code/R/22_event_study.R
# Estimator: de Chaisemartin and D'Haultfoeuille (2024) DID_l for switchers-in, written out here.
# Treatment D = at least half of the household plot area under improved seed. Switchers: households untreated in their first observed wave
# that start using improved seed in wave F. Controls for cohort F at horizon l: households untreated in every
# wave up to F + l, in the same country. Effect l: change in HDDS from F - 1 to F + l, switchers minus controls,
# averaged over cohorts with switcher counts as weights. Placebo l = -1: change from F - 1 to F - 2.
# Households must be observed in consecutive waves. Inference: 500 bootstrap draws of baseline EAs. Placebo sign: Y(F-2) - Y(F-1).
# Samples: countries with 3+ waves of HDDS on repeated households (Ethiopia 2011-2015 panel, Nigeria, Tanzania).
suppressPackageStartupMessages({library(dplyr); library(tidyr)})
set.seed(20261222)
d0 <- readRDS("data/processed/household_panel_food.rds") |>
  mutate(D = as.integer(imp_share >= 0.5), hid = paste(country, hh_id_merge), ea = paste(country, ea_id_merge),
         panel = ifelse(country == "Ethiopia" & wave >= 4, "Ethiopia 2018-2021", ifelse(country == "Ethiopia", "Ethiopia 2011-2015", country))) |>
  filter(!is.na(HDDS), !is.na(D), panel %in% c("Ethiopia 2011-2015", "Nigeria", "Tanzania"))
Y <- d0 |> select(panel, hid, ea, wave, D, HDDS, poor_base, female_head) |> group_by(hid) |> mutate(ea = ea[which.min(wave)]) |> ungroup()   # cluster on the baseline EA
did <- function(Y) {
  W <- Y |> select(panel, hid, wave, D, HDDS) |> arrange(hid, wave)
  first <- W |> group_by(panel, hid) |> summarise(w0 = min(wave), D0 = D[which.min(wave)],
            F = suppressWarnings(min(wave[D == 1])), .groups = "drop")
  W <- W |> left_join(first, by = c("panel", "hid"))
  y <- function(h, t) W$HDDS[match(paste(h, t), paste(W$hid, W$wave))]
  dd <- function(h, t) W$D[match(paste(h, t), paste(W$hid, W$wave))]
  out <- list()
  for (p in unique(W$panel)) {
    Wp <- W[W$panel == p, ]; waves <- sort(unique(Wp$wave)); hp <- unique(Wp[, c("hid", "w0", "D0", "F")])
    for (l in c(-1, 0, 1)) {
      num <- 0; den <- 0
      for (Fc in waves[waves > min(waves)]) {
        tb <- Fc - 1; tt <- Fc + l; if (l == -1) { tt <- Fc - 2 }
        if (!(tb %in% waves) || !(tt %in% waves)) next
        sw <- hp$hid[hp$D0 == 0 & hp$F == Fc & hp$w0 <= tb]
        last <- max(tb, Fc + max(l, 0))
        ctl <- hp$hid[hp$D0 == 0 & hp$w0 <= min(tb, tt) & (is.infinite(hp$F) | hp$F > last)]
        dS <- y(sw, tt) - y(sw, tb); dC <- y(ctl, tt) - y(ctl, tb)
        dS <- dS[!is.na(dS)]; dC <- dC[!is.na(dC)]
        if (length(dS) < 10 || length(dC) < 10) next
        num <- num + length(dS) * (mean(dS) - mean(dC)); den <- den + length(dS)
      }
      out[[paste(p, l)]] <- data.frame(panel = p, l = l, est = if (den > 0) num / den else NA, switchers = den)
    }
  }
  r <- bind_rows(out)
  pooled <- r |> group_by(l) |> summarise(panel = "Pooled", est = sum(est * switchers, na.rm = TRUE) / sum(switchers[!is.na(est)]), switchers = sum(switchers), .groups = "drop")
  bind_rows(r, pooled)
}
est <- did(Y)
eas <- split(seq_len(nrow(Y)), Y$ea); pan <- tapply(Y$panel, Y$ea, `[`, 1)[names(eas)]; byp <- split(names(eas), pan)
bs <- replicate(500, { s <- unlist(lapply(byp, function(e) sample(e, length(e), replace = TRUE)), use.names = FALSE)
  idx <- unlist(eas[s], use.names = FALSE); Yb <- Y[idx, ]
  k <- rep(seq_along(s), lengths(eas[s])); Yb$hid <- paste(Yb$hid, k); Yb$ea <- paste(Yb$ea, k)
  did(Yb)$est })
est$se <- apply(bs, 1, sd, na.rm = TRUE)
est$lo <- est$est - 1.96 * est$se; est$hi <- est$est + 1.96 * est$se   # normal intervals: percentile intervals were off-centre where few cohorts survive a resample
est$p <- 2 * pnorm(-abs(est$est / est$se))
write.csv(est, "output/tables/event_study_hdds_share50.csv", row.names = FALSE)
print(est |> mutate(across(c(est, se, lo, hi, p), ~ round(.x, 3))))

