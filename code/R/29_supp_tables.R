# Supplementary tables S1-S41 as CSV files, built from output/tables.
# Run from the SOCIAL_JUSTICE folder after run_all.R: Rscript code/R/29_supp_tables.R
# Writes submission/supplementary_tables/Table_S*.csv. Proportions stay proportions unless the
# column name gives another unit. Values are rounded to four significant digits.
suppressPackageStartupMessages(library(dplyr))
tb <- function(f) read.csv(file.path("output/tables", sub("(\\.csv)?$", ".csv", f)))
od <- "submission/supplementary_tables"; dir.create(od, showWarnings = FALSE, recursive = TRUE)
sig <- function(d) { d[] <- lapply(d, function(v) if (is.numeric(v) && any(abs(v - round(v)) > 1e-9, na.rm = TRUE)) signif(v, 4) else v); d }
out <- function(d, f) write.csv(sig(d), file.path(od, f), row.names = FALSE, na = "")
grp <- c(poorest40 = "Poorest 40%", female_mgr = "Female manager", youth_mgr = "Manager under 35", remote = "Remote plot",
         female_head = "Female household head", poorest40_asset = "Poorest 40% (asset index)", poorest40_lag = "Poorest 40% (previous wave)",
         north = "North", urban = "Urban", youth_head = "Household head under 35")
lab <- function(x) unname(ifelse(x %in% names(grp), grp[x], x))

# S2 regions
r <- tb("improved_by_region")
out(transmute(r, Country = country, Region = region, Plots = plots, EAs = eas, `Share placed in nearest region` = snapped_share,
              `Improved seed share` = improved, SE = improved_se, `Poorest 40% share` = poorest40, `Not mapped` = ifelse(thin, "yes", "")),
    "Table_S2a_regional_shares.csv")
out(transmute(tb("region_poverty_correlation"), Country = country, Regions = n, `Spearman rho` = rho, p = p), "Table_S2b_region_poverty_correlation.csv")
out(transmute(tb("region_within_gaps"), Country = country, Region = region, Plots = n, EAs = eas, `Gender gap` = gender_gap, `Poverty gap` = poverty_gap),
    "Table_S2c_within_region_gaps.csv")
s <- tb("region_within_gaps_summary")
out(data.frame(Group = c("Female manager", "Poorest 40%"), Regions = s$regions, `Regions with a negative gap` = c(s$female_lower, s$poor_lower),
               `Regions with a gap of -10 pp or less` = c(s$gender_gap_le_minus10, s$poverty_gap_le_minus10),
               `Sign test p` = c(s$sign_test_p_gender, s$sign_test_p_poverty), check.names = FALSE), "Table_S2d_region_sign_tests.csv")

# S4 pooled robustness
rb <- tb("robustness_pooled_gaps")
chk <- sub("^[0-9]+b? ", "", rb$check); substr(chk, 1, 1) <- toupper(substr(chk, 1, 1))
out(data.frame(`Model or check` = chk, Group = lab(rb$term), Gap = rb$ame, `95% lower` = rb$lo, `95% upper` = rb$hi, p = rb$p, Plots = rb$plots, check.names = FALSE),
    "Table_S4_pooled_gap_robustness.csv")

# S5, S6
out(transmute(tb("gaps_by_gender_measure"), Country = country, Contrast = contrast, Gap = ame, `95% lower` = lo, `95% upper` = hi, p = p, `Adjusted p` = p_bh),
    "Table_S5_gender_measures.csv")
out(transmute(tb("erreygers_by_country_wave"), Country = country, Wave = wave, E = E, SE = E_se, p = p, `Adjusted p` = p_bh), "Table_S6_erreygers_index.csv")

# S7, S8 DNA
dnafmt <- function(d, checklab) data.frame(Sample = d$sample, `Model or check` = checklab, Group = lab(d$group), Measure = d$measure,
  Estimate = d$estimate, `95% lower` = d$lo, `95% upper` = d$hi, `90% lower` = d$lo90, `90% upper` = d$hi90, SE = d$se, p = d$p,
  `Equivalence p (2 pp)` = d$p_equiv_2pt, `Equivalence p (3 pp)` = d$p_equiv_3pt, `Equivalence p (4 pp)` = d$p_equiv_4pt,
  `Equivalence p (5 pp)` = d$p_equiv_5pt, `Equivalence p (6 pp)` = d$p_equiv_6pt, n = d$n, Clusters = d$clusters, check.names = FALSE)
sw <- tb("eth_dna_purity_sweep")
cl <- c(dna70 = "Purity 70% or more", dna80 = "Purity 80% or more", dna90 = "Purity 90% or more", dna95 = "Purity 95% or more",
        dna98 = "Purity 98% or more", dna_hyb = "Hybrid, purity 95% or more", dna_opv = "Improved open-pollinated, purity 95% or more")
s7 <- dnafmt(sw, unname(cl[sw$check])) |> mutate(`Share of plots meeting threshold` = sw$share_meeting, Estimable = ifelse(sw$estimable, "yes", "no"))
s7[!sw$estimable, c("p", grep("^Equivalence", names(s7), value = TRUE))] <- NA
dg <- tb("dna_gaps"); ai <- dg[dg$sample == "Ethiopia maize" & dg$check == "asset-index wealth", ]
mn <- dg[dg$sample == "Ethiopia maize" & dg$check == "main" & dg$measure == "DNA" & dg$group %in% c("poorest40", "female_mgr"), ]   # 95% row from the 1,000-draw main run
for (g in c("poorest40", "female_mgr")) { i <- which(sw$check == "dna95" & sw$group == g); j <- which(mn$group == g)
  s7[i, c("Estimate", "95% lower", "95% upper", "90% lower", "90% upper", "SE", "p")] <- mn[j, c("estimate", "lo", "hi", "lo90", "hi90", "se", "p")]
  s7[i, grep("^Equivalence", names(s7))] <- mn[j, c("p_equiv_2pt", "p_equiv_3pt", "p_equiv_4pt", "p_equiv_5pt", "p_equiv_6pt")] }
r80 <- sw$check == "dna80"; s7[r80, c("95% lower", "95% upper", "90% lower", "90% upper", "SE", "p", grep("^Equivalence", names(s7), value = TRUE))] <- NA; s7$Estimable[r80] <- "no (99% of plots meet the threshold)"
s7 <- bind_rows(s7, dnafmt(ai, "Wealth ranked by asset index, purity 95% or more"))
out(s7, "Table_S7_ethiopia_purity_sweep.csv")
fn <- tb("dna_false_negatives"); out(dnafmt(fn, "Main"), "Table_S8_dna_misreporting.csv")

# S10 within-village gaps
w <- tb("within_village_gaps") |> mutate(ok = total_lo * total_hi > 0, between_share = ifelse(ok, between_share, NA),
                                          share_lo = ifelse(ok, share_lo, NA), share_hi = ifelse(ok, share_hi, NA))   # share only where the within-country gap excludes zero
out(transmute(w, Sample = sample, Group = lab(group), Plots = plots, EAs = eas, `Gap within country` = total, `95% lower` = total_lo, `95% upper` = total_hi,
              `Gap within village` = within, `95% lower (village)` = within_lo, `95% upper (village)` = within_hi, `Between-village share` = between_share,
              `Share 95% lower` = share_lo, `Share 95% upper` = share_hi, `Share of EAs where the group varies` = eas_group_varies) |>
      bind_rows(transmute(tb("within_village_clogit_check"), Sample = "Pooled, log-odds scale", Group = lab(group),
                          `Gap within country` = logit_country_fe, `Gap within village` = clogit_ea, `Between-village share` = 1 - ratio)),
    "Table_S10_within_village_gaps.csv")

# S11 village variation
vv <- tb("village_variance"); vs <- tb("village_shapley"); ve <- tb("village_variance_eth_community"); vp <- tb("village_placebo_tests")
blk <- c(base = "No village traits", geography = "Geography", rainfall = "Rainfall", wealth = "Village wealth", crops = "Village crop mix", geo_rain = "Geography and rainfall",
         all = "All village traits", total = "All village traits", geography_rain = "Geography and rainfall", community = "Community services")
v1 <- vv[!grepl("^pcv", vv$stat), ]; v2 <- vv[grepl("^pcv", vv$stat), ]
s11 <- bind_rows(
  data.frame(Sample = "Six countries", Measure = "EA variance (log-odds scale)", Model = unname(blk[v1$stat]), Estimate = v1$est),
  data.frame(Sample = "Six countries", Measure = "Drop in EA variance", Model = unname(blk[sub("pcv.", "", v2$stat)]), Estimate = v2$est),
  data.frame(Sample = "Six countries", Measure = "Shapley share of EA intercept variance", Model = unname(blk[vs$block]), Estimate = vs$shapley_R2,
             `95% lower` = vs$lo, `95% upper` = vs$hi, check.names = FALSE),
  data.frame(Sample = "Ethiopia 2018/19", Measure = "Drop in EA variance", Model = unname(blk[ve$model]), Estimate = ve$pcv),
  data.frame(Sample = "Six countries", Measure = c("Intraclass correlation (linear)", "Between-village share of gap", "Between-village share of gap"),
             Model = c("Observed and shuffled village labels", "Poorest 40%, observed and shuffled", "Female manager, observed and shuffled"),
             Estimate = vp$observed, `Placebo mean` = vp$placebo_mean, `Placebo 97.5th percentile` = vp$placebo_q975, check.names = FALSE))
out(s11, "Table_S11_village_variation.csv")

# S12 village traits and gaps
ge <- bind_rows(tb("village_gap_explained"), tb("village_gap_explained_eth")) |> filter(group %in% c("poorest40", "female_mgr"))
fv <- tb("fairlie_village") |> filter(component %in% c("gap", "explained", "village"))
out(bind_rows(
  data.frame(Analysis = "Linear model", Sample = ge$sample, Group = lab(ge$group), Component = "Share of gap explained by village traits",
             Estimate = ge$share_traits, `95% lower` = ge$share_traits_lo, `95% upper` = ge$share_traits_hi, check.names = FALSE),
  data.frame(Analysis = "Fairlie decomposition", Sample = fv$country, Group = lab(fv$group),
             Component = c(gap = "Gap", explained = "Explained", village = "Village block")[fv$component],
             Estimate = fv$est, `95% lower` = fv$lo, `95% upper` = fv$hi, check.names = FALSE)), "Table_S12_village_traits_gaps.csv")

# S16 socio-economic decomposition (pp)
g <- tb("socioeconomic_gelbach")
q <- c(base = "Within-village gap, base model", full = "Within-village gap, with all factors", explained = "Explained by all factors",
       Education = "Explained by education", Labour = "Explained by labour", Tenure = "Explained by tenure",
       `Off-farm and assets` = "Explained by off-farm work and assets", Shocks = "Explained by shocks",
       gap_owned = "Group gap in plot ownership", gap_cert = "Group gap in land certificate")
out(data.frame(Sample = g$sample, Group = lab(g$group), Quantity = unname(q[g$part]), `Estimate (pp)` = 100 * g$est,
               `95% lower` = 100 * g$lo, `95% upper` = 100 * g$hi, Plots = g$plots, `Enumeration areas` = g$eas, check.names = FALSE),
    "Table_S16_socioeconomic_decomposition.csv")

# S17 same household
h <- tb("household_plot_gaps")
out(transmute(h, Sample = sample, Model = model, `Gap (female minus male manager)` = est, SE = se, `95% lower` = lo, `95% upper` = hi, p = p,
              Plots = plots, Households = households, EAs = eas), "Table_S17_same_household.csv")

# S18 Fairlie without plot size and inputs, beside the base run
fa <- tb("fairlie_decomposition") |> mutate(Run = "All covariates"); fb <- tb("fairlie_decomposition_noinputs") |> mutate(Run = "Without plot size and inputs")
f2 <- bind_rows(fa, fb) |> filter(!is.na(estimate))
out(transmute(f2, Run, Country = country, Group = lab(group), Component = component, Estimate = estimate, `95% lower` = lo, `95% upper` = hi,
              `Share of gap` = ifelse(gap_excl0, share_of_gap, NA), Plots = n), "Table_S18_fairlie_without_inputs.csv")

# S19 Ethiopian purity by group and yield checks
pg <- tb("eth_dna_purity_by_group"); zc <- tb("eth_yield_zero_counts"); yc <- tb("eth_yield_checks")
out(transmute(pg, Group = lab(group), `In group` = ifelse(in_group == 1, "yes", "no"), Plots = plots, `Purity 10th percentile` = p10,
              `Purity 25th percentile` = p25, `Purity median` = median, `Purity 75th percentile` = p75, `Purity 90th percentile` = p90,
              `Share at 70% or more` = share_ge70, `Share at 95% or more` = share_ge95), "Table_S19a_purity_by_group.csv")
out(transmute(zc, Group = lab(group), `In group` = ifelse(in_group == 1, "yes", "no"), `DNA improved` = ifelse(dna95 == 1, "yes", "no"),
              Plots = plots, `Zero or missing yield` = zero_or_missing), "Table_S19b_zero_yield_counts.csv")
tl <- c("(Intercept)" = "Intercept", "vclassimproved OPV" = "Improved open-pollinated variety", vclasshybrid = "Hybrid", poorest40 = "Poorest 40%",
        female_mgr = "Female manager", "dna95:poorest40" = "DNA improved x poorest 40%", "dna95:female_mgr" = "DNA improved x female manager")
out(transmute(yc, Model = model, Term = unname(tl[term]), Estimate = est, SE = se, p = p, Plots = plots), "Table_S19c_yield_checks.csv")

# S20 subsidies
gs <- tb("gha_subsidy_shares"); ns <- tb("nga_w2_govt_fertiliser_shares")
lv <- function(g, l) ifelse(g == "quint", paste("Wealth quintile", l),
                     ifelse(g == "female_head", ifelse(l == 1, "Female head", "Male head"),
                     ifelse(g == "north", ifelse(l == 1, "North", "South"),
                     ifelse(g == "poorest40", ifelse(l == 1, "Poorest 40%", "Rest"), ifelse(g == "youth_head", ifelse(l == 1, "Head under 35", "Head 35 or older"), paste(g, l))))))
out(bind_rows(
  data.frame(Country = "Ghana 2009/10", Group = lv(gs$group, gs$level), `Received subsidy or government fertiliser` = gs$received, SE = gs$se,
             `Used fertiliser` = gs$used_chemical, `Rao-Scott p` = gs$rao_scott_p, check.names = FALSE),
  data.frame(Country = "Nigeria 2012/13", Group = lv(ns$group, ns$level), `Received subsidy or government fertiliser` = ns$govt, SE = ns$se,
             `Used fertiliser` = ns$used_fert, `Rao-Scott p` = ns$rao_scott_p, check.names = FALSE)), "Table_S20a_subsidy_shares.csv")
gc <- tb("gha_subsidy_cells"); nc <- tb("nga_w2_govt_fertiliser_cells")
cl2 <- function(d, ct, rc) data.frame(Country = ct, Group = lab(d$group), `In group` = ifelse(d$level == 1, "yes", "no"), Households = d$households,
                                       `Fertiliser users` = d$users, Received = d[[rc]], check.names = FALSE)
out(bind_rows(cl2(gc, "Ghana 2009/10", "received"), cl2(nc, "Nigeria 2012/13", "received_govt")), "Table_S20b_subsidy_cells.csv")
gw <- tb("gha_subsidy_wald"); nw <- tb("nga_w2_govt_fertiliser_wald")
out(bind_rows(data.frame(Country = "Ghana 2009/10", Sample = c(all = "All farm households", users = "Fertiliser users", "users, with farm area" = "Fertiliser users, with farm area")[gw$sample], Term = lab(gw$term), Coefficient = gw$coef, F = gw$F, p = gw$p),
              data.frame(Country = "Nigeria 2012/13", Sample = c("fertiliser users" = "Fertiliser users", "fertiliser users, with farm area" = "Fertiliser users, with farm area")[nw$sample], Term = lab(nw$term), Coefficient = nw$coef, F = nw$F, p = nw$p)),
    "Table_S20c_subsidy_models.csv")

# S1 data sources (descriptive)
out(data.frame(Source = c("LSMS-ISA harmonised panel (Ethiopia, Malawi, Mali, Niger, Nigeria, Tanzania)", "Ghana GSPS Wave 3 (2018/19)",
    "Kenya CIMMYT-KALRO panel (2010, 2013)", "Ethiopia ESS4 DNA subsample (2018/19)", "Nigeria IITA cassava DNA survey (2015)",
    "Ghana GSPS Wave 1 (2009/10)", "Nigeria General Household Survey Panel Wave 2 (2012/13)"),
  Unit = c("Plot (all crops), survey-weighted", "Crop plot, unweighted", "Maize-growing household, unweighted", "Maize plot, survey-weighted",
    "Household (cassava), unweighted", "Farm household, survey-weighted", "Farm household, survey-weighted"),
  Measure = c("Farmer reports the seed on the plot as improved (harmonised by Bentze and Wollburg; question wording differs by country)",
    "Farmer names a variety from the 125-name list in the seed module; lower bound counts released varieties and commercial hybrids only",
    "Household used hybrid maize seed in the season (hybrid use)",
    "Germplasm purity of a released variety of 95% or more (DNA fingerprint); hybrid or improved OPV from the matched variety",
    "Any fingerprinted cassava plot matches an improved clone (DNA); self-report = improved variety listed in the roster",
    "Fertiliser wholly or partly from the government subsidy programme; improved seed from the seed module",
    "Free or purchased fertiliser from a government source"),
  `Recycled seed` = c("Counted as improved where the farmer calls it improved (Ethiopia codes include recycled improved seed)", "Not distinguished",
    "Not distinguished", "Recycled hybrid seed loses purity and can fall below 95%", "Clonal crop; stems copied without genetic loss", "Not distinguished", "Not applicable"),
  `Used in` = c("Figs. 1, 2, 3, 6, S1-S7, S9, S10; Tables S2, S4-S6, S9-S12, S14-S18", "Figs. 1a, S1e; Table S3", "Figs. 1d, S1i, S4; Kenya food insecurity model",
    "Figs. 4, 5, S11; Tables 1, S7, S8, S13, S19", "Figs. 4, S8; Table S8", "Fig. S12; Table S20", "Fig. S12; Table S20"), check.names = FALSE),
  "Table_S1_data_sources.csv")
cat("written:", length(list.files(od)), "files\n")

# S21-S30, second review round
ctry <- function(x) unname(ifelse(x %in% names(grp), grp[x], x))
mv <- tb("moved_plots_by_country")
out(transmute(mv, Country = country, Plots = plots, EAs = eas, `Plots more than 5 km from the EA main point` = moved_plots, `Share of plots` = moved_share,
              Households = moved_households, `Median distance of those plots (km)` = median_km_moved), "Table_S21_moved_households.csv")
wc <- tb("wealth_and_weight_checks")
out(transmute(wc, Check = check, Group = ctry(term), Gap = ame, `95% lower` = lo, `95% upper` = hi, p = p, Plots = plots), "Table_S22a_wealth_checks.csv")
ac <- tb("asset_index_consumption")
out(transmute(ac, Country = country, Wave = wave, Households = households, `Spearman rho, index as released` = rho_released,
              `Sign of correlation with urban` = sign_urban, `Spearman rho, oriented index` = rho_oriented, `Distinct index values` = distinct_values), "Table_S22b_asset_index_consumption.csv")
gc2 <- tb("gaps_by_crop")
out(transmute(gc2, `Main crop` = sub("^Main crop: ", "", check), Group = ctry(term), Gap = ame, `95% lower` = lo, `95% upper` = hi, p = p, Plots = plots,
              `Share of plots improved` = share_improved), "Table_S23_gaps_by_crop.csv")
na2 <- tb("nonadopters_by_village_use")
out(transmute(na2, Country = country, `Non-adopting plots` = nonadopting_plots, `Poorest 40%: share in lowest-use third of villages` = poor_in_lowest_third,
              `Female managers: share in lowest-use third` = female_in_lowest_third, `All non-adopters: share in lowest-use third` = all_in_lowest_third), "Table_S24_nonadopters_by_village_use.csv")
pc2 <- tb("eth_purity_continuous")
st <- c(frac = "Mean purity (fractional logit)", q = "Purity percentile", thr = "Share at or above threshold")
out(transmute(pc2, Group = ctry(group), Quantity = unname(st[stat]), Level = level, Estimate = estimate, `95% lower` = lo, `95% upper` = hi, SE = se,
              `Joint band lower` = band_lo, `Joint band upper` = band_hi, `Share of plots meeting threshold` = share_meeting, Units = units), "Table_S25a_purity_continuous.csv")
ss <- tb("eth_dna_by_seed_source")
out(transmute(ss, `Seed saved from last season` = saved, `Seed purchased` = bought, Plots = plots, `Share high-purity (95% or more)` = share_dna95,
              `Median purity (%)` = median_purity, `Share reported improved` = share_report_improved), "Table_S25b_purity_by_seed_source.csv")
md <- tb("dna_mdd")
out(transmute(md, Sample = sample, Check = check, Group = ctry(group), Measure = recode(measure, "Self-report" = "Farmer report", "Self-report minus DNA" = "Report minus DNA"),
              Estimate = estimate, SE = se, `Minimum detectable difference (80% power)` = mdd, n = n), "Table_S25c_dna_detectable_differences.csv")
ym <- tb("eth_yield_model")
tl2 <- c("(Intercept)" = "Intercept", "vclassimproved OPV" = "Improved OPV (DNA)", vclasshybrid = "Hybrid (DNA)", poorest40 = "Poorest 40%", female_mgr = "Female manager",
         "dna95:poorest40" = "High-purity x poorest 40%", "poorest40:dna95" = "High-purity x poorest 40%", "dna95:female_mgr" = "High-purity x female manager",
         "female_mgr:dna95" = "High-purity x female manager", chem = "Chemical fertiliser", org = "Organic fertiliser", irrigated_field = "Irrigated",
         soilq_good = "Good soil", log_land = "Log plot area", ext = "Extension contact")
out(transmute(ym, Model = model, Term = unname(ifelse(term %in% names(tl2), tl2[term], term)), Estimate = est, SE = se, p = p, `Residual df` = df_resid, Zones = zones),
    "Table_S26a_yield_models.csv")
s26 <- read.csv(file.path(od, "Table_S26a_yield_models.csv"), check.names = FALSE); yg <- tb("eth_yield_gain"); ge <- tb("natural_units_components") |> filter(quantity %in% c("gain_ea", "gain_zone_minus_ea"))
s26 <- bind_rows(data.frame(Model = c("A without interactions", "B without interactions", "EA fixed effects without interactions", "Zone minus EA gain, joint bootstrap"), Term = "High-purity (DNA)",
                            Estimate = c(yg$est, ge$estimate), SE = c(yg$se, ge$se), p = c(yg$p, 2 * pnorm(-abs(ge$estimate / ge$se))),
                            `95% lower` = c(yg$est - qt(0.975, c(61, 55)) * yg$se, ge$lo), `95% upper` = c(yg$est + qt(0.975, c(61, 55)) * yg$se, ge$hi), check.names = FALSE), s26)
out(s26, "Table_S26a_yield_models.csv")
nu <- tb("natural_units"); nc2 <- tb("natural_units_components")
out(transmute(nu, Group = ctry(group), `Gain model` = gain_model, `Gap (DNA)` = gap, `Gain (log yield)` = gain_log, `Base yield (kg/ha)` = base_kg_ha,
              `Yield cost per plot (kg/ha)` = yield_kg_ha, `95% lower` = lo, `95% upper` = hi), "Table_S26b_yield_cost_joint_bootstrap.csv")
fm <- tb("food_security_month_checks") |> filter(term == "imp_share")
out(transmute(fm, Country = country, Model = model, Estimate = est, SE = se, p = p, Households = households, Observations = obs, Clusters = clusters), "Table_S27a_diet_month_checks.csv")
out(transmute(tb("hdds_descriptives"), Country = country, Wave = wave, Households = households, `Mean food groups` = hdds_mean, `SD` = hdds_sd), "Table_S27b_diet_descriptives.csv")
oc <- tb("food_security_observed_change")
out(transmute(oc, Country = country, `Households whose share changed` = changers, `Median absolute change in share` = median_abs_change, `Coefficient` = est, SE = se,
              `Food groups per median change` = hdds_per_observed_change, `95% lower` = lo, `95% upper` = hi, `In SD of the score` = in_sd), "Table_S27c_diet_observed_change.csv")
ll2 <- tb("food_security_leads_lags") |> filter(term %in% c("share_lag", "imp_share", "share_lead"))
out(transmute(ll2, Panel = panel, Model = model, Term = recode(term, share_lag = "Previous-wave share", imp_share = "Current share", share_lead = "Next-wave share"),
              Estimate = est, SE = se, p = p, Households = households), "Table_S27d_diet_leads_lags.csv")
cw <- tb("gaps_ame_by_country_wave")
out(transmute(cw, Country = country, Wave = wave, `Primary wave` = ifelse(primary, "yes", "no"), Group = ctry(group), Gap = ame, SE = se, `95% lower` = lo, `95% upper` = hi,
              p = p, `Adjusted p` = p_bh, Plots = plots), "Table_S28a_country_logits.csv")
for (f in c("Table_S2a_regional_shares.csv", "Table_S2c_within_region_gaps.csv")) {   # spelling of two region names in the boundary file
  s2 <- read.csv(file.path(od, f), check.names = FALSE); s2$Region <- recode(s2$Region, Dossa = "Dosso", Koulikouro = "Koulikoro")
  write.csv(s2, file.path(od, f), row.names = FALSE, na = "") }
out(transmute(tb("ken_hybrid_gaps"), Year = sample, Group = ctry(group), Gap = ame, `95% lower` = lo, `95% upper` = hi, p = p, `Adjusted p` = p_bh, Households = n), "Table_S28b_kenya_gaps.csv")
out(transmute(tb("ken_food_insecurity_fe"), Model = model, Term = term, Estimate = estimate, SE = se, p = p, Households = n_hh, Switchers = switchers, `Mean HFIAS` = hfias_mean),
    "Table_S28c_kenya_food_insecurity.csv")
ms <- tb("maihda_summary"); mb <- tb("maihda_bootstrap_ci"); mc <- tb("maihda_checks")
out(bind_rows(transmute(ms, Model = model, `Stratum variance` = stratum_var, `EA variance` = ea_var, VPC = VPC, PCV = PCV, Plots = plots, EAs = eas),
              data.frame(Model = paste("Bootstrap 95% interval:", mb$stat), `Interval lower` = mb$lo, `Interval upper` = mb$hi, Draws = mb$draws, check.names = FALSE),
              transmute(mc, Model = paste("Check:", sample), VPC = VPC1, `VPC, additive model` = VPC2, PCV = PCV, `EA share of variance` = EA_VPC1)), "Table_S28d_maihda.csv")
mz <- tb("gaps_maize_vs_cassava")
out(transmute(mz, Country = country, Wave = wave, Group = ctry(group), `Maize plots` = plots_maize, `Cassava plots` = plots_cassava, `Maize share improved` = improved_maize,
              `Cassava share improved` = improved_cassava, `Maize gap` = gap_maize, `Cassava gap` = gap_cassava, `Difference (cassava minus maize)` = diff,
              `95% lower` = diff_lo, `95% upper` = diff_hi), "Table_S28e_nigeria_crops.csv")
gs2 <- tb("gaps_by_gender_measure_split"); gn2 <- tb("gender_category_split_counts")
out(transmute(gs2, Country = country, Contrast = contrast, Gap = ame, `95% lower` = lo, `95% upper` = hi, p = p, `Adjusted p` = p_bh), "Table_S29a_gender_split.csv")
out(transmute(gn2, Country = country, Category = gcat2, Plots = plots), "Table_S29b_gender_split_counts.csv")
hp <- tb("household_plot_sample_profile")
out(transmute(hp, Country = country, `Male-headed households` = type, Households = households, `Plots per household` = plots_per_hh, `Farm area (ha)` = farm_ha,
              `Household size` = hh_size, `Share poorest 40%` = poorest40, `Share with any improved seed` = any_improved, `Share with primary education` = primary_education),
    "Table_S30_same_household_sample_profile.csv")
dd <- tb("dna_gaps") |> filter(measure == "Self-report minus DNA")
out(transmute(dd, Sample = sample, Check = check, Group = ctry(group), `Report minus DNA` = estimate, `95% lower` = lo, `95% upper` = hi, `90% lower` = lo90, `90% upper` = hi90,
              p = p, `Equivalence p (2 pp)` = p_equiv_2pt, `Equivalence p (3 pp)` = p_equiv_3pt, `Equivalence p (4 pp)` = p_equiv_4pt, `Equivalence p (5 pp)` = p_equiv_5pt,
              `Equivalence p (6 pp)` = p_equiv_6pt, n = n), "Table_S25d_report_minus_dna.csv")
du <- tb("eth_dna_unweighted")
out(transmute(du, Group = ctry(group), Measure = measure, `Gap, unweighted` = estimate, `95% lower` = lo, `95% upper` = hi), "Table_S25e_ethiopia_unweighted.csv")

# S31-S38: third-round checks (33_round3_checks.R, 22b)
pp <- function(v) 100 * v
he <- tb("gap_heterogeneity"); wo <- tb("gaps_logit_without_mw_tz"); rl <- tb("gaps_relative")
out(transmute(he, Group = ctry(group), Countries = countries, `Cochran Q` = Q, df = df, p = p, `I2` = I2, `Inverse-variance pooled gap (pp)` = pp(iv_pooled)), "Table_S31a_gap_heterogeneity.csv")
out(transmute(wo, Sample = sample, Group = ctry(term), `Gap (pp)` = pp(ame), `95% lower` = pp(lo), `95% upper` = pp(hi), p = p, Plots = plots), "Table_S31b_logit_without_malawi_tanzania.csv")
out(transmute(rl, Country = country, Group = ctry(group), `Gap (pp)` = pp(gap), `Mean use` = mean_use, `Gap relative to mean use` = relative_gap, `Adjusted p` = p_bh), "Table_S31c_relative_gaps.csv")
sh <- tb("same_household_extended")
out(transmute(sh, Sample = sample, Model = model, `Gap (pp)` = pp(est), `95% lower` = pp(lo), `95% upper` = pp(hi), `Equivalence p (5 pp)` = p_equiv_5pt,
              Plots = plots, Households = households, EAs = eas), "Table_S32_same_household_extended.csv")
gb <- tb("gender_split_bootstrap")
out(transmute(gb, Country = country, Contrast = recode(contrast, fm_mhh_allfemale = "Women in male-headed households, all-female plots",
              fm_mhh_mixed = "Women in male-headed households, mixed plots", fh_married = "Female head, married", fh_unmarried = "Female head, not married",
              diff_allfemale_minus_mixed = "All-female minus mixed"), `Gap (pp)` = pp(est), `95% lower` = pp(lo), `95% upper` = pp(hi), p = p_boot,
              Plots = plots, Households = households, EAs = eas), "Table_S33_gender_split_bootstrap.csv")
mg <- tb("maize_gaps_by_country")
out(transmute(mg, Sample = sample, Group = ctry(term), `Gap (pp)` = pp(ame), `95% lower` = pp(lo), `95% upper` = pp(hi), p = p, Plots = plots), "Table_S34_maize_gaps_by_country.csv")
mr <- tb("moved_rule_sensitivity")
out(transmute(mr, Country = country, Rule = rule, Group = ctry(term), `Within-village gap (pp)` = pp(est), `95% lower` = pp(lo), `95% upper` = pp(hi), Plots = plots, EAs = G),
    "Table_S35_moved_rule_sensitivity.csv")
nz <- tb("nonadopters_no_adopter_villages")
out(transmute(nz, Country = country, `All non-adopters` = all, `Poorest 40% non-adopters` = poorest40, `Female-managed non-adopters` = female_mgr), "Table_S36_nonadopters_zero_villages.csv")
de <- tb("dna_ea_comparison"); dr <- tb("dna_ea_regions"); ss <- tb("eth_seed_source_by_group")
out(transmute(de, `EAs with DNA data` = ifelse(dna_ea, "yes", "no"), EAs = eas, Plots = plots, `Reported improved share` = improved_report, `Poorest 40% share` = poorest40,
              `Female-managed share` = female_mgr), "Table_S37a_dna_ea_comparison.csv")
out(transmute(dr, `EAs with DNA data` = ifelse(dna_ea, "yes", "no"), Region = tools::toTitleCase(tolower(admin_1_name)), Plots = plots, Share = share), "Table_S37b_dna_ea_regions.csv")
out(transmute(ss, Group = ctry(group), Level = ifelse(level == 1, "yes", "no"), Plots = plots, `Saved seed` = saved, Purchased = purchased, `High-purity` = high_purity),
    "Table_S37c_seed_source_by_group.csv")
es <- tb("event_study_hdds_share50")
out(transmute(es, Panel = panel, `Event time` = l, Estimate = est, SE = se, `95% lower` = lo, `95% upper` = hi, p = p, Switchers = switchers), "Table_S38_event_study_half_area.csv")

# S39-S40: diet measure checks and Malawi household checks (34_round3_data_checks.R)
cc <- tb("food_security_coupon_check") |> filter(term %in% c("imp_share", "coupon", "fert_share"))
out(transmute(cc, Model = model, Term = recode(term, imp_share = "Improved seed share", coupon = "Any input coupon", fert_share = "Fertiliser share"),
              Estimate = est, SE = se, p = p, Households = households), "Table_S39a_malawi_coupon_check.csv")
out(transmute(tb("hdds_ceiling"), Country = country, Wave = wave, Households = households, `Mean food groups` = mean, `Share with 11 or 12 groups` = share_11_12,
              `Share with 12 groups` = share_12), "Table_S39b_diet_score_ceiling.csv")
ew <- tb("food_security_ethiopia_last_wave") |> filter(term == "imp_share")
out(transmute(ew, Sample = model, Estimate = est, SE = se, p = p, Households = households), "Table_S39c_ethiopia_without_last_wave.csv")
out(transmute(tb("food_outcome_counts"), Country = country, Wave = wave, Households = households, `With diet score` = with_hdds, `With consumption` = with_cons,
              `With both` = both), "Table_S39d_diet_consumption_counts.csv")
out(transmute(tb("head_residence"), Country = country, `Male-headed households` = type, Households = households, `Head away 6 or more of past 12 months` = head_away_6plus,
              `Head away at least 1 month` = head_away_any), "Table_S40_head_residence.csv")
jc <- tb("joint_management_counts"); jg <- tb("joint_management_gaps")
out(transmute(jc, Country = country, `Management type` = mtype, Plots = plots, `Share of plots` = share, `Coded female manager in the harmonised file` = harmonised_female,
              `Share improved` = improved), "Table_S41a_joint_management_counts.csv")
out(transmute(jg, Country = country, `Management type` = term, `Gap against sole male (pp)` = 100 * est, `95% lower` = 100 * lo, `95% upper` = 100 * hi, p = p, Plots = plots, EAs = eas),
    "Table_S41b_joint_management_gaps.csv")

# code names to labels in every table
vl <- c(chem = "Chemical fertiliser", org = "Organic fertiliser", irrigated_field = "Irrigated", soilq_good = "Good soil", log_land = "Log plot area",
        ext = "Extension contact", poorest40 = "Poorest 40%", female_mgr = "Female manager", no_primary = "No primary education in household",
        small_farm_lag = "Smallest 40% of farms, previous wave", hybrid = "Hybrid maize", hh_size = "Household size", log_maize_ha = "Log maize area",
        hyb_x_poor = "Hybrid x poorest 40%", hyb_x_female = "Hybrid x female farmer", main = "Main", interactions = "With interactions")
for (f in list.files(od, pattern = "\\.csv$", full.names = TRUE)) {
  d <- read.csv(f, check.names = FALSE, colClasses = "character"); ch <- FALSE
  for (cn in intersect(c("Item", "Group", "Term", "Model"), names(d))) { k <- d[[cn]] %in% names(vl); if (any(k)) { d[[cn]][k] <- vl[d[[cn]][k]]; ch <- TRUE } }
  if (ch) write.csv(d, f, row.names = FALSE, na = "") }
