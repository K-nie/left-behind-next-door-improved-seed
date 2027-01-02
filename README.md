# Poverty and gender gaps in improved seed use: code and result tables

Code and result tables for the paper "Poverty and gender gaps in improved seed use: DNA fingerprinting and survey evidence from six sub-Saharan African countries" by Benjamin Narh-Madey, Pearl Abu, Alice Taatiere Dery, Charles Nelimor, Nancy Nketiah, Ethelyn Forchibe, Theresah Ankamah-Yeboah, Obaiya Grace Utoblo, Comfort Frimpomaa Kwakye, Akua Adu-Gyamfi and Benjamin Aboagye Danso.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25742630

The scripts rebuild every table and figure in the paper and its supplement from the survey data. The survey microdata are not included, since their terms of use do not allow redistribution.

## Data

Download each source and save it under `data/raw/` as listed.

| Source | Save to | Where to get it |
|---|---|---|
| LSMS-ISA harmonised panel (Bentze and Wollburg 2025): `Plot_dataset.dta`, `Plotcrop_dataset.dta`, `Household_dataset.dta`, `Individual_dataset.dta` | `data/raw/lsms_harmonised/` | https://doi.org/10.5281/zenodo.14016543 |
| Malawi Integrated Household Panel Survey 2010–2019 (agriculture modules D and E, household roster) | `data/raw/malawi/ihps/` | World Bank Microdata Library |
| Nigeria General Household Survey Panel, Wave 2 (2012/13) | `data/raw/nigeria/ghsp_w2/` | World Bank Microdata Library |
| Nigeria General Household Survey Panel, Wave 4 (2018/19), plot roster and household roster | `data/raw/nigeria/ghsp_w4/` | World Bank Microdata Library |
| Ethiopia Socioeconomic Survey 2018/19, community and household modules | `data/raw/ethiopia/ess4_2018/` | World Bank Microdata Library |
| Ethiopian barley, maize and sorghum DNA data (Kosmowski et al. 2021), file `ess4_dna_new.dta` in the replication files | `data/raw/ethiopia/dna_ess4_kosmowski/` | https://doi.org/10.3886/E124681V9 |
| Ethiopian maize DNA replication data (Jovanovic and Ricker-Gilbert 2025) | `data/raw/ethiopia/ifpri_replication/` | https://doi.org/10.7910/DVN/CNLIJO |
| Nigerian cassava DNA fingerprinting survey, 2015 (Wossen et al. 2019) | `data/raw/nigeria/iita_cassava_dna/` | IITA data portal, CC BY: https://data.iita.org/dataset/4226eb42-16ff-4b9c-8985-c79d65cfbcdd |
| Ghana Socioeconomic Panel Survey, Waves 1 and 3 | `data/raw/ghana/gsps/` | https://doi.org/10.7910/DVN/E5QP0F |
| CIMMYT–KALRO Kenya rural household panel, 2010 and 2013 | `data/raw/kenya/cimmyt_panel/` | https://hdl.handle.net/11529/10548820 |
| CHIRPS v2.0 monthly rainfall | `data/raw/spatial/chirps/` | https://data.chc.ucsb.edu/products/CHIRPS-2.0 |
| geoBoundaries first-level boundaries (CGAZ composite and Ghana) | `data/raw/spatial/geoboundaries/` | https://www.geoboundaries.org |

`data/raw/variety_registers/` holds the variety release years and the crosswalk of Ghana GSPS variety names to released varieties. Both are included, and their README describes how they were built from national seed catalogues.

## Running

Run from the top folder of this repository:

```
Rscript code/run_all.R
```

`code/run_all.R` runs the scripts in `code/R/` in order and writes their times to `output/run_all_log.txt`. A full run takes several hours on a four-core laptop. The multilevel bootstrap (`03_maihda.R`) and the village variance split (`24_village_variance.R`) take most of that time. Each script sets its own random seed. `code/build_supp_tables_xlsx.py` then combines the supplementary tables into one spreadsheet.

Software: R 4.5.3 and Python 3. Package versions are in `code/package_versions.csv` and `code/sessionInfo.txt`.

## Outputs

`output/tables/` holds every result table as CSV. `submission/supplementary_tables/` holds Supplementary Tables S1–S67 as CSV, built from `output/tables/` by `29_supp_tables.R` (S1–S41), `39_supp_tables_fp.R` (S42–S46) `47_supp_tables_rev.R` (S47–S52) `50_supp_tables_more.R` (S53–S56), `52_supp_tables_last.R` (S57–S59) and `54_supp_tables_round2.R` (S60–S67, from `53_round2.R`). `submission/main_tables/` holds main-text Tables 1 and 2, built by `47_supp_tables_rev.R`, with Table 2 revised by `54_supp_tables_round2.R`. `output/figures/` is filled by the figure scripts.

| Paper item | Script |
|---|---|
| Fig. 1 | `fig3_dna_pooled.R` |
| Fig. 2 | `fig1_village_map.R` |
| Fig. 3 | `fig2_village_gaps.R` |
| Fig. S15 | `fig4_yield_panel.R` |
| Figs. S1–S10 | `fig1_map.R`, `figS2` to `figS9`, `fig2_gaps.R`, `fig4_yields.R`, `fig7_subsidy.R` |
| Figs. S11–S14 | `fig3_where_who.R`, `fig5_yields.R`, `fig6_food.R`, `fig3_dna.R` |
| Tables 1 and 2 | `46_table1_use_rates.R`, `47_supp_tables_rev.R` |
| Tables S1–S67 | `29_supp_tables.R`, `39_supp_tables_fp.R`, `47_supp_tables_rev.R`, `50_supp_tables_more.R`, `52_supp_tables_last.R` and `54_supp_tables_round2.R`, from the tables written by the analysis scripts |

The analysis scripts and the results they produce:

| Script | Results |
|---|---|
| `01_build_plots.R` | Plot file, wealth groups, moved households |
| `02_access_gaps.R`, `02b_group_tests.R`, `09_robustness.R` | Country and pooled gaps and their checks |
| `03_maihda.R` | Intersectional multilevel model |
| `04_dna.R`, `31_dna_purity.R`, `04c_dna_three_crops.R`, `37_dna_pooled.R` | DNA against farmer report, Ethiopian purity, Ethiopian barley and sorghum, pooled DNA gaps |
| `36_yield_panel.R`, `38_yield_panel_checks.R`, `44_yield_panel_more.R` | Yield gains within household-crop units across waves, and their checks |
| `40_vouchers.R`, `41_seed_supply.R` | Malawi seed coupons, and seed sellers in Malawi and Ethiopia |
| `42_dna_misclassification.R`, `45_purity_continuous.R` | Farmer report against DNA by group, and Ethiopian maize purity |
| `43_wealth_weighting.R` | Pooled survey gaps under three weighting schemes |
| `51_last_checks.R` | Sign-reversal spread, net returns, asset-index concordance, concentration test, odds ratios, Tanzanian waves, absolute remoteness, barley rule and Nigerian control checks |
| `48_robustness_more.R`, `49_tanzania_joint.R` | Area, weight and crop checks on yields, village share on the probability scale, Bayesian and calibrated DNA checks, Tanzania 2019/20 plot decision-makers |
| `07_yield_gains.R`, `23_yield_aipw.R`, `14_natural_units.R` | Yield gains and their expression in kg/ha |
| `10_food_security.R`, `10b_food_checks.R`, `22_event_study.R`, `22b_event_study_share50.R`, `32_diet_revision.R` | Diet score and consumption models |
| `11_fairlie.R`, `27_socioeconomic.R` | Decompositions |
| `17_regions.R`, `17b_ea_shares.R`, `17c_region_tests.R` | Regional shares and within-region gaps |
| `20_within_village.R`, `21_village_traits.R`, `24_village_variance.R`, `24b_village_eth.R`, `25_village_gaps.R`, `28_household_plots.R` | Village and household analyses |
| `30_revision_checks.R`, `33_round3_checks.R`, `34_round3_data_checks.R`, `35_joint_management.R` | Further checks (wealth measures, heterogeneity, coupons, head residence, joint plot management) |
| `08a_ghana_subsidy.R`, `08b_nigeria_fertiliser.R`, `15_ghana_seed.R`, `16_kenya.R`, `18_gender_measures.R` | Supplementary analyses |

`code/acquisition/` holds the scripts used to download the public sources and to build the variety registers.

## Licence

Code: MIT (see LICENSE). Result tables and the variety registers: CC BY 4.0 (see LICENSE-tables.md).

## Citation

See CITATION.cff.
