# Variety release registers (manifest SP4)

`variety_release_years.csv` lists maize and cassava varieties released or registered in Ethiopia, Kenya, Nigeria and Ghana. It records the release year, aliases and owner as printed in official registers. It is used to date the varieties that households report.

Built 2026-12-11 with `python code/acquisition/build_variety_registers.py` run from the project root.

## Columns

`country, crop, variety_name, synonyms, release_year, releasing_body, source_url`

- One row per variety per source document. When two sources list the same variety, both rows are kept.
- `release_year` is blank when the source gives no year. Three FAO rows carry the year range exactly as printed (`2001/2002`, `1997/1998`).
- `synonyms` holds only aliases printed in the source, separated by `;`.
- `releasing_body` holds the organisation column each source prints. That column differs by source (see below). No source names the national release committee per row.
- `source_url` is the page or PDF the row was read from. Archived copies are cited by their Wayback Machine URL.

## Sources (all saved under `sources/`, logged as SP4 in `docs/download_log.csv`)

| Source | Edition | Rows | Year field used | `releasing_body` from |
|---|---|---|---|---|
| KEPHIS National Crop Variety List, kephis.org PDF | April 2023 (PDF dated 2023-04-17) | Kenya maize 407, cassava 15 | "Year of release in Kenya" | "Owner(s)/Licensee" |
| FAO West African Catalogue of Plant Species and Varieties (ECOWAS/UEMOA/CILSS), FAO 2008, ISBN 978-92-5-105965-4, chapters i0062e02 (maize) and i0062e04 (cassava) | 2008 | Nigeria maize 50, cassava 8; Ghana maize 21, cassava 11 | "Country and date of registration" (national catalogue registration year) | "Owner or source" |
| CSIR-CRI Catalogue of Crop Varieties Released & Registered in Ghana 2019 (cropsresearch.org; Wayback capture 2025-12-12, live page now 404) | 2019 | Ghana maize 54, cassava 29 | "Year Of Release" | "Applicant" |
| CSIR "Crop varieties released and registered in Ghana" PDF (csir.org.gh; Wayback capture 2026-05-15, host no longer resolves) | PDF created 2017-01-12 | Ghana maize 24, cassava 24 | none printed, all blank | none printed, all blank |
| Ethio-Seed portal, Ministry of Agriculture (ethioseed.moa.gov.et), "All Crop Varieties" list plus 64 variety detail pages (Wayback captures 2026-01 to 2026-03; live host refused connections) | portal data for budget year 2018 E.C. | Ethiopia maize 99, cassava 2 | "Year of Release" (shown as a date, year taken) | "Breeder Seed Maintainer" |

Total 744 rows. 147 have a blank `release_year`.

## Decisions and caveats

- **KEPHIS layout.** The first row on each PDF page sits above the ruled table. Rows were rebuilt from word positions using each page's table column edges (pdfplumber 0.11.11). Wrapped words were rejoined and 32 joins were corrected by hand (dictionary `fix` in the script). Numbering 301–315 does not exist in the PDF. Rows 219/220 and 393/394 are printed in one table row and were split.
- **KEPHIS rows left without a year (35).** Rows 293–299 and 395–408 insert a crop/kit label and shift the cells one column right. Rows 409–422 leave "Year of release in Kenya" empty. In all 35 rows the only year sits under "Year of release in other countries", so `release_year` was left blank. These are 2016 (293–299), 2021–2022 (395–408) and 2023 (409–422) entries if that column is read as the Kenya year.
- **KEPHIS duplicates.** Cassava rows 13–16 repeat rows 9–12. Maize rows 61/62 (WH501) and 144/145 (KH600-24A) are identical. Exact duplicates within one source were dropped (7 rows in total, including one Ethio-Seed duplicate). The same name with a different year (for example WH404 2008 and 2010) is kept as separate rows.
- **FAO catalogue.** Rows were transcribed by hand from columns 1–4. A year was entered only when the country cell prints "Country (year)" for that country alone. Multi-country cells with one trailing year (for example "Nigeria, Senegal (1987)", "Ghana, Mali (2002)") were left blank. The "date of creation" in the owner column was not used. Registration year in the national catalogue is reported as `release_year`. Varieties registered only in other countries were excluded.
- **Ghana CRI 2019 web catalogue.** Some names print with a literal `?` where the page lost a Ghanaian character (for example `?batanpa` for Obaatanpa). They are kept as printed. For cassava, and for maize line codes without a cross symbol, the "Pedigree/Line" value is entered as a synonym (for example Afisiafi, TMS 30572). Crosses, "OPV", "Hybrid", "Landrace" and "Proprietary" are not treated as aliases.
- **Ethio-Seed.** The list includes registered parental inbred lines (for example CML395, BKL001), and they are kept. 38 of the 102 maize and cassava detail pages were not archived. For those, the list-page name is used, and names truncated with `…` are kept as shown. Trailing pedigrees in parentheses were dropped from `variety_name`. Code aliases in parentheses went to `synonyms`. A year printed as "Jan. 1, 1" is treated as missing. Only 2 cassava varieties are listed on the portal.
- **Not used.** The Nigerian Seed Portal Initiative (seedportal.org.ng) lists release and registration years but does not identify itself as NASC or NACGRAB, so it was excluded. The kilimo.go.ke copy of the KEPHIS April 2023 list was not used because the host's TLS certificate had expired. The kephis.org copy was used instead.

## Tools

curl 8.7.1, pdftotext (poppler) 26.04.0, Python 3.14.3, pdfplumber 0.11.11.
