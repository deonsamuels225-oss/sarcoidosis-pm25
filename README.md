# PM₂.₅ and sarcoidosis in Sweden and the United States

This archive accompanies manuscript v5. It contains reproducible diagnostics, aggregate model estimates, the code for the paired comparison, and plotting data for Figures 2–4 and the graphical abstract. It contains no individual records, suppressed counts, API credentials, or raw death tables. No software or data licence is granted by this archive. Check source terms and author approval before public deposit.

## Run with the included summaries

Use Python 3.13.4 and the packages in requirements.txt. Run these commands from the extracted directory.

```text
python verify.py
python scipilot.py plots
```

The area-period part of Figure 2 uses only the raw, adjusted and adjusted_trend rows of PlotPoints.csv. All five stages remain available for Table S2A. Figure 3 shows associations per 1 µg/m³. The ratios in panel B always compare the same concentration increment. Figure 4 uses the archived sensitivity estimates. Times New Roman was used locally. Font substitution on another system may change text widths. The unchanged Figure 1 and the two supplementary illustrations are supplied in the submission documents separately.

## Rerun from the research archive

Run each command with an existing, authorised copy of the indicated input directory. The programs rewrite derived CSVs inside checks only. Analyse a working copy of the archive.

```text
python monitor_screen.py PATH_TO_03_monitor
python replicate.py PATH_TO_GATE4_RUN
python diagnostics.py PATH_TO_GATE4_RUN
python verify.py
```

The EPA step needs the original us2003.csv through us2023.csv extracts for parameter 88101 from the [annual AirData files](https://aqs.epa.gov/aqsweb/airdata/download_files.html). The script verifies the frozen hashes, filters the continental and noncontiguous states and DC, and reports certification, site selection and five-year continuity. Site counts for certification categories may overlap before deduplication. The version without the certification requirement is a diagnostic only. Annual US eligibility in 2011 fell from 580 sites to 55 under the exact Certified rule. Coordinate rounding did not explain the 2007–2011 gap.

The second command needs 02_exposure/SWE.parquet, 02_exposure/USA.parquet, 02_exposure/Exposure_Coverage.csv and 03_monitor/Monitor_Eligibility.csv in the run directory. Exposure_Coverage contains region-year means. The script checks both sets of five-year averages against these means and uses only eligible area-periods. It reconstructs all linear projections and monitor diagnostics and refits the eight Poisson models and 280 single-area omissions. The paired jackknife uses the standard deviation of the leave-one-area log contrasts with divisor G, multiplied by sqrt(G−1). It uses t quantiles with G−1 degrees of freedom. Holm adjustment covers four tests.

The two helper functions for monthly unit conversion and population averaging document the upstream arithmetic. The replication starts with the archived region-year concentrations and matched locations. It does not download source grids, build geospatial polygons, reproduce all sensitivity fits or recalculate nested deletions. See Supplementary Methods S1–S9 for the upstream design and eligibility rules. US death data must be obtained separately under [CDC WONDER access conditions](https://wonder.cdc.gov/mcd.html). No suppressed values should be imputed or reconstructed.

## Contents

- data holds the small archived input summaries for the plots, the 1,512 derived region-year PM₂.₅ pairs, the 51-area FIPS list and annual EPA file fingerprints.
- checks holds the replicated estimates, exposure scatterplot coordinates, correlations and US selection counts.
- Data_dictionary.tsv defines the analytical units, keys and variables.
- SHA256.tsv fingerprints the files in this release. The archive is intended for author review before public sharing.


## Reading the two supplemental diagnostics

The site analysis starts with the complete annual rows selected in Supplementary Methods S3. Monitor_Eligibility.csv must have one row per eligible site and year, boolean common, country SWE or USA, type ending in Background for Swedish sites, integer year, site, site_orig and numeric annual obs, CAMS, ACAG in µg/m³. The site key includes the coordinates. site_orig represents the source station identifier. Use 2003–2023 only. Require both products on every matched record. The input is an authorised analysis extract, not included here.

diagnostics.py keeps a common sample with at least three years per site and two sites per year. Location totals have equal weight. The paired bootstrap redraws sites 2,000 times and repeats the site and year projections with and without local slopes. Samples use NumPy seeds 421507 and 421508 for the US and Sweden. All residual statistics use the common estimable observations. Monitor_QC.csv and Monitor_residuals.csv correspond to Figure 2E–F and Table S7. Differences are ACAG minus CAMS. The paired health ratio instead divides CAMS by ACAG per 1 µg/m³.

The null Poisson fits use aggregate patient or death counts, the original offset and covariates from the full specification, excluding PM₂.₅. Fitted counts weight both exposure series identically within a specification. Null_QC.csv and Null_weights.csv document Table S8. Weights can differ between the base and trend specifications. No unit-level mortality input or unit-level fitted counts are released. A complete rerun requires access to the aggregate input files described above.

## Scope of verification

verify.py rebuilds all 575 eligible five-year exposure windows for both products from data/Annual_PM25.csv. It checks plotted residual summaries, common samples, the four paired comparisons, Holm correction, the arithmetic of monitor differences, weighted variance fractions and fitted totals. Running verify.py alone cannot recreate the original health models or the site bootstrap. The full-data checks require replicate.py and diagnostics.py. Figure 1 and Figures S1 and S2 are unchanged from the previous analysis. The unchanged sensitivity estimates in Figure 4 use data/Sensitivity_Log.csv.

Data preparation is described in the supplementary document. Obtain source outcome data from the Swedish national diagnosis database and CDC WONDER, with Statistics Sweden populations and WONDER person-years, using the fixed windows in Table S1. Retain suppressed cells as unavailable. Aggregate native surface CAMS EAC4 and ACAG V6.GL.02.04 using the same GHS-POP 2000 weights, harmonise annual units and link the five preceding years. Rebuild ERA5 weather means, age and sex covariates as specified in S2 and S4. Keep US eligibility separate from the monitoring network. The ZIP does not replace provider licences or grant access to restricted input tables.
