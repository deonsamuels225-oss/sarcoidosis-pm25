# PM₂.₅ exposure scale and spatiotemporal disagreement

This v7.1 addendum supports the post hoc analyses in Tables S3 and S8. It leaves the original v7 files and four common-increment tests intact. The release asset contains only this directory. Extract it into the root of the [v7 repository](https://github.com/deonsamuels225-oss/sarcoidosis-pm25/tree/v7) or use the [v7.1 source tree](https://github.com/deonsamuels225-oss/sarcoidosis-pm25/tree/v7.1) directly.

## Public checks

Use Python 3.13.4 with the repository's requirements.txt. Run from the repository root with assertions enabled.

~~~sh
python verify.py
python gate6/analysis.py
~~~

The second command uses the existing public residuals, full-model coefficients and null-model diagnostics. It checks the area-first decomposition on the original samples, the two components of residual disagreement under both weighting schemes and the paired comparisons using the aggregate jackknife covariance matrices. It does not access health counts. The covariance matrices are supplied summaries and cannot be re-estimated from public coefficients alone.

## Full numerical verification with locally prepared inputs

~~~sh
python gate6/analysis.py --refit /path/to/analysis_directory
~~~

The argument points to the parent of 02_exposure/SWE.parquet and 02_exposure/USA.parquet. Follow the input definitions in the [data dictionary](../Data_dictionary.tsv) and [source notes](../SOURCES.md). Required columns are id, start, eligible (Boolean), CAMS, ACAG, age65, female, T2m__lag1_5, RH_est__lag1_5, Y and N. PM₂.₅ and weather refer to the five complete years before the start year. Exclude suppressed cells and jurisdictions with fewer than two observed periods. Leave protected counts missing. US mortality data must be obtained directly from CDC WONDER subject to its data-use terms.

This option first runs the public checks. It then uses the original replicate.py design and fitting functions to refit eight Poisson models and 280 paired area-deletion models. It recomputes null-model weights, jackknife covariances, deletion ranges, reversed entry order and the 46-area balanced US projections. The script verifies aggregates in memory and writes no model inputs or case counts.

## Files and interpretation

- **paired.csv** contains ratios of CAMS to ACAG rate ratios for separate residual IQR increments. The increments are in µg/m³. For a = (qC, −qA), the log-ratio standard error is the square root of aᵀVa. The three entries var_C, cov_CA and var_A describe the area-jackknife covariance V of the two unscaled slopes. Pointwise intervals and two-sided tests use G − 1 degrees of freedom. Holm correction covers four new comparisons. The eight-test sensitivity family includes the original four comparisons per 1 µg/m³. The two deletion ranges use fixed and re-estimated IQRs respectively.
- **components.csv** gives the percentage of the centred sum of squares of each product or their difference assigned to area, period, demographics and weather, area trends and residuals. The order column specifies which indicators entered first.
- **disagreement.csv** partitions the variance of the residual difference into squared differences in standard deviations and a term for imperfect correlation, following [Taylor (2001)](https://doi.org/10.1029/2000JD900719). Absolute components are in (µg/m³)². The denominator for each variance is the sum of weights. expected_count uses shared fitted counts from the corresponding Poisson model without PM₂.₅ for both projection and summary. balanced uses equal weights in 230 observations.
- **ranges.csv** reports minima and maxima of the two percentage shares across matched area omissions under equal weighting. These ranges describe influence. They are not confidence intervals.

The exposure percentages do not quantify contributions to differences in health associations. Sweden and the US have different outcomes. The two populations were analysed separately. The SHA256.tsv in this folder covers this addendum. The file at the repository root covers the original v7 files.

