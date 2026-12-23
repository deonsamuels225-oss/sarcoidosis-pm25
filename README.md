# PM₂.₅ exposure assessment and sarcoidosis burden

Analysis code and aggregate results for *Influence of PM₂.₅ exposure assessment on longitudinal associations with sarcoidosis burden in Sweden and the United States*.

The analyses compare CAMS and ACAG estimates of five-year PM₂.₅ exposure on identical observations within each country. Sweden contributed 336 county-years of specialist care data. The US panel comprised 239 three-year observations from 49 jurisdictions, with sarcoidosis recorded anywhere on the death certificate. The panels measure different outcomes. No patient records, raw mortality tables, suppressed values or original site-level extracts are distributed.

## Run with the public files

The analysis environment used Python 3.13.4. Run these commands in an activated virtual environment from the repository root. Leave Python assertions enabled.

~~~sh
python -m pip install -r requirements.txt
python verify.py
python scipilot.py plots
~~~

The verification script reconstructs 575 five-year averages per product from 1,512 area-year estimates and checks exposure summaries, monitor sample counts, eight rate ratios, four paired comparisons, Holm adjustment and weighted diagnostics. It checks numerical consistency against the included summaries. It does not refit health models from these summaries.

The plotting command writes Figures 2–4 and the graphical abstract to `plots/`. Figure 4 uses the archived sensitivity estimates. Figure 1 and supplementary illustrations are outside this plotting script. The manuscript layout was developed with Times New Roman. Font substitution may change the appearance of the output.

| Question | Files |
| --- | --- |
| Which estimates and observation periods were compared? | [Annual estimates](data/Annual_PM25.csv), [area-period points](checks/PlotPoints.csv) and [field definitions](Data_dictionary.tsv) |
| How much PM₂.₅ variation remained after adjustment? | [Equal weights](checks/Exposure.csv) and [alternative weights](checks/Null_weights.csv) |
| How did the products compare with ground measurements? | [Site summaries](checks/Monitors.csv), [residuals](checks/Monitor_residuals.csv) and [coverage](checks/Monitor_QC.csv) |
| How did the rate ratios differ? | [Rate ratios](data/Core_RR.csv), [paired tests](checks/Paired.csv) and [sensitivity estimates](data/Sensitivity_Log.csv) |

A health comparison divides the CAMS rate ratio by the ACAG rate ratio for the same 1 µg/m³ increment. Differences in monitor metrics use ACAG minus CAMS. Correlations measure covariation. Bias and root mean square error also quantify discrepancies on the concentration scale. ACAG uses ground measurements for calibration.

## Refit with separately obtained inputs

Obtain the necessary aggregate data under the respective providers’ conditions and prepare the harmonised inputs in the [data dictionary](Data_dictionary.tsv). The supplementary methods specify the original eligibility rules. Run the following commands in a working copy because they replace derived tables in `checks/`. Replace each example path with a local directory.

~~~sh
python monitor_screen.py /path/to/03_monitor
python replicate.py /path/to/analysis_directory
python diagnostics.py /path/to/analysis_directory
python verify.py
~~~

- `monitor_screen.py` checks annual EPA AirData extracts for PM₂.₅ parameter 88101 against the archived fingerprints. It expects `us2003.csv` through `us2023.csv`. It evaluates certification, site eligibility and coverage of five-year periods.
- `replicate.py` reads `02_exposure/SWE.parquet`, `02_exposure/USA.parquet`, `02_exposure/Exposure_Coverage.csv` and `03_monitor/Monitor_Eligibility.csv` under the analysis directory. It refits eight Poisson models and 280 single-area omissions. The paired jackknife omits the same area for each product. Four within-country, within-specification comparisons receive Holm adjustment.
- `diagnostics.py` uses the harmonised panels and annual observations for matched sites. It implements the 2,000-draw paired site bootstrap and uses fitted counts from null Poisson models as common weights. Seeds are 421507 for the US and 421508 for Sweden.
- Use 2003–2023 annual exposure estimates and the five calendar years preceding each outcome period. Exclude suppressed cells from modelling and never reconstruct them. The annual exposure file lists areas even if they did not contribute to the health models.

The repository starts with regional exposure estimates and matched analytical inputs. It does not automate grid downloads, geographic intersection, preparation of restricted outcomes, every sensitivity fit or the nested deletion analyses. A complete refit requires independently prepared inputs. See [sources and attribution](SOURCES.md).

## Versions

The v5 and v7 analysis tables are identical. The v7 plotting script updates the labels in Figure 2 and the graphical abstract. The calculations and plot coordinates are unchanged. The release manifest `SHA256.tsv` records file hashes. Use the version cited in the manuscript when reproducing the figures.
