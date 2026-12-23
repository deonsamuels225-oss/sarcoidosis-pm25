# Sources and attribution

These scripts use area-level estimates and published aggregate results. The files in this repository do not include the original population grids, pollutant fields, site-level monitoring data, regional health counts or any individual-level records.

## Health data and denominators

- Sweden used [Socialstyrelsen diagnosis statistics](https://sdb.socialstyrelsen.se/if_par/val_eng.aspx) and [Statistics Sweden year-end populations](https://www.statistikdatabasen.scb.se/pxweb/en/ssd/START__BE__BE0101__BE0101A/BefolkningNy/). The outcome was annual specialist care with ICD-10 D86 as the principal diagnosis. A patient could contribute once in each county-year.
- US data came from [CDC WONDER multiple cause of death](https://wonder.cdc.gov/mcd.html). Use the [bridged-race files](https://wonder.cdc.gov/wonder/help/mcd.html) for 2009–2017 and [single-race files](https://wonder.cdc.gov/wonder/help/mcd-expanded.html) for 2018–2023. Access requires compliance with the provider's conditions. Preserve suppression and obtain authorised source tables directly. Resident populations were summed over each three-year period.

## Environmental and monitoring data

- [CAMS global reanalysis EAC4 monthly means](https://doi.org/10.24381/fd75fff2), surface PM₂.₅, parameter 210073. The annual mean weights each month by its number of days.
- [ACAG SatPM V6.GL.02.04](https://www.satpm.org/v6-gl-02-04), annual estimates from the Atmospheric Composition Analysis Group. See [Shen et al. (2024)](https://doi.org/10.1021/acsestair.3c00054). The original estimates, distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), were aggregated to population-weighted regional means.
- European Commission, Joint Research Centre, [GHS-POP R2023A](https://doi.org/10.2905/2FF68A52-5B5B-4A22-8F40-C41DA8332CFE). Both products used the 2000 residential population distribution at 30 arc seconds.
- [ERA5 monthly averaged data on single levels](https://doi.org/10.24381/cds.f17050d7) supplied air and dew-point temperatures at 2 m.
- Station observations came from [SMHI annual data](https://datavardluft.smhi.se/portal/yearly-statistics?P=6001) and [US EPA AirData](https://aqs.epa.gov/aqsweb/airdata/download_files.html).

Contains modified Copernicus Atmosphere Monitoring Service and Copernicus Climate Change Service information for 2003–2023, accessed in 2026 under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The study aggregated fields over time and by population, and estimated relative humidity from air and dew-point temperatures. Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus information or data contained herein.

The relevant provider terms continue to apply to source data. This repository does not grant additional rights to third-party material.
