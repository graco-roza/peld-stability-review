# Annual cross-taxon stability in Patos Lagoon

The [scientific report](REPORT.md) evaluates standardised annual community stability, population synchrony, cross-taxon concordance and measured environmental forcing. The [monthly analysis](../cross-taxon-stability/), [feasibility audit](../research-development/) and [stability pilot](../stability-pilot/) remain available as separate studies.

## Reproduce

Install the R packages listed in [software-versions.txt](software-versions.txt), then run the master script from the repository root.

```sh
Rscript --vanilla annual-cross-taxon-stability/run_all.R /path/to/PELD-project /path/to/public-archives
```

The first argument points to the original project containing the audited taxonomic crosswalk, local workbooks and monthly climate reconstruction. The second contains `phyto.zip`, `zoo.zip`, `ichthyo.zip`, `benthos.zip`, `fish.zip`, `shrimp.zip` and `daily_water.zip` from the [archive provenance manifest](../research-development/tables/public-archive-provenance.csv). The workflow uses the archive readers in the previous study and redirects their outputs into the new study's ignored staging directory. The cross-scale comparison also reads the local `matching-cases.rds` made by the [previous monthly workflow](../cross-taxon-stability/README.md). Run that workflow first to rebuild the monthly comparison after a fresh clone.

The master uses seed 2026, 999 stratified event draws, 999 population-shift draws for eligible contiguous blocks, and 1,999 temporal bootstrap draws. Set `PELD_ANNUAL_WORKERS` to change the number of fork workers on systems that support forking. Random streams are assigned by iteration and retain their mapping when the worker count changes. Figures require Cairo support, and the archive reader requires `unzip`.

An optional `PELD_VALIDATED_DISCHARGE` CSV accepts a daily ISO `date`, nonnegative `discharge_m3s`, `validated` equal to TRUE, and one `series_id` for the relevant outlet. Daily means require at least 80% valid observations within each season. The published run uses basin precipitation as a proxy and requires all twelve already quality-screened monthly values to calculate its annual sum.

| Scripts | Outputs |
|---|---|
| `00`–`03` | Event audit, validated inputs, station rosters, annual eligibility and abundance units |
| `04`–`06` | Incidence-frequency Hill diversity, independent stratified samples, annual species and aggregate profiles |
| `07`–`09` | Annual turnover, population–community decomposition and synchrony nulls |
| `10`–`12` | Concordance, environmental coverage and models, sampling and temporal sensitivities |
| `13`–`14` | Main and supplementary figures as vector PDF and 300 dpi PNG |

## Interpret the files

- [Protocol audit](results/record-and-protocol-audit.csv), [exclusions](results/exclusions.csv), [transformations](results/quantity-transformation-log.csv), [unit decisions](results/analysis-gates.csv), [station rosters](results/station-rosters.csv), and [annual eligibility](results/annual-retention.csv) specify the populations and observations each analysis represents. Event occurrence matrices only use documented sampling events. A verified non-detection can enter as zero. A missing survey, ambiguous identification or missing measurement is excluded or retained as missing according to the response.
- [Annual community index](results/annual-community-index.csv) distinguishes `incidence`, identified-species `abundance`, `all_bins` (aggregate over all measured identification bins) and `chlorophyll`. The two quantitative phytoplankton responses use separate panels. The scale constants for `log1p(A/c)` are 1,000 cells/L for phytoplankton and one measurement unit for fish, zooplankton and pink shrimp.
- [Coverage](results/annual-sample-coverage.csv), [Hill estimates](results/coverage-standardised-diversity.csv) and [curves](results/rarefaction-and-completeness-curves.csv) use independent events. Incidence Hill q = 1 and q = 2 describe frequency of detection. Attainment is checked against the one-event minimum and observed effort. Curves label extrapolation explicitly. [Balanced draws](results/stratified-resampling-diagnostics.csv) prioritise distinct sampled months within each seasonal stratum.
- [Annual composition](results/annual-composition-and-change.csv) uses rebuilt species profiles. [Balanced turnover](results/balanced-composition-and-change.csv) reports distributions from independent sampling draws conditional on the eligible years. Years denote the later year for change responses. Change rows retain counts of contributing event uses across both endpoints, so adjacent comparisons can each count the same original survey.
- [Decomposition](results/population-community-decomposition.csv) uses species-level absolute annual abundance, sample variance and all detected species for the primary estimate. Subperiod detrending is restricted to continuous runs of at least three years. Its bootstrap draws the within-run residuals and preserves the annual abundance means from the corresponding sampled years. Uncertainty from [balanced sampling](results/balanced-stability-uncertainty.csv) is reported separately from two-year temporal bootstrap intervals. Species summaries and abundance matrices are kept locally.
- [Concordance](results/annual-cross-taxon-concordance.csv) records actual shared calendar years, event support, stations and effect sizes. Ten to fourteen years is limited support. A gap prevents circular shifting the full matched record and leaves its null p-value empty. [Station sensitivity](results/station-standardisation-sensitivity.csv) predicts species abundance to every station from an additive station and year model with a log link. Its temporal intervals are conditional on that fit. High extrapolation is flagged when any predicted regional species mean is more than twice the highest observed station-year value for that species.
- [Environmental coverage](results/annual-environmental-coverage.csv), [associations](results/environmental-associations.csv), [predictor correlations](results/environmental-predictor-correlations.csv) and [pair adjustments](results/environmental-adjustment.csv) distinguish separate predictors from complete-case adjustment. Local water exposure reuses the relevant annual station roster and seasonal rules. Porto Rei's daily measurements are never assigned to other stations.

Restricted inputs, harmonised species records, resampling matrices and model objects stay in the Git-ignored `_local/` directory. Only code, aggregate CSVs, documentation and figures are versioned.

## References

The analytical definitions follow the [Patos Lagoon archive descriptor](https://doi.org/10.5194/essd-14-1015-2022), [incidence coverage standardisation in iNEXT](https://doi.org/10.1111/2041-210X.12613), and [Loreau–de Mazancourt population synchrony](https://doi.org/10.1086/589746). The Sørensen partition is checked against `betapart::beta.pair`.
