# Regional cross-taxon stability in Patos Lagoon

The [scientific report](REPORT.md) presents the four hypotheses, estimates and uncertainty. This analysis uses the [revised reconstruction](../annual-cross-taxon-stability/reconstruction-revision/) and represents the monitored regional footprint of each programme. The earlier analytical directories remain separate.

## Reproduce the workflow

Run the revised [reconstruction audit](../annual-cross-taxon-stability/reconstruction-revision/README.md) to create its local `reconstructed-events.rds`. The regional analysis also reads the verified, published [basin environmental summaries](../annual-cross-taxon-stability/results/annual-basin-environment.csv). Run the following from the repository root with the packages listed in [software-versions.txt](software-versions.txt).

```sh
Rscript --vanilla regional-cross-taxon-stability/run_all.R
```

The fixed seed is 2026. Set `PELD_REGIONAL_WORKERS=1` to fit environmental scenarios serially. Parallel scenarios retain the same year-based bootstrap seeds. The workflow uses 999 stratified composition or circular-shift draws and 1,999 temporal bootstrap draws. The master exports aggregate CSVs, vector PDFs and 300 dpi PNGs. Original observations, event matrices, taxon-by-year profiles and taxon-level population summaries remain in ignored local directories.

| Stage | Analyses |
|---|---|
| `01`–`02` | Regional annual communities, sampling coverage and effort-matched composition |
| `03`–`04` | Observed and coverage-standardised diversity, abundance-weighted Hill numbers and paired stability estimates |
| `05`–`06` | Population variance, covariance, synchrony, mechanism contrasts and circular shifts |
| `07`–`09` | Multidimensional and cross-taxon concordance, multivariate summaries and environmental associations |
| `10`–`11` | Sensitivity tables and main and supplementary figures |

Optional `PELD_VALIDATED_DISCHARGE` accepts a daily CSV with ISO `date`, nonnegative `discharge_m3s`, `validated` equal to TRUE and a single `series_id`. The published run has no validated discharge series. Precipitation remains a separate hydrological proxy and requires all twelve quality-screened months. Optional `PELD_VALIDATED_PHYTO_TOTALS` accepts independently determined total cell concentrations with archive event `id`, `cells_per_litre` and `validated`. The published run has no such independent measurements.

## Analysis decisions

- Primary weighting averages replicate events within station-month, calendar months within observed seasons, seasons within the station-year, and stations within each year. March and August are the two benthic periods. Quantities are cells/L for phytoplankton, archive counts on the verified corer effort scale for benthos, and individuals per haul for fish. The annual sum of regional taxon means is an index for the monitored footprint.
- The available-data design flags missing stations and seasons. The fixed sensitivity requires all roster stations to have observations in all nominal seasons, with quantity coverage verified separately. It excludes Marambaia throughout, as this former fish station was discontinued. The available-data sensitivity includes fish 2020 and 2021. Benthic 2015–2016 quantities are withheld in all scenarios, and their incidence remains available. Genus-level harmonisation aggregates known genera and retains unresolved higher bins.
- Abundance and diversity levels and changes use 2000–2014 for the primary matched estimates. Composition uses consecutive intervals within 2000–2016. Full-record estimates and pairwise longest shared records are also available. Shared-year bootstrap draws resample sections of one, two or three years from contiguous runs. Every station contributes to annual sampling support rather than providing a replicate ecosystem.
- Incidence Hill numbers use a within-programme common coverage target from independently documented events. Targets outside a year's interpolation range are flagged. Annual abundance Hill numbers use regional relative abundance. Each composition comparison matches station and calendar month and takes the smaller number of events in each shared cell. When every matched cell fixes the sample, all 999 draws are identical by design. Composition interval event counts describe endpoint uses. A survey can contribute to two adjacent intervals.
- Detrending fits a linear slope to actual observed calendar years. Stability uses the original temporal mean with the residual standard deviation. Circular shifts apply only within contiguous annual blocks. Paired SES bootstrap intervals condition on the respective shift distributions for the matched calendar. Observed synchrony lower than perfect synchrony and observed synchrony lower than the independent shifts are separate comparisons.
- Regional salinity and temperature use verified local observations from each group's sampled footprint. Environmental coverage is logged by station and season. The models use available measured station-period cells with the same hierarchical weights. A multi-station programme requires at least two measured stations to qualify an annual local-water exposure. Benthos has measurements at one station, which are logged but cannot represent all four sites. No Porto Rei series is substituted for other stations. Changes use the two matching endpoint years. Each paired residual contrast refits both group models within each bootstrap replicate.
- Crustacean detections remain available for 30 years. Missing or omitted entries in those ledgers are unknown. Larval and egg abundance remain unestimated due to ambiguous quantity scaling and variable tow volume. Egg incidence is supplementary. Birds, zooplankton, aquatic vegetation and the separate pink shrimp population series are outside these community analyses.

## Publication outputs

- [Annual sampling](results/annual-sampling.csv), [verified phytoplankton counts](results/phytoplankton-count-verification.csv), and [unestimated analyses](results/unestimated-analyses.csv)
- [H1 absolute stability](results/h1-stability.csv) and [H1 paired differences](results/h1-paired-differences.csv)
- [H2 mechanisms](results/h2-mechanisms.csv), [paired log ratios](results/h2-mechanism-differences.csv), [synchrony nulls](results/h2-synchrony-null.csv) and [paired SES](results/h2-paired-ses.csv)
- [H3 within-community concordance](results/h3-within-community.csv) and [quartile-classified intervals](results/h3-turnover-with-low-abundance-change.csv)
- [H4 cross-taxon correlations](results/h4-pairwise-concordance.csv), [multivariate anomalies](results/h4-multivariate-anomalies.csv), [environmental slopes](results/environmental-associations.csv) and [paired environmental adjustment](results/h4-environmental-adjustment.csv)

Methods follow the [PELD archive descriptor](https://doi.org/10.5194/essd-14-1015-2022), [incidence-based rarefaction in iNEXT](https://doi.org/10.1111/2041-210X.12613), and [Loreau–de Mazancourt synchrony](https://doi.org/10.1086/589746). The Sørensen partition is validated against `betapart`.
