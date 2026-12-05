# Cross-taxon multidimensional ecological stability

**Question.** Is ecological stability concordant across biological communities inhabiting the same ecosystem, and to what extent does this concordance arise from shared environmental forcing?

The [scientific report](REPORT.md) presents effect sizes, uncertainty, sample support and sensitivity analyses. This directory is separate from the [previous stability pilot](../stability-pilot/) and [ecological feasibility audit](../research-development/).

## Reproduce the analysis

From the repository root, run the workflow with the original project and a directory containing the seven versioned public archives. The archive names expected by R are `phyto.zip`, `zoo.zip`, `ichthyo.zip`, `benthos.zip`, `fish.zip`, `shrimp.zip`, and `daily_water.zip`. Publisher URLs and file hashes are recorded in the [feasibility archive manifest](../research-development/tables/public-archive-provenance.csv). Use the same archive versions for exact reproduction.

```sh
Rscript --vanilla cross-taxon-stability/run_all.R /path/to/PELD-project /path/to/public-archives
```

The master uses seed **2026** and runs scripts `01` to `10` in order. R is the primary workflow. Dependencies include R packages `data.table`, `betapart`, `ggplot2`, `patchwork`, `ragg` , `scales` and `readxl`, Cairo PDF graphics and the `unzip` command. The run writes [software versions](software-versions.txt), CSV results and vector PDF and 300 dpi PNG figures. Sampling-event data, species matrices, paired response values, annual-block null draws and model objects are saved locally under `_local/`, which Git ignores. The published functional null CSV contains only aggregate mean dissimilarity per replicate.

### Script order

| Script | Responsibility |
|---|---|
| `01_prepare_biological_data.R` | Read archive tables without flattening stations or dates, link organism quantities, apply taxonomic crosswalk and log exclusion counts. |
| `02_prepare_environmental_data.R` | Recover archive station measurements, join basin precipitation, screen daily point exposures and accept an optional validated basin discharge series. |
| `03_calculate_stability_metrics.R` | Save occurrence, absolute and relative abundance matrices, then calculate CV and calendar-matched instability. |
| `04_functional_null_models.R` | Build trait profiles, screen both dates, run 999 whole-series permutations and summarize SES. |
| `05_match_cross_taxon_series.R` | Enforce the station crosswalk, match both contributing periods and construct fixed-roster regional series. |
| `06_estimate_concordance.R` | Estimate Spearman effects, paired year-block intervals, temporal block nulls and matched-dimension differences. |
| `07_environmental_adjustment.R` | Fit fixed environmental models, bootstrap the residual-concordance differences and repeat in held-out year blocks. |
| `08_sensitivity_analyses.R` | Compile magnitude, thresholds, temporal resolution, taxonomic resolution, station, trait coverage, block length and separate population/era results. |
| `09_main_figures.R` and `10_supplementary_figures.R` | Render figures from the verified results. |

An optional `PELD_VALIDATED_DISCHARGE` environment variable accepts a daily CSV with ISO `date`, nonnegative `discharge_m3s`, `validated` equal to TRUE and a single declared `series_id` for the relevant basin or outlet. It must come with a defensible gauging or discharge reconstruction protocol. The published run had no validated discharge series. It reports a separately identified precipitation-proxy analysis using monthly archive precipitation and station water measurements at both endpoints. No sampling location was verified for substitution of the daily Porto Rei records under both archive coordinate encodings.

## Reading the results

- [Protocol audit](results/record-and-protocol-audit.csv) lists verified station-event support. [Analysis decisions](results/analysis-gates.csv) distinguish estimated and blocked dimensions. [Exclusions](results/exclusions.csv) records counts by group, year, scope and reason. A record can appear in separate scopes, so reason counts should not be added as unique records.
- [Station compatibility](results/station-compatibility.csv) and [temporal overlap](results/temporal-overlap.csv) distinguish compatible recorded periods from calendar-only observations. `n_rows` counts station-month comparisons and `distinct_months` is the temporal support used for inference. Years refer to the later observation in each comparison.
- [Station CV](results/station-cv.csv) and [magnitude](results/stability-magnitude.csv) use raw or season-adjusted CV and annual mean dissimilarity as identified by the metric column. The magnitude estimate gives eligible stations equal weight. Intervals are year-block percentile intervals. March and August benthos summaries are identified separately.
- [Cross-taxon Spearman estimates](results/cross-taxon-concordance.csv) provide raw, season-adjusted and detrended estimates, 95% bootstrap intervals, temporal dependence at the comparison lag, permutation support and BH-adjusted null-model p values. `unsupported` means a minimum estimability rule failed, not zero correlation. Model eligibility is at least 30 distinct months from at least five distinct years. `exploratory` estimates below that rule are displayed only with at least six observations and three years; they receive no permutation p value.
- [Within-community cross-dimensional estimates](results/cross-dimensional-within-group.csv) explicitly flag relationships involving nestedness. [Paired dimension differences](results/cross-dimensional-delta.csv) compare like-for-like matched dates and use the exact annotated assemblage for feeding versus taxonomic dissimilarity. Species replacement and nestedness are parts of Sørensen; they are not independent.
- [Trait diagnostics](results/trait-coverage.csv) distinguish scientific coverage from the number of unique trait profiles. [Functional summaries](results/functional-summary.csv) and [aggregate null distributions](results/functional-null-distributions.csv) report unconstrained and lineage-constrained permutations. SES is undefined when the null variance is zero; a zero observed feeding distance can still be meaningful when every reviewed species has the same assigned feeding category.
- [Environmental associations](results/environmental-coefficients.csv), [paired adjustment](results/environmental-concordance.csv) and [blocked held-out validation](results/environmental-heldout.csv) state the hydrological input, response link and support. Figure 3 displays taxonomic predictor associations and selected prespecified paired dimensions. Full coefficients for all eligible responses are in the CSV. Season-only fits retain the same station effects as full models. Held-out intervals condition on predictions from three-year folds, with a one-year guard on both sides to avoid sharing annual comparison endpoints.
- [Concordance sensitivities](results/concordance-sensitivity.csv) provide 1- and 3-year blocks, genus-level and consecutive-month comparisons, paired raw/relative Bray–Curtis, alternative zero scales, fixed/unbalanced stations, single-site checks and 20/40-observation support flags. [Functional sensitivities](results/functional-concordance-sensitivity.csv), [daily exposure support](results/environment-window-sensitivity.csv), [separate bird eras](results/bird-period-support.csv) and [pink shrimp](results/pink-shrimp-population.csv) retain their separate scopes.

## Figures

1. [Multidimensional stability magnitude (PDF)](figures/figure-1-stability-magnitude.pdf)
2. [Cross-taxon instability concordance (PDF)](figures/figure-2-cross-taxon-concordance.pdf)
3. [Environmental dependence of concordance (PDF)](figures/figure-3-environmental-adjustment.pdf)

The source monitoring methods are documented by the [PELD data descriptor](https://doi.org/10.5194/essd-14-1015-2022). The implemented binary dissimilarity partition is checked against `betapart::beta.pair` on a fixture. The rules preserve survey dates and protocols, keep verified empty comparisons separate, and never turn missing surveys into zeros.
