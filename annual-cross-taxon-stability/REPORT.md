# Annual ecological stability across Patos Lagoon monitoring programmes

The fixed-roster design supports a regional population–community decomposition for fish and a small set of annual cross-taxon correlations. Phytoplankton and fish abundance, and benthos and fish diversity, have positive point estimates for directional synchrony with wide uncertainty. The cross-taxon environmental adjustment lacked ten complete shared years. All intervals below are 95% two-year temporal block-bootstrap intervals unless identified as sampling or null intervals.

## 1. How much annual sampling coverage is retained?

The primary regional panel requires at least nine months per station, at least two in each austral season, and every fixed station. Benthos instead requires both March and August at all four stations. The annual profiles are reconstructed directly from the original species or total-count observations.

| Programme and response | Eligible years / calendar span in archive | Eligible events | Fixed stations | Primary sample coverage target |
|---|---:|---:|---:|---:|
| Phytoplankton total cell density | 25 / 26 | 894 | 3 | — |
| Phytoplankton species incidence and abundance | 0 / 26 | 0 | 3 | — |
| Zooplankton, estuarine | 3 / 5 | 72 | 2 | 0.871 |
| Zooplankton, coastal | 3 / 5 | 35 | 1 | 0.872 |
| Ichthyoplankton larvae, species incidence | 0 / 17 | 0 | 5 regional, 7 documented | — |
| Benthos, incidence | 19 / 21 | 152 | 4 | 0.938 |
| Fish, species incidence and CPUE | 14 / 27 | 1,159 | 7 | 0.969 |
| Pink shrimp, separate population CPUE | 16 / 23 | 1,323 | 7 | — |

Phytoplankton cell concentration could be reconstructed from measured taxonomic bins. Incomplete species-level detection reduced eligibility to zero regional years. Chlorophyll a retained 24 years as a separate biomass proxy. The benthic archive supports incidence. The sampled-area and pooling denominator remains unresolved for density, and the archived egg and larval abundance field does not distinguish counts from published scaled density. Unverified completed surveys precluded annual multispecies crustacean metrics and both bird periods. The coastal and estuarine zooplankton panels each contain three eligible years, so their annual compositions are descriptive. The late zooplankton block has a different taxonomic scope.

Six-month, ten-month and twelve-month rules retained 16, 14 and 7 fish years. They retained 25, 25 and 20 phytoplankton total-density years. Even the six-month rule retained zero regional phytoplankton or larval species years. The benthic March-only and August-only analyses each retained 20 years. Benthic coverage-standardised diversity retained 18 of 19 primary years because 1999 was already above the common target at one event, the minimum supported interpolation effort. Balanced sampling used 784 of 1,159 fish events per draw and one corer event per station and seasonal stratum in benthos. Temporal inference uses the years themselves. [Eligibility](results/annual-retention.csv) · [Balanced-event diagnostics](results/stratified-resampling-diagnostics.csv) · [Figure 1](figures/figure-1-annual-coverage-and-dynamics.pdf)

## 2. Does standardisation change the stability ranking?

Across 14 matched years, 501 phytoplankton events at three stations and 1,159 fish events at seven stations, the aggregate CV was 1.49 [0.30, 1.80] for phytoplankton cell density and 0.41 [0.25, 0.48] for fish CPUE. Their paired CV difference was 1.08 [−0.01, 1.47]. Before weighting stations and seasons within those same years, the CVs were 1.49 and 0.42, and the difference was 1.08 [−0.01, 1.47]. The ordering of these two point estimates is insensitive to the weighting. Their monitoring footprints and abundance measures differ, and the interval leaves the difference uncertain. A broader matched-period ranking cannot be estimated. [Matched CVs](results/matched-aggregate-cv-before-and-after.csv)

## 3. What accounts for stability within communities?

Regional fish community stability was **2.43 [2.09, 3.98]**, population stability **1.43 [1.39, 2.01]**, and population synchrony **0.345 [0.225, 0.468]**, using 107 species, 14 years (2000–2016), 1,159 events and seven stations. The realised synchrony increased community stability by a factor of 1.70 relative to population stability at perfect synchrony. Nevertheless, positive pairwise covariances contributed 58% [36%, 66%] of aggregate variance. The independently shifted populations had mean synchrony 0.149 versus observed 0.264 on the complete 2003–2012 fish block (SES 1.73, 999 shifts, null interval [0.035, 0.280]). These refer to different comparisons and provide no basis for inferring competition.

Detrending the supported continuous runs gave fish community stability 2.62 [2.09, 4.59] and synchrony 0.414 [0.198, 0.611] over 13 years. Balanced sampling alone gave median fish stability 2.36 [2.07, 2.72] and synchrony 0.332 [0.269, 0.395], conditional on the 14 annual years. With the seven-station roster and 75% eligibility, station-effect standardisation gave stability 2.38 [1.99, 3.72] and synchrony 0.330 [0.211, 0.470] across 16 years and 1,296 events. Predictions for the expanded eight-station roster extrapolated substantially beyond observed station-year abundance. Their extreme synchrony estimate illustrates sensitivity to the monitoring footprint and model extrapolation. No second community shares ten eligible species-abundance years, so relative mechanisms across communities remain unestimated. [Decomposition](results/population-community-decomposition.csv) · [Nulls](results/synchrony-null-summary.csv) · [Station sensitivity](results/station-standardisation-sensitivity.csv) · [Figure 2](figures/figure-2-population-and-community-stability.pdf)

Pink shrimp population stability was 0.78 [0.63, 1.43], from 16 years, seven stations and 1,323 events. The series represents a single harvested population. [Pink shrimp](results/pink-shrimp-population-stability.csv)

## 4. Are annual fluctuations concordant?

Phytoplankton–fish directional abundance synchrony was Pearson **r = 0.34 [−0.13, 0.77]**, using 14 matched years, 501 phytoplankton events (three stations) and 1,159 fish events (seven stations). The Spearman estimate was 0.07 [−0.11, 0.60]. The six-month sensitivity retained 15 matched years and gave Pearson 0.34 [−0.22, 0.77]. One- and three-year block intervals also included zero.

Benthos–fish coverage-standardised richness synchrony was Spearman **ρ = 0.29 [−0.49, 0.79]**, using 12 years, 96 corer events (four stations) and 992 fish events (seven stations). The three-year block interval for richness barely excluded zero, while the primary two-year and one-year intervals spanned zero. Associations in the primary panels therefore remain uncertain. Neither matched record permits a circular-shift p-value across its gaps. [Concordance](results/annual-cross-taxon-concordance.csv) · [Sensitivity](results/concordance-sensitivity.csv) · [Figure 3](figures/figure-3-cross-taxon-concordance.pdf)

## 5. Does concordance differ among dimensions?

For benthos and fish, q = 1 and q = 2 incidence diversity gave ρ = 0.55 [−0.29, 0.80] and 0.57 [−0.32, 0.83] on the same 12 years as richness. Species turnover had at most eight matched consecutive-year intervals across any pair and did not reach the estimation threshold. In the 11 years supporting both phytoplankton–fish directional abundance and absolute-change estimates, the paired difference was 0.30 [−0.45, 1.03]. The correlations were 0.41 [−0.02, 0.76] for directional abundance and 0.11 [−0.85, 0.77] for absolute change. Sampling events and distinct station counts for each metric appear in the associated tables. The annual data leave a difference between the two metrics unresolved. [Paired directional and instability estimates](results/paired-directional-and-instability.csv) · [Compositional support](results/annual-cross-taxon-concordance.csv)

## 6. Does annual aggregation reveal a pattern obscured at monthly resolution?

Using the same 11 later years, phytoplankton–fish absolute abundance change had annual ρ = 0.11 [−0.85, 0.77]. The previous regional same-calendar-month analysis gave season-adjusted ρ = −0.06 [−0.30, 0.15] over 109 monthly comparisons in those years. The paired annual-minus-monthly difference was 0.17 [−0.77, 0.88]. Both comparisons represent regional monitoring footprints, and their eligible events and coverage differ. This contrast leaves temporal-scale dependence unresolved. The local station-matched analysis has no comparable supported pair at both resolutions. [Annual and monthly comparison](results/annual-versus-monthly-concordance.csv) · [Local station overlap](results/annual-compatible-station-overlap.csv)

## 7. Does measured environmental forcing explain synchrony?

Annual phytoplankton density had a negative standardised association with local salinity, slope −0.35 [−0.67, −0.15] across 25 years, 894 events and three stations. The fish CPUE salinity slope was 0.13 [−0.22, 0.58] across 14 years, 1,159 events and seven stations. Both are separate single-predictor fits. Discharge was unavailable, and verified basin precipitation was a separate hydrological proxy. Restricting phytoplankton and fish to jointly complete salinity, temperature and precipitation left nine years, 323 phytoplankton events and 744 fish events. The diversity comparison had no comparable benthic local-water series. Cross-taxon environmental and held-out adjustment remain unestimated and the environmental figure is supplementary. [Annual exposures](results/annual-environmental-coverage.csv) · [Associations](results/environmental-associations.csv) · [Pair support](results/environmental-adjustment.csv) · [Supplementary Figure 4](figures/supplement-figure-4-environmental-dependence.pdf)

## Manuscript assessment

This analysis supports a Patos Lagoon case study of how verified annual sampling support constrains cross-taxon comparisons, with a quantitative fish decomposition and two limited-support cross-taxon comparisons. The proposed Ecology Letters mechanism claim requires a second compatible regional species-abundance panel with at least ten shared eligible years. A claim about shared environmental forcing also requires a sufficiently long joint exposure panel, including verified hydrology. The present results quantify uncertainty in cross-taxon synchrony and describe a measurable role for population synchrony in a single fish community.
