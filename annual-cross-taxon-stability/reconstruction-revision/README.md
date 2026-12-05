# Revised biological reconstruction and sampling audit

This revision applies the project researcher's clarification that identification was generally performed by the same specialist within each programme, with zooplankton as the exception. The primary study now includes phytoplankton, ichthyoplankton, benthic macrofauna, fish, crustaceans and birds. Zooplankton and aquatic vegetation are outside the revised primary scope. The previous [strict annual analysis](../REPORT.md) remains available.

This is the reconstruction and coverage checkpoint. Ecological stability, concordance, fitted environmental associations and diversity estimates were not rerun.

## Recovered observations

An operational taxon is a recorded identification bin. It can be a species, a named higher-rank group or a recognised microscopy category. “Annual profiles” below counts years with at least one usable archive event. The station and seasonal coverage varies among years and is recorded explicitly.

| Programme | Operational taxa detected | Biological events recovered | Stations | Annual profiles | Events / years with comparable quantities |
|---|---:|---:|---:|---:|---:|
| Phytoplankton, 1993–2018 | 133 | 923 | 3 | 26 | 920 / 26 |
| Ichthyoplankton larvae, 2000–2016 | 53 | 852 | 7 | 17 | 0 / 0 |
| Ichthyoplankton eggs, 2000–2016 | 16 | 852 | 7 | 17 | 0 / 0 |
| Benthic macrofauna, 1998–2018 | 14 | 160 | 4 | 21 | 144 / 19 |
| Fish, 1996–2022 | 128 | 2,061 | 8 | 27 | 2,061 / 27 |
| Pink shrimp population, 1996–2018 | 1 | 1,907 | 8 | 23 | 1,907 / 23 |
| Multispecies crustaceans, 1996–2025 | 19 | Unverified | Unverified | 30 detection years | 0 / 0 |
| Birds, 2007–2010 | 134 | Unverified | Unverified | 4 detection years | 0 / 0 |
| Birds, 2018–2026 | 124 | Unverified | Unverified | 7 detection years | 0 / 0 |

Larvae and eggs share **852 documented biological tows with 55 distinct taxon labels**. Of these, 775 have larval records and 353 have egg records. The published laboratory protocol sorts both stages from each tow, so a valid record for either stage confirms that the tow was processed. This recovers 77 larval and 499 egg-stage non-detections without doubling the number of tows. A header with neither biological stage remains unresolved. The crustacean and bird spreadsheets contribute dated positive records in 322, 34 and 44 months respectively. The number of underlying independent visits and stations remains unknown. The bird sheet includes 700 entries labelled 2024 without a usable month, so the late dated series has seven years. The worksheets' annual detection lists are separate from archive-based annual communities. Pink shrimp provides a single-population series. [Programme audit](results/recovery-by-programme.csv) · [Regional evidence calendar](results/regional-detection-calendar.csv) · [Bird date audit](results/birds-regional-input-diagnostics.csv)

## Taxonomic reconstruction

- Use original identification bins as the primary resolution. Clean typographical whitespace and apply a reviewed nomenclatural crosswalk when the match is unique. Preserve original names, ranks, record keys and field labels locally.
- Retain distinct specimen sorting bins at higher ranks. For phytoplankton, the recorded morphology or size annotation differentiates broad microscopy bins where the same scientific name labels multiple source categories. Labels at a higher rank represent the observations assigned to that bin. A species recorded separately remains its own bin. Operational richness therefore measures recorded taxonomic units, and a non-detected operational bin cannot establish biological absence of every descendant.
- A repeated label contributes one incidence per event. For abundance, separately linked source quantities are added within that label. Phytoplankton has 17 event–bin combinations with repeated positive labels. Their quantities retain the archive's counted bins and are explicitly flagged for a later sensitivity to ambiguity. Report uncertainty in units or counted material separately from resolution.
- Report taxonomic resolution by year and run the genus sensitivity with the same events and effort. Named species are aggregated to genus, original genus-level observations join their identified genus, and unresolved family or higher bins remain separate. The alternative totals are 107 phytoplankton, 44 larval, 16 egg, 13 benthic and 91 fish units. Both abundance totals and event identities agree between the two taxonomic representations.
- Identification rank changed most strongly in ichthyoplankton. The mean event-level share of species identifications moved from 53% to 25% in larvae and from 69% to 15% for eggs between 2000 and 2016. Descriptive changes were about −10 and −19 percentage points per decade respectively. The corresponding fish and phytoplankton changes were about −3 and −2 points per decade. These are diagnostics of the recorded mix, which can reflect identification, life stage or community composition. They impose no event eligibility threshold. [Annual rank diagnostic](results/identification-resolution-check.csv) · [Repeated numerical bins](results/repeated-bin-diagnostic.csv)

## Sampling and effort rules

Retain every verified comparable event with usable biological records, including events with mixed taxonomic ranks and years with incomplete months or stations. The archive event IDs without usable biological records stay in the local archive inventory and contribute no zero communities. Keep unresolved dates and contradictory records in the source validation log. A date, positive record or explicit absence is kept at its original level of observation. No missing visit, unverified stage observation, regional record or calendar year is filled with zero.

Within each programme and protocol, calculate event-level quantities in a consistent effort unit. Average events within station and calendar month, months within sampled periods, periods within stations, and sampled stations within years. Benthos uses March and August, with equal weight when both were sampled. This rule allows the realised footprint to vary while exposing each year's actual support. The strict published station and seasonal design is a sensitivity. Under revised taxonomy, it retains 25 phytoplankton incidence and abundance years, 18 fish years, and 19 benthic incidence and 17 benthic quantity years. For larval incidence it yields zero regional years. [Annual support](results/annual-sampling-support.csv) · [Strict sensitivity](results/strict-panel-sensitivity.csv)

- **Phytoplankton.** Retain bucket-microscopy cells/L. Three events missing a positive measurement contribute incidence, leaving 920 quantitative events. No qualitative tow is combined with this panel.
- **Ichthyoplankton.** Use archive surface-net records and separate stages. Filtered volume varies despite a fixed nominal tow duration, and the archive quantity scale remains ambiguous. Retain all usable stage incidence. Hold quantitative summaries until the exported scale can be confirmed.
- **Benthos.** The same documented PVC corer and constant archive effort occur throughout. Use recorded counts for otherwise comparable years. Fractional counts occur specifically in 2015 and 2016 despite unchanged metadata, consistent with a possible change in pooling or scale. Retain all 16 events from those years for incidence and hold their quantities aside. An unknown multiplier shared by the remaining observations would cancel in CV and population synchrony. No density conversion is applied.
- **Fish and pink shrimp.** Retain the five-haul archived catch as individuals per haul. All eight stations contribute when sampled, including Marambaia before discontinuation. Explicit shrimp non-detections yield zero catches for the documented survey.
- **Birds and multispecies crustaceans.** Preserve reported regional detections and original explicit non-detections. Comparable visit-level effort, station identity and exhaustive recording remain unverified. Regional detection lists provide no basis for inferring zeros from omitted records or running visit-based rarefaction. Keep the two bird periods separate. [Programme methods](https://doi.org/10.5194/essd-14-1015-2022) · [Effort signatures](results/effort-signatures.csv) · [Benthic scale audit](results/benthic-quantity-scale-audit.csv) · [Exclusion decisions](results/reconstruction-decisions.csv)

## Reproduction and analytical inputs

From the repository root, run the audit with the same local project and [versioned public archives](../../research-development/tables/public-archive-provenance.csv).

```sh
Rscript --vanilla annual-cross-taxon-stability/reconstruction-revision/run_audit.R /path/to/PELD-project /path/to/public-archives
```

The audit writes only aggregate CSVs to `results/`. Git-ignored `_local/` contains verified events and occurrence rows, original-rank and genus-sensitivity taxon-by-year profiles, regional workbook evidence, and matched composition inputs. It prepares one effort-matched draw for each supported consecutive-year comparison, with the same stations, calendar months and number of independent events per stratum at both endpoints. Quantitative matrices use effort-standardised quantities. Multiple random draws can be generated with `balanced_profiles()` (999 by default, seed 2026). Restricting a particular compositional comparison to its shared strata does not remove any annual community from the reconstruction. [Matched composition audit](results/matched-composition-support.csv)

For later diversity estimation, `coverage_diversity()` implements interpolation-only incidence Hill estimates for q = 0, 1 and 2 at the minimum eligible observed coverage, which it reports alongside attainment failures. `balanced_profiles()` implements separate stratified sample-based resampling with calendar- and station-matched effort. These functions are supplied without estimating ecological outcomes in this audit.
