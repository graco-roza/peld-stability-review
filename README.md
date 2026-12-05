# Patos Lagoon stability pilot

This private review package contains code, figures and aggregate results for the PELD Patos Lagoon stability pilot. It covers phytoplankton, zooplankton, ichthyoplankton, benthic macrofauna, fish, crustaceans and birds. The original monitoring data remain in the project workspace.

## Community analyses

- [Richness and compositional stability results](stability-pilot/community-stability-results.txt)
- [Richness trends](stability-pilot/community-richness-regression.png), [annual species dissimilarity](stability-pilot/community-turnover-regression.png), and [annual variation in richness](stability-pilot/community-richness-change-regression.png)
- [Feeding-trait results and quantitative coverage audit](stability-pilot/community-functional-quantitative-results.txt) and [feeding-trait turnover regressions](stability-pilot/community-functional-regression.png)

## Potential food webs

- [Sampling coverage](stability-pilot/food-web-coverage-results.txt), [feeding-link evidence](stability-pilot/food-web-evidence.R), and [temporal link availability](stability-pilot/temporal-food-web-results.txt)
- [Regression results](stability-pilot/food-web-trends-results.txt) and figures for the [long fixed panel](stability-pilot/food-web-long-regression.png), [benthic subweb](stability-pilot/food-web-benthos-regression.png), [matched zooplankton comparison](stability-pilot/food-web-matched-regression.png), and [blue crab prey traits](stability-pilot/food-web-traits-regression.png)

The long fixed panel uses 193 surveys. The matched short comparison uses 52 surveys. Eligible links come from the cited literature and are available in a month when both endpoints were recorded. Analyses requiring consistent zooplankton coverage use the early local record, April 2009 to December 2013.

## Reproduce the results

Use the original project checkout with the same input directory structure. Copy the contents of this repository’s `stability-pilot` directory into the corresponding directory in the project. From the project root, run these commands. The R figures use `ggplot2` and `ragg`. The final command also uses `jsonlite` in R and `matplotlib` and `numpy` in Python.

```sh
Rscript --vanilla stability-pilot/food-web-coverage.R > stability-pilot/food-web-coverage-results.txt
Rscript --vanilla stability-pilot/temporal-food-web.R
Rscript --vanilla stability-pilot/food-web-trends.R
Rscript --vanilla stability-pilot/community-stability.R
Rscript --vanilla stability-pilot/community-functional-quantitative.R
python3 stability-pilot/plot-temporal-food-web.py
```
