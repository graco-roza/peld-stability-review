# Run from the project root: Rscript --vanilla stability-pilot/community-functional-quantitative.R
library(ggplot2)

pilot <- "stability-pilot"
source(file.path(pilot, "stability-trend-models.R"))
analysis <- list.dirs(".", recursive = FALSE)
analysis <- analysis[grepl("^An.* R$", basename(analysis))]
stopifnot(length(analysis) == 1L)
archive <- file.path(analysis, "archive", "estrutura_original_2026_11_16", "Ecologicals trajectories")
occurrence <- readRDS(file.path(archive, "Ecological_trajectories_feasibility_2026-11-13",
                                "01_data_audit", "PREPARED_DATA.rds"))$full
occurrence$vas <- NULL
occurrence$zooplancton <- occurrence$zooplancton[rownames(occurrence$zooplancton) <= "2013-12", ]
functional <- readRDS(file.path(analysis, "data", "processed", "acoplamento_pipeline_2026_11_16",
                                "03_base_funcional_atual", "dados_com_ruppia_recalculados.rds"))
groups <- c(fitoplancton = "Phytoplankton", zooplancton = "Zooplankton",
            ictioplancton = "Ichthyoplankton", macrofauna_bentonica = "Benthic macrofauna",
            peixes = "Fish", crustaceos = "Crustaceans", aves = "Birds")
date_labels <- function(x) sprintf("%04d-%02d", as.integer(x$Year), as.integer(x$Month))
month_pairs <- function(months) {
  index <- calendar_index(period_date(months))
  previous <- match(index - 12L, index)
  current <- which(!is.na(previous))
  cbind(first = previous[current], second = current)
}

# Total variation is Bray–Curtis on profiles with each block normalized to sum to 1.
profile_change <- function(x, pairs) {
  rowSums(abs(x[pairs[, "first"], , drop = FALSE] - x[pairs[, "second"], , drop = FALSE])) / 2
}

functional_profiles <- function(g) {
  incidence <- occurrence[[g]]
  detected <- rowSums(incidence)
  if (g == "ictioplancton") {
    d <- functional$originais[[g]]
    months <- date_labels(d)
    use <- tolower(d$Occurrence) == "present" & !is.na(d$Resource_acquisition) &
      nzchar(d$Resource_acquisition) & d$Spp %in% colnames(incidence) & months %in% rownames(incidence)
    obs <- unique(data.frame(month = months[use], species = d$Spp[use], function_type = d$Resource_acquisition[use]))
    valid <- incidence[cbind(match(obs$month, rownames(incidence)), match(obs$species, colnames(incidence)))] == 1L
    taxa <- as.matrix(table(factor(obs$month[valid], levels = rownames(incidence)), obs$species[valid])) > 0
    z <- obs[valid, ]
    multiplicity <- ave(rep(1, nrow(z)), z$month, z$species, FUN = length)
    weights <- xtabs(I(1 / multiplicity) ~ factor(month, levels = rownames(incidence)) + function_type, z)
    profiles <- weights / rowSums(weights)
  } else {
    trait <- functional$tracos[[g]]
    if (g == "fitoplancton") trait <- trait["modo_trofico"]
    if (is.character(trait[[1]])) {
      trait_codes <- outer(trait[[1]], sort(unique(trait[[1]])), "==") * 1
    } else {
      trait_codes <- as.matrix(trait)
      informative <- rowSums(trait_codes) > 0
      trait <- trait[informative, , drop = FALSE]
      trait_codes <- trait_codes[informative, , drop = FALSE]
    }
    mapped <- match(rownames(trait), colnames(incidence))
    present_column <- !is.na(mapped)
    taxa <- incidence[, mapped[present_column], drop = FALSE]
    weights <- trait_codes[present_column, , drop = FALSE]
    profiles <- (taxa %*% (weights / rowSums(weights))) / rowSums(taxa)
  }
  totals <- rowSums(taxa)
  coverage <- totals / detected
  pairs <- month_pairs(rownames(incidence))
  annual <- data.frame(calendar_data(rownames(incidence)[pairs[, "second"]]),
    coverage = pmin(coverage[pairs[, "first"]], coverage[pairs[, "second"]]),
    functional_change = profile_change(profiles, pairs),
    species_change = profile_change(taxa / totals, pairs))
  stopifnot(all(coverage >= 0 & coverage <= 1, na.rm = TRUE),
            all(annual$functional_change >= 0 & annual$functional_change <= 1 + 1e-10, na.rm = TRUE))
  list(annual = annual, coverage = coverage)
}

profiles <- setNames(lapply(names(groups), functional_profiles), names(groups))
thresholds <- c(0.60, 0.70, 0.80)
metrics <- do.call(rbind, lapply(names(profiles), function(g) {
  x <- profiles[[g]]
  do.call(rbind, lapply(thresholds, function(cutoff) {
    y <- x$annual[which(x$annual$coverage >= cutoff), ]
    data.frame(group = groups[[g]], cutoff, median_coverage = median(x$coverage, na.rm = TRUE),
               pairs = nrow(y), functional = if (nrow(y)) mean(y$functional_change) else NA_real_,
               species_same_taxa = if (nrow(y)) mean(y$species_change) else NA_real_)
  }))
}))
fit_profile <- function(x, cutoff) {
  keep <- which(x$annual$coverage >= cutoff)
  if (length(keep) < 20L || length(unique(format(x$annual$date[keep], "%Y"))) < 4L) return(NULL)
  fit_trend(x$annual[keep, ], "functional_change", lag = 24)
}
models <- lapply(profiles, fit_profile, cutoff = 0.70)
sensitivity <- do.call(rbind, lapply(names(profiles), function(g) {
  do.call(rbind, lapply(thresholds, function(cutoff) {
    model <- fit_profile(profiles[[g]], cutoff)
    if (!is.null(model)) cbind(group = groups[[g]], cutoff,
      model$trend[, c("n", "seasonal_slope", "seasonal_lower", "seasonal_upper")])
  }))
}))
trend <- do.call(rbind, lapply(names(models), function(g) {
  x <- models[[g]]
  if (!is.null(x)) cbind(group = groups[[g]], x$trend)
}))
trend$BH_q <- p.adjust(trend$seasonal_p, "BH")

# Only audited measurements are modeled as quantitative stability. The occurrence
# workbook has counts/densities, but no visit/volume/area/haul denominator.
quant_groups <- lapply(names(groups), function(g) {
  d <- functional$originais[[g]]
  field <- intersect(c("Abundance", "Contagem_individual"), names(d))
  if (!length(field)) return(data.frame(group = groups[[g]], field = "—", months = 0L))
  month <- date_labels(d)
  finite <- is.finite(d[[field]]) & month %in% rownames(occurrence[[g]])
  data.frame(group = groups[[g]], field = field, months = length(unique(month[finite])))
})
quant_audit <- do.call(rbind, quant_groups)

report <- capture.output({
  cat("Feeding composition and quantitative data audit\n\n")
  cat("Feeding-trait profiles apply equal weight per detected, annotated taxon. A taxon with multiple\n")
  cat("recorded ichthyoplankton feeding stages in a month contributes equal weight to its observed stages.\n")
  cat("Distances are total variation between relative profiles, or Bray–Curtis on normalized data.\n")
  cat("Each date in a pair must meet the specified annotated fraction of detected species.\n")
  cat("The species comparison uses exactly those same species and dates. Trait resolution differs\n")
  cat("among groups and pooling taxa into traits can itself reduce dissimilarity.\n\n")
  print(metrics, row.names = FALSE, digits = 4)
  cat("\nFunction-composition trends per year at the 70% coverage threshold\n")
  print(trend[, c("group", "n", "slope", "lower", "upper", "seasonal_slope",
                  "seasonal_lower", "seasonal_upper", "BH_q")], row.names = FALSE, digits = 4)
  cat("\nSensitivity to minimum trait coverage, season-adjusted slopes per year\n")
  print(sensitivity, row.names = FALSE, digits = 4)
  cat("\nMonths with underlying quantitative fields, restricted to each occurrence calendar\n")
  print(quant_audit, row.names = FALSE)
  cat("Quantitative candidate fields lack a consistent event/effort denominator in the harmonized table.\n")
  cat("These are coverage counts, with quantitative animal and plankton trends held for protocol auditing.\n")

})
writeLines(report, file.path(pilot, "community-functional-quantitative-results.txt"))
saveRDS(list(profiles = profiles, summary = metrics, trends = trend, trait_sensitivity = sensitivity, quantitative_audit = quant_audit),
        file.path(pilot, "community-functional-quantitative-results.rds"))

theme_time <- theme_classic(base_size = 12) +
  theme(strip.background = element_blank(), strip.text = element_text(hjust = 0),
        panel.spacing = grid::unit(1.05, "lines"))
observations <- do.call(rbind, lapply(names(profiles), function(g) {
  x <- profiles[[g]]$annual
  keep <- which(x$coverage >= 0.70)
  if (length(keep)) cbind(group = groups[[g]], x[keep, ])
}))
plotted_groups <- factor(observations$group, levels = unname(groups))
observations$group <- plotted_groups
prediction <- do.call(rbind, lapply(names(models), function(g) {
  if (!is.null(models[[g]])) cbind(group = groups[[g]], models[[g]]$prediction)
}))
prediction$group <- factor(prediction$group, levels = levels(plotted_groups))
fig <- ggplot(observations, aes(date, functional_change)) +
  geom_ribbon(data = prediction, aes(x = date, ymin = lwr, ymax = upr), inherit.aes = FALSE, fill = "grey84") +
  geom_point(size = 1.15, alpha = 0.6) +
  geom_line(data = prediction, aes(date, fit), inherit.aes = FALSE, linewidth = 0.55) +
  facet_wrap(vars(group), ncol = 3) +
  scale_x_date(date_breaks = "10 years", date_labels = "%Y") +
  coord_cartesian(ylim = c(0, 1)) + theme_time +
  labs(title = "Year-to-year changes in feeding-trait composition",
       x = "Year", y = "Feeding-profile dissimilarity")
ggsave(file.path(pilot, "community-functional-regression.png"), fig, width = 8.5, height = 6, dpi = 220,
       device = ragg::agg_png)
writeLines(report)
