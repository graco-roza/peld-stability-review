# Run from the project root: Rscript --vanilla stability-pilot/food-web-trends.R
library(ggplot2)

pilot <- if (length(commandArgs(trailingOnly = TRUE))) commandArgs(trailingOnly = TRUE)[1] else "stability-pilot"
input <- readRDS(file.path(pilot, "temporal-food-web-results.rds"))

labels <- c(links = "Potential links (L)", nodes = "Linked taxa (S)", density = "Linkage density (L/S)",
            turnover = "Annual link turnover", fdis = "Functional dispersion", shift = "Annual shift in mean traits")
source(file.path(pilot, "stability-trend-models.R"))

network_series <- function(network, edge_index = seq_len(nrow(network$edges)), complete_only = FALSE) {
  edges <- network$edges[edge_index, , drop = FALSE]
  states <- network$states[, edge_index, drop = FALSE]
  if (complete_only) states <- states[rowSums(is.na(states)) == 0L, , drop = FALSE]
  stopifnot(!anyNA(states), ncol(states) > 0L)
  nodes <- unique(c(edges$from, edges$to))
  source <- outer(edges$from, nodes, "==")
  target <- outer(edges$to, nodes, "==")
  S <- rowSums(states %*% (source | target) > 0)
  L <- rowSums(states)
  month <- rownames(states)
  index <- calendar_index(period_date(month))
  previous <- match(index - 12L, index)
  before <- states[previous, , drop = FALSE]
  total <- rowSums(states + before)

  series <- data.frame(calendar_data(month),
    links = L, nodes = S, density = ifelse(S > 0, L / S, NA_real_),
    turnover = ifelse(total > 0, rowSums(abs(states - before)) / total, NA_real_)
  )
  attr(series, "catalogue_size") <- ncol(states)
  series
}

long <- input$results$long_four$documented
short_base <- input$results$short_matched_four$documented
short_zoo <- input$results$short_matched_five$documented
partial <- input$results$long_partial
benthic_edges <- function(network) {
  which(network$edges$resource_group == "macrofauna_bentonica" &
    network$edges$consumer_group %in% c("peixes", "crustaceos"))
}
benthic_series <- function(network) {
  network_series(network, benthic_edges(network), complete_only = TRUE)
}
crab <- partial$documented$benthic_traits[["crustaceos::Callinectes sapidus"]]
crab_monthly <- data.frame(calendar_data(crab$monthly$month), fdis = crab$monthly$fdis)
crab_shift <- data.frame(calendar_data(crab$annual$second), shift = crab$annual$centroid_shift)
series <- list(long = network_series(long),
               short_without = network_series(short_base),
               short_with = network_series(short_zoo),
               benthos = benthic_series(partial$documented),
               benthos_estuary = benthic_series(partial$estuary_diet_only),
               crab = merge(crab_monthly, crab_shift, all = TRUE))
stopifnot(nrow(series$long) == 193L, nrow(series$short_without) == 52L,
          identical(series$short_without$date, series$short_with$date),
          nrow(series$benthos) == 31L, identical(series$benthos$date, series$benthos_estuary$date),
          sum(is.finite(series$long$turnover)) <= 178L,
          sum(is.finite(series$benthos$turnover)) == 27L)


models <- lapply(series, function(s) {
  metrics <- intersect(names(labels), names(s))
  setNames(lapply(metrics, function(metric) fit_trend(s, metric)), metrics)
})
table <- do.call(rbind, lapply(names(models), function(panel) {
  do.call(rbind, lapply(names(models[[panel]]), function(metric) {
    cbind(panel, metric, models[[panel]][[metric]]$trend)
  }))
}))
paired <- cbind(series$short_with[1:3],
                series$short_with[names(labels)[1:4]] - series$short_without[names(labels)[1:4]])
paired_summary <- do.call(rbind, lapply(names(labels)[1:4], function(metric) {
  usable <- is.finite(paired[[metric]])
  data.frame(metric, n = sum(usable), changed = sum(abs(paired[[metric]][usable]) > 1e-12),
    difference_slope = unname(coef(lm(reformulate("year", response = metric), paired))["year"]))
}))
leave_one_year <- lapply(series[c("benthos", "crab")], function(s) {
  months <- unique(format(s$date, "%Y"))
  metrics <- intersect(c("links", "turnover", "fdis", "shift"), names(s))
  do.call(rbind, lapply(metrics, function(metric) {
    slopes <- vapply(months, function(omit) {
      use <- format(s$date, "%Y") != omit
      model <- lm(reformulate(c("year", "season"), response = metric), s[use, ])
      unname(coef(model)["year"])
    }, numeric(1))
    data.frame(metric, minimum_slope = min(slopes), maximum_slope = max(slopes))
  }))
})
benthic_states <- partial$documented$states[
  format(series$benthos$date, "%Y-%m"), benthic_edges(partial$documented), drop = FALSE
]
benthic_contribution <- sort(apply(benthic_states, 2L, function(available) {
  unname(coef(lm(available ~ year + season, data = series$benthos))["year"])
}))
benthic_total <- table$seasonal_slope[table$panel == "benthos" & table$metric == "links"]
stopifnot(abs(sum(benthic_contribution) - benthic_total) < 1e-10)
saveRDS(list(series = series, trends = table, paired_sensitivity = paired_summary,
             leave_one_year = leave_one_year, benthic_contribution = benthic_contribution),
        file.path(pilot, "food-web-trends-results.rds"))

report <- capture.output({
  cat("Linear time trends in Patos Lagoon potential food webs\n\n")
  cat("L is the number of available literature-supported links. S counts detected taxa with at least one\n")
  cat("available link. L/S is undefined for empty networks. Sørensen compares the same month of\n")
  cat("successive years and is dated to the second year. Links use regional monthly co-detections.\n")
  cat("Raw slope and pointwise 95% confidence band use simple OLS. The sensitivity fits calendar-month\n")
  cat("fixed effects and HAC standard errors with Bartlett windows of 12 calendar months for structure\n")
  cat("and 24 calendar months for overlapping annual comparisons. Sparse panels are exploratory.\n")
  cat("The short time window is matched exactly. The benthic subweb uses only months when benthos,\n")
  cat("fish and crustaceans were all surveyed. Its sensitivity excludes estuary-plus-coast diet evidence.\n")
  cat("The four raw metrics share the same link states and some are mathematically dependent.\n")
  cat("P values are unadjusted and descriptive across this collection of models.\n")
  cat("The inventory supports link counts and linkage density for the subwebs. Whole-web connectance,\n")
  cat("interaction strength and observed interaction rewiring were unestimated.\n\n")
  cat("Number of eligible catalogue links (fixed within each network time series)\n")
  print(vapply(series[1:5], attr, integer(1), which = "catalogue_size"))
  cat("\nOLS, per calendar year\n")
  print(table[, c("panel", "metric", "n", "range_low", "range_high", "slope", "lower", "upper", "p", "r2")],
        row.names = FALSE, digits = 4)
  cat("\nCalendar-month effects and calendar HAC, per calendar year\n")
  print(table[, c("panel", "metric", "n", "seasonal_slope", "seasonal_lower", "seasonal_upper", "seasonal_p")],
        row.names = FALSE, digits = 4)
  cat("\nMatched short-period sensitivity. Trends in paired differences (with minus without zooplankton)\n")
  print(paired_summary, row.names = FALSE, digits = 4)
  cat("\nSeason-adjusted sensitivity to leaving out a calendar year of observations\n")
  print(do.call(rbind, leave_one_year), digits = 4)
  cat("\nContributions to the season-adjusted benthic link-count slope, per year\n")
  cat("The coefficients sum to the fitted slope for the total.\n")
  for (link in names(benthic_contribution)) {
    cat(sprintf("% .4f %s\n", benthic_contribution[link], link))
  }
})
writeLines(report, file.path(pilot, "food-web-trends-results.txt"))

format_plot <- function(plot, date_breaks = "4 years") {
  plot + scale_x_date(date_breaks = date_breaks, date_labels = "%Y") +
    theme_classic(base_size = 12) +
    theme(panel.grid = element_blank(), strip.background = element_blank(),
          strip.text = element_text(hjust = 0, face = "plain", size = 11),
          axis.title = element_text(size = 11), panel.spacing = grid::unit(1.05, "lines"),
          plot.title = element_text(size = 13, face = "plain", margin = margin(b = 8)),
          legend.position = "bottom")
}

plot_data <- function(panel, item) {
  out <- do.call(rbind, lapply(names(panel), function(metric) {
    data.frame(panel[[metric]][[item]], metric = metric)
  }))
  out$metric <- factor(out$metric, levels = names(labels), labels = labels)
  out
}
plot_panel <- function(name, headline, y_title = "Observed value", columns = 2L) {
  observed <- plot_data(models[[name]], "observed")
  prediction <- plot_data(models[[name]], "prediction")
  figure <- ggplot(observed, aes(date, response)) +
    geom_ribbon(data = prediction, aes(x = date, ymin = lwr, ymax = upr), inherit.aes = FALSE,
                fill = "grey84") +
    geom_point(size = 1.25, alpha = 0.60, color = "grey20") +
    geom_line(data = prediction, aes(date, fit), inherit.aes = FALSE, linewidth = 0.55) +
    facet_wrap(vars(metric), scales = "free_y", ncol = columns) +
    labs(x = "Year", y = y_title, title = headline)
  format_plot(figure)
}

save_plot <- function(plot, path, height = 5.5) {
  ggsave(file.path(pilot, path), plot, width = 8.1, height = height, dpi = 220,
         device = ragg::agg_png, bg = "white")
}

save_plot(plot_panel("long", "Fixed four-group panel, 2000–2016"), "food-web-long-regression.png")
save_plot(plot_panel("benthos", "Benthic prey links to fish and crustaceans, 2000–2016"),
          "food-web-benthos-regression.png")
save_plot(plot_panel("crab", "Blue crab: functional structure of potential benthic prey"),
          "food-web-traits-regression.png", height = 3.55)

# Offset neither observations nor fitted lines. Coincident observations from
# the short panels remain on the same calendar dates and values.
short_plots <- lapply(c("observed", "prediction"), function(item) {
  rbind(cbind(plot_data(models$short_without, item), panel = "Without zooplankton"),
        cbind(plot_data(models$short_with, item), panel = "With zooplankton"))
})
short_plot <- ggplot(short_plots[[1]], aes(date, response, colour = panel)) +
  geom_ribbon(data = short_plots[[2]], aes(x = date, ymin = lwr, ymax = upr, fill = panel),
              inherit.aes = FALSE, alpha = 0.16) +
  geom_point(aes(shape = panel), size = 1.3, alpha = 0.56) +
  geom_line(data = short_plots[[2]], aes(date, fit, linetype = panel), linewidth = 0.6) +
  scale_color_manual(values = c("With zooplankton" = "#0874A5", "Without zooplankton" = "grey26")) +
  scale_fill_manual(values = c("With zooplankton" = "#0874A5", "Without zooplankton" = "grey36"), guide = "none") +
  facet_wrap(vars(metric), scales = "free_y", ncol = 2) +
  labs(title = "Matched four- and five-group panels, 2009–2013", x = "Year", y = "Observed value",
       colour = NULL, shape = NULL, linetype = NULL)
short_plot <- format_plot(short_plot, date_breaks = "1 year")
save_plot(short_plot, "food-web-matched-regression.png", height = 5.85)
writeLines(report)
