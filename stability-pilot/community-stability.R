# Run from the project root: Rscript --vanilla stability-pilot/community-stability.R
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
project <- if (length(args)) args[1] else "."
pilot <- file.path(project, "stability-pilot")
source(file.path(pilot, "stability-trend-models.R"))
analysis <- list.dirs(project, recursive = FALSE)
analysis <- analysis[grepl("^An.* R$", basename(analysis))]
stopifnot(length(analysis) == 1L)
communities <- readRDS(file.path(
  analysis, "archive", "estrutura_original_2026_11_16", "Ecologicals trajectories",
  "Ecological_trajectories_feasibility_2026-11-13", "01_data_audit", "PREPARED_DATA.rds"
))$full
communities$vas <- NULL

group_names <- c(fitoplancton = "Phytoplankton", zooplancton = "Zooplankton",
                 ictioplancton = "Ichthyoplankton", macrofauna_bentonica = "Benthic macrofauna",
                 peixes = "Fish", crustaceos = "Crustaceans", aves = "Birds")
groups <- names(group_names)
stopifnot(setequal(groups, names(communities)))

summarize_matrix <- function(x) {
  months <- sort(rownames(x))
  x <- x[months, , drop = FALSE]
  stopifnot(all(x %in% c(0, 1)), !anyDuplicated(months))
  sampling <- calendar_data(months)
  S <- rowSums(x)
  year_index <- calendar_index(sampling$date)
  before <- match(year_index - 12L, year_index)
  second <- which(!is.na(before))
  first <- before[second]
  a <- rowSums(x[first, , drop = FALSE] * x[second, , drop = FALSE])
  b <- S[first] - a
  c <- S[second] - a
  denominator <- 2 * a + b + c
  smaller_exclusive <- pmin(b, c)
  sorensen <- ifelse(denominator > 0, (b + c) / denominator, NA_real_)
  replacement <- ifelse(a + smaller_exclusive > 0, smaller_exclusive / (a + smaller_exclusive), 0)
  replacement[denominator == 0] <- NA_real_
  nestedness <- pmax(sorensen - replacement, 0)
  stopifnot(all(abs(sorensen - replacement - nestedness) < 1e-10, na.rm = TRUE))
  annual <- data.frame(sampling[second, ], first = months[first],
                       turnover = sorensen, replacement, nestedness,
                       richness_change = abs(S[second] - S[first]) / mean(S))
  monthly <- data.frame(sampling, richness = S)

  season_model <- lm(richness ~ season, monthly)
  season_cv <- sqrt(sum(residuals(season_model)^2) / df.residual(season_model)) / mean(S)
  summary <- data.frame(
    start = months[1], end = tail(months, 1), months = length(months),
    sampled_calendar_months = nlevels(sampling$season), taxa = sum(colSums(x) > 0), mean_richness = mean(S),
    raw_cv = sd(S) / mean(S), seasonal_cv = season_cv,
    pairs = nrow(annual), informative = sum(is.finite(sorensen)), mean_sorensen = mean(sorensen, na.rm = TRUE),
    replacement = mean(replacement, na.rm = TRUE), nestedness = mean(nestedness, na.rm = TRUE),
    relative_richness_change = mean(annual$richness_change)
  )
  list(monthly = monthly, annual = annual, summary = summary)
}

trim <- function(x, from, to) x[rownames(x) >= from & rownames(x) <= to, , drop = FALSE]
zoo <- communities$zooplancton
communities$zooplancton <- trim(zoo, "2009-04", "2013-12")
series <- setNames(lapply(groups, function(g) summarize_matrix(communities[[g]])), groups)
zoo_published <- summarize_matrix(trim(zoo, "2009-04", "2013-03"))
zoo_late <- summarize_matrix(zoo[rownames(zoo) >= "2014-01", , drop = FALSE])
window <- setNames(lapply(groups, function(g) {
  summarize_matrix(trim(communities[[g]], "2009-04", "2013-12"))
}), groups)
summary_table <- function(x) do.call(rbind, lapply(names(x), function(g) {
  cbind(group = group_names[[g]], x[[g]]$summary)
}))

model_groups <- lapply(groups, function(g) {
  x <- series[[g]]
  list(richness = fit_trend(x$monthly, "richness"),
       turnover = fit_trend(x$annual, "turnover"),
       richness_change = fit_trend(x$annual, "richness_change", lag = 24))
})
names(model_groups) <- groups

trends <- do.call(rbind, lapply(groups, function(g) {
  models <- Filter(Negate(is.null), model_groups[[g]])
  do.call(rbind, lapply(names(models), function(metric) {
    cbind(group = group_names[[g]], metric, models[[metric]]$trend)
  }))
}))
trends$adjusted_q <- p.adjust(trends$seasonal_p, "BH")
components <- do.call(rbind, lapply(groups, function(g) {
  annual <- series[[g]]$annual
  annual <- annual[is.finite(annual$turnover), ]
  slope <- function(metric) {
    unname(coef(lm(reformulate(c("year", "season"), metric), annual))["year"])
  }
  data.frame(group = group_names[[g]], n = nrow(annual),
             replacement_slope = slope("replacement"), nestedness_slope = slope("nestedness"))
}))
beta_trends <- trends[trends$metric == "turnover", "seasonal_slope"]
stopifnot(all(abs(components$replacement_slope + components$nestedness_slope - beta_trends) < 1e-10))

bird <- series$aves$monthly
bird_eras <- do.call(rbind, lapply(split(bird, bird$date < as.Date("2018-01-01")), function(era) {
  data.frame(start = min(era$date), end = max(era$date), months = nrow(era),
    mean_richness = mean(era$richness),
    seasonal_richness_slope = fit_trend(era, "richness")$trend$seasonal_slope)
}))
zoo_sensitivity <- rbind(
  local_pre_break = model_groups$zooplancton$turnover$trend,
  archive_date_limit = fit_trend(zoo_published$annual, "turnover")$trend
)
stopifnot(nrow(trends) == 21, series$zooplancton$summary$informative == 41,
          all(trends$seasonal_lower <= trends$seasonal_slope & trends$seasonal_slope <= trends$seasonal_upper))
saveRDS(list(community_series = series, summaries = summary_table(series), short_window = summary_table(window),
             zooplankton_archive_window = zoo_published, zooplankton_later_protocol = zoo_late,
             trends = trends, turnover_components = components,
             bird_eras = bird_eras, zooplankton_trend_sensitivity = zoo_sensitivity), file.path(pilot, "community-stability-results.rds"))

report <- capture.output({
  options(width = 145)
  cat("Community stability | Patos Lagoon regional monthly occurrence matrices\n\n")
  cat("Richness CV is SD / mean. Seasonal richness CV uses residual SD after removal of fixed calendar-month effects.\n")
  cat("Relative richness change is mean absolute same-month annual change divided by the group's long-term mean richness.\n")
  cat("Sørensen compares the same month in consecutive years and is partitioned into replacement and nestedness\n")
  cat("(Baselga 2010, doi:10.1111/j.1466-8238.2009.00490.x). Both-month empty pairs have undefined dissimilarity.\n")
  cat("A pair with exactly one empty month contributes total dissimilarity of one, assigned to nestedness.\n")
  cat("Models show descriptive simple linear trends. Inference uses month effects, Bartlett calendar HAC\n")
  cat("(12 months for richness and 24 for annual metrics), and BH correction across the 21 trend tests.\n")
  cat("Zooplankton's primary series uses the local pre-break calendar. The published archive stops in March 2013.\n")
  cat("Matrices record occurrence. Survey coverage, effort, gear and taxonomic resolution differ among groups.\n\n")
  cat("Within-community estimates on each community's own calendar\n")
  print(summary_table(series), row.names = FALSE, digits = 4, na.print = "—")
  cat("\nCommon 2009-04 to 2013-12 window, retaining each community's actual survey months\n")
  print(summary_table(window), row.names = FALSE, digits = 4, na.print = "—")
  cat("\nZooplankton effort and taxonomy sensitivity\n")
  print(rbind(published_archive_dates = zoo_published$summary, after_recording_break = zoo_late$summary), digits = 4)
  cat("\nTrends per year\n")
  print(trends[, c("group", "metric", "n", "slope", "lower", "upper",
                   "seasonal_slope", "seasonal_lower", "seasonal_upper", "seasonal_p", "adjusted_q")],
        row.names = FALSE, digits = 4, na.print = "—")
  cat("\nComponents of each season-adjusted Sørensen slope (per year, descriptive)\n")
  print(components, row.names = FALSE, digits = 4)
  cat("\nBird richness before and after the long survey gap\n")
  print(bird_eras[order(bird_eras$start), ], row.names = FALSE, digits = 4)
  cat("\nZooplankton turnover trend over the two early-record definitions\n")
  print(zoo_sensitivity[, c("n", "seasonal_slope", "seasonal_lower", "seasonal_upper")], digits = 4)
})
writeLines(report, file.path(pilot, "community-stability-results.txt"))

draw <- function(metric, title, y_lab, filename, free_y = FALSE) {
  frames <- lapply(c("observed", "prediction"), function(item) {
    out <- do.call(rbind, lapply(names(model_groups), function(g) {
      m <- model_groups[[g]][[metric]]
      if (is.null(m)) return(NULL)
      cbind(group = group_names[[g]], m[[item]])
    }))
    out$group <- factor(out$group, levels = unname(group_names))
    out
  })
  fig <- ggplot(frames[[1]], aes(date, response)) +
    geom_ribbon(data = frames[[2]], aes(x = date, ymin = lwr, ymax = upr), inherit.aes = FALSE,
                fill = "grey84") +
    geom_point(size = 1.15, alpha = 0.62, colour = "grey22") +
    geom_line(data = frames[[2]], aes(date, fit), inherit.aes = FALSE, linewidth = 0.55) +
    facet_wrap(vars(group), ncol = 3, scales = if (free_y) "free_y" else "fixed") +
    scale_x_date(date_breaks = "10 years", date_labels = "%Y") +
    labs(x = "Year", y = y_lab, title = title) +
    theme_classic(base_size = 12) +
    theme(strip.background = element_blank(), strip.text = element_text(hjust = 0, size = 11),
          panel.spacing = grid::unit(1.05, "lines"), plot.title = element_text(size = 14))
  if (metric == "turnover") fig <- fig + scale_y_continuous(breaks = c(0, 0.5, 1)) + coord_cartesian(ylim = c(0, 1))
  ggsave(file.path(pilot, filename), fig, width = 8.5, height = 6.35, dpi = 220, device = ragg::agg_png)
}
draw("richness", "Species richness through time", "Detected taxa",
     "community-richness-regression.png", free_y = TRUE)
draw("turnover", "Year-to-year changes in community composition",
     "Sørensen dissimilarity", "community-turnover-regression.png")
draw("richness_change", "Year-to-year variation in species richness",
     "Absolute richness change / mean richness", "community-richness-change-regression.png")
writeLines(report)
