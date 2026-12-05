supp <- get_results("concordance-sensitivity")
s1 <- (pair_tile(con[scope == "regional_fixed" & metric == "taxonomic"], "A  Regional taxonomic concordance") |
       pair_tile(con[scope == "regional_fixed" & metric == "aggregate"], "B  Regional aggregate abundance")) /
      (pair_tile(con[scope == "regional_fixed" & metric == "quantitative"], "C  Regional quantitative composition") |
       pair_tile(con[scope == "regional_fixed" & metric == "richness"], "D  Regional richness change"))
pdf_png(s1, "supplement-1-regional-concordance", 12, 10.3)
null <- get_results("functional-null-distributions")
primary <- null[trait == "feeding" & basis == "occurrence" & matched >= 6]
primary[, group_label := group_labels[group]]
s2 <- ggplot(primary, aes(mean_null_distance, colour = scheme, fill = scheme)) +
  geom_histogram(aes(y = after_stat(density)), alpha = .26, bins = 25, position = "identity") +
  geom_vline(data = unique(primary[, .(group_label, mean_observed_distance)]),
             aes(xintercept = mean_observed_distance), linetype = "dashed", linewidth = .6) +
  facet_wrap(vars(group_label), scales = "free", ncol = 3) +
  labs(title = "Feeding-trait null distributions across the time series", x = "Mean functional dissimilarity",
       y = "Permutation density", fill = "Null", colour = "Null")
pdf_png(s2, "supplement-2-functional-nulls", 10, 5.2)
trait <- get_results("trait-coverage")[lag == 12L & trait == "feeding"]
trait[, group_label := group_labels[group]]
trait_long <- melt(trait, id.vars = c("group_label","protocol","basis","total_comparisons"),
   measure.vars = c("paired_60","paired_70","paired_80"), variable.name = "threshold", value.name = "passing")
trait_long[, threshold := factor(threshold, labels = c("60%","70%","80%"))]
s3 <- ggplot(trait_long[total_comparisons > 0], aes(threshold, passing/total_comparisons, color = basis,
                                                       group = interaction(basis,protocol))) +
  geom_line() + geom_point() + facet_wrap(vars(group_label), nrow = 2) + ylim(0,1) +
  labs(title = "Feeding-trait coverage thresholds", x = "Minimum coverage at both visits", y = "Fraction of pairs passing",
       colour = "Weighting")
pdf_png(s3, "supplement-3-trait-coverage", 9.5, 5)
r <- get_results("station-cv")[group == "shrimp" & block == 2L]
s4 <- ggplot(r, aes(adjusted, reorder(station, adjusted))) +
  geom_errorbar(aes(xmin = adjusted_low, xmax = adjusted_high), orientation = "y", width = .22) +
  geom_point(size = 2) +
  labs(title = "Pink shrimp population · season-adjusted CPUE variability", x = "Season-adjusted CV", y = NULL)
pdf_png(s4, "supplement-4-pink-shrimp", 7.3, 4)

# Export response-scale residual summaries at the original model support.
fit_objects <- read_local("environment-model-objects")
diagnostics <- list()
reading <- list()
for (key in names(fit_objects)) {
  tags <- strsplit(key, "/", fixed = TRUE)[[1]]
  g <- tags[1]; p <- tags[2]; scope <- tags[3]; name <- tags[4]
  source <- if (scope == "station_fixed")
    z[group == g & protocol == p & resolution == "species" & lag == 12L & (group != "fish" | station != "MARAMBAIA")]
    else regional[group == g & resolution == "species" & lag == 12L]
  x <- prep_env(source, name)
  if (!nrow(x)) next
  x <- x[env_complete(x)]
  x[, fitted := predict_env(fit_objects[[key]], x)]
  x[, residual := y - fitted]
  if (!any(is.finite(x$residual))) next
  diagnostics[[length(diagnostics)+1L]] <- data.table(group = g, protocol = p, scope, metric = name,
    response_min = min(x$y), response_max = max(x$y), n = nrow(x),
    residual_q05 = unname(quantile(x$residual,.05,na.rm=TRUE)),
    residual_median = median(x$residual,na.rm=TRUE),
    residual_q95 = unname(quantile(x$residual,.95,na.rm=TRUE)),
    residual_rms = sqrt(mean(x$residual^2,na.rm=TRUE)), residual_annual_lag = dep(x$residual,x,12L))
  if (name == "taxonomic" && scope == "station_fixed") {
    x[, bin := pmin(8L, ceiling(frank(fitted, ties.method = "average") / (.N / 8L)))]
    reading[[length(reading)+1L]] <- x[, .(group = unname(group_labels[g]), protocol = p,
      mean_fit = mean(fitted), mean_residual = mean(residual), n = .N), by = bin]
  }
}
emit(rbindlist(diagnostics), "environment-model-diagnostics")
diagnostic_points <- rbindlist(reading)
if (nrow(diagnostic_points)) {
  s5 <- ggplot(diagnostic_points, aes(mean_fit, mean_residual, group = protocol, color = protocol)) +
    geom_hline(yintercept = 0, linewidth = .45, color = "grey60") +
    geom_line(linewidth = .35) + geom_point(aes(size = n)) +
    facet_wrap(vars(group), ncol = 3) +
    labs(x = "Mean fitted dissimilarity in bin", y = "Mean response-scale residual", colour = "Protocol",
         size = "Observations", title = "Binned residual checks for station-level taxonomic models")
  pdf_png(s5, "supplement-5-environmental-diagnostics", 9.5, 5)
}
