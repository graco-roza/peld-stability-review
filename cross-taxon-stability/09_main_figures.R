suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))
get_results <- function(x) fread(file.path(out, paste0(x, ".csv")), na.strings = "")
fig_dir <- file.path(base, "figures")
theme_set(theme_classic(base_size = 10) +
  theme(plot.title.position = "plot", plot.title = element_text(face = "bold", size = 10.5),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9),
        legend.position = "bottom", plot.caption = element_text(hjust = 0, size = 8)))
pdf_png <- function(x, filename, width, height) {
  ggsave(file.path(fig_dir, paste0(filename, ".pdf")), x, width = width, height = height,
         device = grDevices::cairo_pdf, bg = "white")
  ggsave(file.path(fig_dir, paste0(filename, ".png")), x, width = width, height = height,
         dpi = 300, device = ragg::agg_png, bg = "white")
}
label_group <- function(g) factor(group_labels[g], levels = rev(unname(group_labels)))
group_short <- c(phyto = "Phyto.", zoo = "Zoo.", larvae = "Larvae", benthos = "Benthos",
                 fish = "Fish", crust = "Crust.", birds = "Birds")
empty_panel <- function(title, text) ggplot() + annotate("text", x = 0, y = 0, label = text, size = 3.2) +
  xlim(-1, 1) + ylim(-1, 1) + labs(title = title) + theme_void() +
  theme(plot.title = element_text(face = "bold", size = 10))
dodge <- position_dodge(width = .55)

event_index <- read_local("biological-events")
obs_matrix <- read_local("unverified-regional-sources")
timeline <- unique(event_index[group %chin% group_order & has_records, .(group, date, observation = "Verified event")]
)
larvae_calendar <- read_local("biological-records")[group == "larvae", unique(date)]
timeline <- rbind(timeline, data.table(group = "larvae", date = larvae_calendar,
    observation = "Verified event"))
for (g in c("crust", "birds")) {
  x <- if (g == "crust") obs_matrix$crustaceos else obs_matrix$aves
  timeline <- rbind(timeline, data.table(group = g, date = as.IDate(paste0(rownames(x), "-01")),
    observation = "Regional calendar only"))
}
timeline[, name := label_group(group)]
fig1_a <- ggplot(timeline, aes(as.Date(date), name, color = observation)) +
  geom_point(shape = "|", size = 2.4, stroke = .45, alpha = .8) +
  scale_color_manual(values = c("Verified event" = "#364f6b", "Regional calendar only" = "#b5bac2")) +
  labs(title = "A  Monitoring coverage", x = "Calendar year", y = NULL, color = NULL)
magnitude <- get_results("stability-magnitude")
magnitude <- magnitude[group %chin% group_order & years >= 3L &
  (context == "full" | startsWith(context, "matched"))]
magnitude[, detail := factor(fifelse(group == "zoo" & grepl("coastal", protocol), "Zooplankton (coast)",
                               fifelse(group == "zoo", "Zooplankton (estuary)", group_labels[group])),
      levels = rev(c("Phytoplankton","Zooplankton (estuary)","Zooplankton (coast)",
                     "Ichthyoplankton larvae","Benthos","Fish","Crustaceans","Birds")))]
magnitude[, sample := fifelse(context == "full", "Full record", sub("^matched ", "Matched ", context))]
mag_plot <- function(metrics, lab, title, xlab, vertical = NULL) {
  a <- copy(magnitude[metric %chin% metrics & is.finite(estimate)])
  a[, facet := factor(lab[match(metric, metrics)], levels = lab)]
  ggplot(a, aes(estimate, detail, colour = sample, shape = sample, group = sample)) +
    (if (!is.null(vertical)) geom_vline(xintercept = vertical, colour = "grey50", linewidth = .4)) +
    geom_errorbar(aes(xmin = low, xmax = high), orientation = "y", position = dodge, width = .30, na.rm = TRUE) +
    geom_point(position = dodge, size = 2, na.rm = TRUE) +
    facet_wrap(vars(facet), scales = "free_x", nrow = 1) +
    scale_color_manual(values = c("Full record" = "#233e58","Matched larvae–fish" = "#ac572a","Matched phyto–zoo" = "#337e73")) +
    labs(title = title, x = xlab, y = NULL, colour = NULL, shape = NULL)
}
fig1_b <- mag_plot(c("richness_cv","aggregate_abundance_cv"), c("Richness","Total abundance"),
                    "B  Seasonal variation in magnitude","Season-adjusted CV")
fig1_c <- mag_plot(c("taxonomic","quantitative","functional_feeding"), c("Sørensen","Bray–Curtis","Feeding traits"),
                    "C  Annual compositional instability","Mean dissimilarity") + coord_cartesian(xlim = c(0, 1))
fig1_d <- mag_plot("ses_feeding", "Feeding traits", "D  Functional turnover relative to the null",
                    "Mean functional SES", 0)
figure1 <- ((fig1_a | fig1_b) / (fig1_c | fig1_d)) +
  plot_annotation(title = "Multidimensional stability across biological communities",
    caption = "Points are equally weighted station estimates with 95% joint year-block bootstrap intervals. Matched samples use the same contributing periods. Blank marks denote unavailable metrics.")
pdf_png(figure1, "figure-1-stability-magnitude", 13, 9.3)

con <- get_results("cross-taxon-concordance")
delta <- get_results("cross-dimensional-delta")
pair_tile <- function(rows, title, value = "adjusted", limits = c(-1,1)) {
  if (!"low" %in% names(rows)) rows[, `:=`(low = NA_real_, high = NA_real_)]
  a <- copy(rows)
  a[, `:=`(a = match(group_a, group_order), b = match(group_b, group_order), coefficient = get(value))]
  a[, shown := is.finite(coefficient) & support %chin% c("eligible", "exploratory")]
  a[, fill := ifelse(shown, coefficient, NA_real_)]
  a[, label := fifelse(shown,
      sprintf("%.2f%s\n[%s, %s]\nn=%d", coefficient, ifelse(support == "exploratory", "†", ""),
        ifelse(is.finite(low), sprintf("%.2f", low), "–"),
        ifelse(is.finite(high), sprintf("%.2f", high), "–"), distinct_months), "—")]
  ggplot(a, aes(b, a)) + geom_tile(aes(fill = fill), colour = "white", linewidth = .3) +
    geom_text(aes(label = label, color = !is.na(fill) & abs(fill) > .70), size = 2.35, lineheight = .94) +
    scale_color_manual(values = c("TRUE" = "white", "FALSE" = "#222831"), guide = "none") +
    scale_fill_gradient2(low = "#ab493a", mid = "#f7f7f7", high = "#285992", midpoint = 0,
                         limits = limits, oob = scales::squish, na.value = "#e3e5e8", name = if (value == "difference") "Δρ" else "Spearman ρ") +
    scale_x_continuous(breaks = seq_along(group_order), labels = unname(group_short), limits = c(.5,7.5)) +
    scale_y_reverse(breaks = seq_along(group_order), labels = unname(group_short), limits = c(7.5,.5)) +
    coord_fixed() + labs(title = title, x = NULL, y = NULL) +
    theme(axis.text.x = element_text(angle = 38, hjust = 1), axis.line = element_blank(), axis.ticks = element_blank())
}
d_compare <- delta[scope == "station_fixed" & is.finite(difference)]
if (nrow(d_compare)) {
  d_compare[, label := paste(group_short[group_a], "–", group_short[group_b], "·", metric_labels[metric])]
  d_compare[, support_label := paste0("n=", distinct_months, ifelse(support == "exploratory", "†", ""))]
  fig2_d <- ggplot(d_compare, aes(difference, label)) +
    geom_vline(xintercept = 0, colour = "grey55") +
    geom_errorbar(aes(xmin = low, xmax = high), orientation = "y", width = .20, na.rm = TRUE) +
    geom_point(size = 2) + geom_text(aes(label = support_label), vjust = -1, size = 2.7) +
    labs(title = "D  Concordance differences on identical observations", x = "Δρ vs matched taxonomic instability", y = NULL)
} else fig2_d <- empty_panel("D  Concordance differences", "No pair has both dimensions")
figure2 <- ((pair_tile(con[scope == "station_fixed" & metric == "taxonomic"], "A  Taxonomic instability") |
              pair_tile(con[scope == "station_fixed" & metric == "functional_feeding"], "B  Feeding instability")) /
            (pair_tile(con[scope == "station_fixed" & metric == "aggregate"], "C  Aggregate abundance instability") |
              fig2_d)) +
  plot_annotation(title = "Cross-taxon instability concordance at compatible stations",
    caption = "Annotations show season-adjusted effects, 95% joint year-block intervals, and distinct temporal observations. † Exploratory support. Grey cells are unestimated.")
pdf_png(figure2, "figure-2-cross-taxon-concordance", 12, 10.4)

env_beta <- get_results("environmental-coefficients")
e <- get_results("environmental-concordance")
cv <- get_results("environmental-heldout")
prep_label <- function(d) {
  d[, label := paste(group_short[group_a], "–", group_short[group_b], "·", metric_labels[metric])]
  d[, area := factor(scope, levels = c("station_fixed", "regional_fixed"), labels = c("Stations", "Regional"))]
  d
}
a <- env_beta[scope == "station_fixed" & metric == "taxonomic" & is.finite(coefficient)]
if (nrow(a)) {
  a[, taxon := fifelse(group == "zoo" & grepl("coastal", protocol), "Zoo. (coast)",
                  fifelse(group == "zoo", "Zoo. (estuary)", unname(group_short[group])))]
  a[, predictor := factor(predictor, labels = c(if (flow_available) "Discharge" else "Precipitation proxy",
                                                   "Salinity", "Temperature"))]
  fig3_a <- ggplot(a, aes(coefficient, taxon, color = predictor)) + geom_vline(xintercept = 0, color = "grey55") +
    geom_errorbar(aes(xmin = low, xmax = high), orientation = "y", position = dodge, width = .30, na.rm = TRUE) +
    geom_point(position = dodge, size = 2) +
    labs(title = "A  Environmental associations with taxonomic instability",
         x = "Coefficient per predictor SD (fractional logit)", y = NULL, colour = NULL)
} else fig3_a <- empty_panel("A  Environmental associations", "No model met the support requirements")
selected <- c("taxonomic","quantitative","aggregate","functional_feeding")
b <- prep_label(e[metric %chin% selected & is.finite(delta_rho)])
if (nrow(b)) {
  b_data <- rbind(b[, .(label, area, adjusted = season_only, lo = season_low, hi = season_high, model = "Season only")],
                  b[, .(label, area, adjusted = environment_adjusted, lo = environment_low, hi = environment_high, model = "Environment")])
  fig3_b <- ggplot(b_data, aes(adjusted, label, colour = model)) + geom_vline(xintercept = 0, color = "grey55") +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", position = dodge, width = .30, na.rm = TRUE) +
    geom_point(position = dodge, size = 2) + facet_grid(area ~ ., scales = "free_y", space = "free_y") +
    labs(title = "B  Concordance before and after adjustment", x = "Residual Spearman ρ", y = NULL, colour = NULL)
  fig3_c <- ggplot(b, aes(delta_rho, label)) + geom_vline(xintercept = 0, color = "grey55") +
    geom_errorbar(aes(xmin = low, xmax = high), orientation = "y", width = .25, na.rm = TRUE) +
    geom_point(size = 2) + facet_grid(area ~ ., scales = "free_y", space = "free_y") +
    labs(title = "C  Paired change in concordance", x = "Δρ · season-only minus full", y = NULL)
} else {
  fig3_b <- empty_panel("B  Before and after adjustment", "No eligible matched complete-case panel")
  fig3_c <- empty_panel("C  Paired change", "No eligible matched complete-case panel")
}
d <- prep_label(cv[metric %chin% selected & is.finite(delta_rho)])
if (nrow(d)) {
  fig3_d <- ggplot(d, aes(delta_rho, label)) + geom_vline(xintercept = 0, color = "grey55") +
    geom_errorbar(aes(xmin = low, xmax = high), orientation = "y", width = .25, na.rm = TRUE) +
    geom_point(size = 2) + facet_grid(area ~ ., scales = "free_y", space = "free_y") +
    labs(title = "D  Held-out year blocks", x = "Out-of-sample Δρ", y = NULL)
} else fig3_d <- empty_panel("D  Held-out year blocks", "No eligible held-out residual series")
figure3 <- ((fig3_a | fig3_b) / (fig3_c | fig3_d)) +
  plot_annotation(title = "Environmental dependence of cross-taxon concordance",
    caption = paste("Hydrological input:", hydrology,
      "· Fixed models and paired temporal bootstrap. Out-of-sample intervals condition on held-out predictions. Associations are observational."))
pdf_png(figure3, "figure-3-environmental-adjustment", 13.2, 10.3)
