# Run from the project root: Rscript --vanilla stability-pilot/food-web-coverage.R
project <- if (length(commandArgs(trailingOnly = TRUE))) commandArgs(trailingOnly = TRUE)[1] else "."
analysis_root <- list.dirs(project, recursive = FALSE, full.names = TRUE)
analysis_root <- analysis_root[grepl("^An.* R$", basename(analysis_root))]
stopifnot(length(analysis_root) == 1L)

data_path <- file.path(
  analysis_root, "archive", "estrutura_original_2026_11_16", "Ecologicals trajectories",
  "Ecological_trajectories_feasibility_2026-11-13", "01_data_audit", "PREPARED_DATA.rds"
)
data <- readRDS(data_path)$full
data$vas <- NULL
labels <- c(
  fitoplancton = "Phytoplankton", zooplancton = "Zooplankton",
  ictioplancton = "Ichthyoplankton", macrofauna_bentonica = "Benthic macrofauna",
  peixes = "Fish", crustaceos = "Crustaceans", aves = "Birds"
)

shared <- function(groups) sort(Reduce(intersect, lapply(data[groups], rownames)))
metrics <- function(dates) {
  if (!length(dates)) {
    return(data.frame(shared = 0L, annual_pairs = 0L, seasons = 0L, complete_years = 0L,
                      first = NA_character_, last = NA_character_))
  }
  year <- as.integer(substr(dates, 1L, 4L))
  month <- substr(dates, 6L, 7L)
  stopifnot(!anyDuplicated(dates))
  data.frame(
    shared = length(dates), annual_pairs = sum(sprintf("%04d-%s", year - 1L, month) %in% dates),
    seasons = length(unique(month)), complete_years = sum(table(year) == 12L),
    first = min(dates), last = max(dates)
  )
}

panels <- do.call(rbind, lapply(2L:length(data), function(k) {
  sets <- combn(names(data), k, simplify = FALSE)
  result <- do.call(rbind, lapply(sets, function(g) {
    cbind(groups = k, metrics(shared(g)), panel = paste(labels[g], collapse = " + "))
  }))
  result[order(-result$shared, -result$annual_pairs, result$panel), ]
}))
stopifnot(nrow(panels) == 120L)

options(width = 140L)
cat("Shared sampling calendar for candidate potential food webs\n")
cat("Shared means sampled somewhere in the regional dataset in the same calendar month.\n")
cat("Annual pairs are exactly twelve months apart. Counts depend on calendars only.\n")
cat("Ranked by shared-month count and then annual-pair count within each number of groups.\n")
cat("Food-web completeness, feeding evidence and overlap in habitat were not used to rank panels.\n\n")
print(panels[!duplicated(panels$groups), ], row.names = FALSE)

four <- c("fitoplancton", "ictioplancton", "peixes", "crustaceos")
five <- c(four, "zooplancton")
benthic <- c(four, "macrofauna_bentonica")
birds <- c(four, "aves")
zoop_all <- shared(five)
zoop_early <- zoop_all[zoop_all < "2014-01"]
stopifnot(length(shared(four)) == 195L, length(zoop_all) == 68L, length(zoop_early) == 52L)

cat("\nCompositionally distinct extensions of the four-group panel\n")
extension <- rbind(
  cbind(candidate = "Add zooplankton, all dates in local extract", metrics(zoop_all)),
  cbind(candidate = "Add zooplankton, restrict to pre-break extract", metrics(zoop_early)),
  cbind(candidate = "Add benthic macrofauna", metrics(shared(benthic))),
  cbind(candidate = "Add birds", metrics(shared(birds)))
)
print(extension, row.names = FALSE)
cat("\nPre-break five-group shared months by year\n")
print(table(substr(zoop_early, 1L, 4L)))
cat("\nFive-group benthic comparison calendar months\n")
print(table(substr(shared(benthic), 6L, 7L)))

cat("\nEvidence-to-occurrence check for two species-level diet records\n")
cat("Ferreira et al., Table 1, Patos Lagoon blue crab gut contents\n")
cat("https://periodicos.furg.br/atlantica/article/download/2693/1469/0\n")
dates <- shared(benthic)
crab <- data$crustaceos[dates, "Callinectes sapidus"]
for (prey in c("Erodona mactroides", "Heleobia australis")) {
  present <- data$macrofauna_bentonica[dates, prey]
  cat(sprintf("  %s → Callinectes sapidus: both recorded in %d of %d shared months.\n",
              prey, sum(present > 0 & crab > 0), length(dates)))
}
cat("  These counts describe the availability of documented links in principle, given monthly detections.\n")
cat("  The diet observations were not made in all these months. Two links cannot characterize a food web.\n")

cat("\nPartial coverage by group pair\n")
cat("A pair of months is usable for a group pair when both groups were sampled in both months.\n")
cat("The four- and five-group rows are fixed-coverage benchmarks, not summaries of the pairwise rows.\n")
period_metrics <- function(groups, lower, upper) {
  dates <- shared(groups)
  metrics(dates[dates >= lower & dates <= upper])[, c("shared", "annual_pairs")]
}
date_rows <- list(
  "Four groups, long record" = period_metrics(four, "2000-01", "2016-05"),
  "Four groups, local short calendar" = period_metrics(four, "2009-04", "2013-12"),
  "Four groups on exact five-group dates" = metrics(zoop_early)[, c("shared", "annual_pairs")],
  "Five groups including zooplankton, short" = period_metrics(five, "2009-04", "2013-12")
)
long_pairs <- combn(setdiff(names(data), "zooplancton"), 2L, simplify = FALSE)
short_pairs <- combn(names(data), 2L, simplify = FALSE)
pair_table <- function(pairs, start, end) {
  do.call(rbind, lapply(pairs, function(pair) {
    cbind(pair = paste(labels[pair], collapse = " ↔ "), period_metrics(pair, start, end))
  }))
}
print(do.call(rbind, date_rows))
cat("\nLong record 2000-01 to 2016-05, excludes zooplankton\n")
l <- pair_table(long_pairs, "2000-01", "2016-05")
print(l, row.names = FALSE)
cat("\nShort record 2009-04 to 2013-12, includes zooplankton\n")
s <- pair_table(short_pairs, "2009-04", "2013-12")
print(s, row.names = FALSE)
stopifnot(nrow(l) == 15L, nrow(s) == 21L, l$annual_pairs[l$pair == "Benthic macrofauna ↔ Crustaceans"] == 27L)

cat("\nAll candidate panels\n")
print(panels, row.names = FALSE)
cat("\nSource: ", substring(data_path, nchar(project) + 2), "\n", sep = "")
