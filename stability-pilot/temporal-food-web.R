# Run from the project root: Rscript --vanilla stability-pilot/temporal-food-web.R
args <- commandArgs(trailingOnly = TRUE)
project <- normalizePath(if (length(args)) args[1L] else ".")
pilot <- file.path(project, "stability-pilot")
source(file.path(pilot, "food-web-evidence.R"))
analysis <- list.dirs(project, recursive = FALSE)
analysis <- analysis[grepl("^An.* R$", basename(analysis))]
stopifnot(length(analysis) == 1L)

communities <- readRDS(file.path(
  analysis, "archive", "estrutura_original_2026_11_16", "Ecologicals trajectories",
  "Ecological_trajectories_feasibility_2026-11-13", "01_data_audit", "PREPARED_DATA.rds"
))$full
communities$vas <- NULL

node_id <- function(group, taxon) paste(group, taxon, sep = "::")
shared <- function(groups) sort(Reduce(intersect, lapply(communities[groups], rownames)))
restrict <- function(dates, first, last) dates[dates >= first & dates <= last]
annual_pairs <- function(dates) {
  next_year <- sprintf("%04d-%s", as.integer(substr(dates, 1, 4)) + 1L, substr(dates, 6, 7))
  exists <- next_year %in% dates
  data.frame(first = dates[exists], second = next_year[exists])
}
four <- c("fitoplancton", "ictioplancton", "peixes", "crustaceos")
five <- c(four, "zooplancton")
long_groups <- setdiff(names(communities), "zooplancton")
long_dates <- sort(unique(unlist(lapply(communities[long_groups], rownames))))
short_dates <- sort(unique(unlist(lapply(communities, rownames))))
long <- function(dates) restrict(dates, "2000-01", "2016-05")
short <- function(dates) restrict(dates, "2009-04", "2013-12")
panels <- list(
  long_four = list(groups = four, dates = long(shared(four))),
  short_matched_four = list(groups = four, dates = short(shared(five))),
  short_matched_five = list(groups = five, dates = short(shared(five))),
  long_partial = list(groups = long_groups, dates = long(long_dates)),
  short_partial = list(groups = names(communities), dates = short(short_dates))
)

make_nodes <- function(groups, dates) {
  do.call(cbind, lapply(groups, function(group) {
    community <- communities[[group]]
    result <- community[match(dates, rownames(community)), , drop = FALSE]
    rownames(result) <- dates
    colnames(result) <- node_id(group, colnames(community))
    result
  }))
}

links <- food_web_links
links$from <- node_id(links$resource_group, links$resource)
links$to <- node_id(links$consumer_group, links$consumer)
all_nodes <- unlist(Map(node_id, names(communities), lapply(communities, colnames)),
                    use.names = FALSE)
links$matched <- links$from %in% all_nodes & links$to %in% all_nodes
stopifnot(!anyDuplicated(links[c("from", "to")]), !anyDuplicated(all_nodes))

link_states <- function(nodes, edges) {
  resource <- nodes[, edges$from, drop = FALSE]
  consumer <- nodes[, edges$to, drop = FALSE]
  result <- resource * consumer
  colnames(result) <- paste(edges$from, edges$to, sep = " -> ")
  result
}

turnover <- function(first, second) {
  observed <- !is.na(first) & !is.na(second)
  first <- first[observed]
  second <- second[observed]
  denominator <- sum(first + second)
  c(comparable = sum(observed), active_union = sum(first + second > 0),
    sorensen = if (denominator > 0) sum(first != second) / denominator else NA_real_)
}

compare_pairs <- function(states, pairs) {
  metrics <- t(vapply(seq_len(nrow(pairs)), function(i) {
    turnover(states[pairs$first[i], ], states[pairs$second[i], ])
  }, c(comparable = 0, active_union = 0, sorensen = 0)))
  cbind(pairs, metrics)
}

group_pairs <- function(groups) {
  expand.grid(resource_group = groups, consumer_group = groups, stringsAsFactors = FALSE)
}

network_metrics <- function(nodes, edges, groups) {
  states <- link_states(nodes, edges)
  pairs <- annual_pairs(rownames(nodes))
  by_group <- group_pairs(groups)
  by_group$shared_months <- by_group$annual_pairs <- by_group$catalogued <- integer(nrow(by_group))
  block_turnover <- vector("list", nrow(by_group))
  for (i in seq_len(nrow(by_group))) {
    pair_groups <- unlist(by_group[i, c("resource_group", "consumer_group")], use.names = FALSE)
    dates <- intersect(rownames(nodes), shared(unique(pair_groups)))
    block_pairs <- annual_pairs(dates)
    use <- edges$resource_group == pair_groups[1L] & edges$consumer_group == pair_groups[2L]
    by_group[i, c("shared_months", "annual_pairs", "catalogued")] <-
      c(length(dates), nrow(block_pairs), sum(use))
    block_turnover[[i]] <- compare_pairs(states[, use, drop = FALSE], block_pairs)
  }
  names(block_turnover) <- paste(by_group$resource_group, by_group$consumer_group, sep = " -> ")

  # Degree is conditional on detection of the focal node, with the number of
  # observable catalogued partners provided separately in partial panels.
  degree <- function(focal) {
    ids <- unique(focal)
    active <- observed <- matrix(NA_integer_, nrow(nodes), length(ids),
                                 dimnames = list(rownames(nodes), ids))
    annual_change <- matrix(NA_real_, nrow(pairs), length(ids),
                            dimnames = list(pairs$first, ids))
    for (id in ids) {
      detected <- which(nodes[, id] == 1L)
      local <- states[detected, focal == id, drop = FALSE]
      count <- rowSums(!is.na(local))
      observed[detected, id] <- count
      active[detected[count > 0], id] <- rowSums(local, na.rm = TRUE)[count > 0]

      first <- states[pairs$first, focal == id, drop = FALSE]
      second <- states[pairs$second, focal == id, drop = FALSE]
      joint <- !is.na(first) & !is.na(second)
      eligible <- which(nodes[pairs$first, id] == 1L & nodes[pairs$second, id] == 1L &
                          rowSums(joint) > 0L)
      annual_change[eligible, id] <- rowSums(second - first, na.rm = TRUE)[eligible]
    }
    list(active = active, catalogued_observable = observed, annual_change = annual_change)
  }
  monthly <- data.frame(
    month = rownames(nodes), observable_links = rowSums(!is.na(states)),
    available_links = rowSums(states, na.rm = TRUE)
  )
  monthly$available_links[monthly$observable_links == 0L] <- NA_integer_
  list(
    edges = edges, states = states, months = monthly, group_coverage = by_group,
    link_turnover = compare_pairs(states, pairs),
    species_turnover = compare_pairs(nodes, pairs),
    linked_species_turnover = compare_pairs(nodes[, unique(c(edges$from, edges$to)), drop = FALSE], pairs),
    block_turnover = block_turnover, generality = degree(edges$to), vulnerability = degree(edges$from)
  )
}

trait_data <- readRDS(file.path(
  analysis, "data", "processed", "acoplamento_pipeline_2026_11_16",
  "03_base_funcional_atual", "dados_com_ruppia_recalculados.rds"
))$originais$macrofauna_bentonica

# Equal weight for each fuzzy-coded block. All three blocks are independent of
# link construction. Use a single geometry across panels and months.
trait_blocks <- list(
  shape = c("Globoso", "Vermiforme", "Comprimido Dorso Ventralmente", "Comprimido Lateralmente"),
  mobility = c("Limitada", "Semi-móvel", "Móvel"),
  living_habit = c("Livre", "Toca", "Tubo")
)
traits <- unique(trait_data[, c("Species", unlist(trait_blocks, use.names = FALSE))])
# Multiple conflicting profiles are ambiguous. Exclude these from trait space.
ambiguous <- unique(traits$Species[duplicated(traits$Species)])
traits <- traits[!traits$Species %in% ambiguous, , drop = FALSE]
coordinates <- do.call(cbind, lapply(trait_blocks, function(block) {
  values <- as.matrix(traits[, block])
  stopifnot(is.numeric(values), all(values[is.finite(values)] >= 0))
  values / rowSums(values) / sqrt(2 * length(trait_blocks))
}))
rownames(coordinates) <- node_id("macrofauna_bentonica", traits$Species)
coordinates <- coordinates[apply(is.finite(coordinates), 1L, all), , drop = FALSE]

fdis <- function(x) mean(sqrt(rowSums(sweep(x, 2L, colMeans(x))^2)))

dispersion_null <- function(prey, pool, coordinates, max_draws = 9999L) {
  size <- length(prey)
  unavailable <- c(ses = NA_real_, p = NA_real_, draws = 0)
  if (size < 2L || length(pool) <= size || !all(prey %in% pool)) return(unavailable)
  exact <- lchoose(length(pool), size) <= log(max_draws)
  statistic <- function(ids) fdis(coordinates[ids, , drop = FALSE])
  null <- if (exact) combn(pool, size, statistic) else {
    replicate(max_draws, statistic(sample(pool, size)))
  }
  sd_null <- if (exact) sqrt(mean((null - mean(null))^2)) else sd(null)
  if (sd_null < 1e-12) return(c(ses = NA_real_, p = NA_real_, draws = length(null)))
  measured <- statistic(prey)
  extreme <- sum(abs(null - mean(null)) >= abs(measured - mean(null)) - 1e-12)
  correction <- as.integer(!exact)
  c(ses = (measured - mean(null)) / sd_null,
    p = (extreme + correction) / (length(null) + correction), draws = length(null))
}

benthic_metrics <- function(network, nodes) {
  edges <- network$edges
  benthic <- which(edges$resource_group == "macrofauna_bentonica")
  consumers <- unique(edges$to[benthic])
  dates <- rownames(nodes)
  result <- setNames(vector("list", length(consumers)), consumers)
  for (consumer in consumers) {
    edge_ids <- benthic[edges$to[benthic] == consumer]
    trait_edges <- edge_ids[edges$from[edge_ids] %in% rownames(coordinates)]
    state <- network$states[, trait_edges, drop = FALSE]
    pool <- intersect(reviewed_prey_pools[[consumer]], rownames(coordinates))
    if (length(pool) && !all(pool %in% colnames(nodes))) {
      stop("Reviewed prey pool contains nodes outside the panel: ", consumer)
    }
    centroid <- matrix(NA_real_, nrow(nodes), ncol(coordinates), dimnames = list(dates, NULL))
    monthly <- data.frame(month = dates, prey = NA_integer_, fdis = NA_real_,
                          ses = NA_real_, p = NA_real_, draws = 0)
    for (i in which(nodes[, consumer] == 1L)) {
      if (anyNA(state[i, ]) || !ncol(state)) next
      ids <- edges$from[trait_edges][state[i, ] == 1L]
      monthly$prey[i] <- length(ids)
      if (!length(ids)) next
      prey_coords <- coordinates[ids, , drop = FALSE]
      centroid[i, ] <- colMeans(prey_coords)
      if (length(ids) < 2L) next
      monthly$fdis[i] <- fdis(prey_coords)
      if (!length(pool) || anyNA(nodes[i, pool])) next
      monthly[i, c("ses", "p", "draws")] <- dispersion_null(ids, pool[nodes[i, pool] == 1], coordinates)
    }
    pairs <- annual_pairs(dates)
    pairs$centroid_shift <- sqrt(rowSums((centroid[pairs$first, , drop = FALSE] -
                                         centroid[pairs$second, , drop = FALSE])^2))
    result[[consumer]] <- list(
      documented_benthic_prey = length(edge_ids), trait_matched_prey = length(trait_edges),
      monthly = monthly, annual = pairs
    )
  }
  result
}

# Regression checks for missing endpoints, double-empty pairs and the null model.
stopifnot(
  turnover(c(1, NA, 0), c(0, 1, 0))[["sorensen"]] == 1,
  turnover(c(1, 1, 0), c(1, 0, 1))[["sorensen"]] == 0.5,
  is.na(turnover(c(0, NA), c(0, 1))[["sorensen"]]),
  identical(unname(link_states(matrix(c(0, NA), nrow = 1,
    dimnames = list(NULL, c("a", "b"))), data.frame(from = "a", to = "b"))[1, 1]), NA_real_),
  identical(vapply(panels[1:3], function(p) length(p$dates), integer(1)),
            c(long_four = 193L, short_matched_four = 52L, short_matched_five = 52L))
)
check_coords <- matrix(c(0, 1, 4), ncol = 1, dimnames = list(letters[1:3], NULL))
check_null <- dispersion_null(c("a", "b"), letters[1:3], check_coords)
stopifnot(fdis(check_coords[c("a", "b"), , drop = FALSE]) == 0.5,
          check_null[["draws"]] == 3, check_null[["ses"]] < 0)

evidence_scopes <- list(
  documented = unique(links$scope),
  estuary_diet_only = "estuary_diet"
)
set.seed(313)
results <- lapply(panels, function(panel) {
  nodes <- make_nodes(panel$groups, panel$dates)
  lapply(evidence_scopes, function(scopes) {
    use <- links$matched & links$scope %in% scopes &
      links$resource_group %in% panel$groups & links$consumer_group %in% panel$groups
    network <- network_metrics(nodes, links[use, , drop = FALSE], panel$groups)
    network$benthic_traits <- benthic_metrics(network, nodes)
    network
  })
})
stopifnot(identical(results$short_matched_four$documented$link_turnover[, 1:2],
                    results$short_matched_five$documented$link_turnover[, 1:2]))
saveRDS(list(inventory = links, panels = panels, trait_coordinates = coordinates, results = results),
        file.path(pilot, "temporal-food-web-results.rds"))

median_or_na <- function(x) if (any(is.finite(x))) median(x, na.rm = TRUE) else NA_real_
summary_rows <- lapply(names(results), function(panel) {
  do.call(rbind, lapply(names(results[[panel]]), function(evidence) {
    x <- results[[panel]][[evidence]]
    data.frame(panel, evidence, months = nrow(x$months), links = nrow(x$edges),
      annual_pairs = nrow(x$link_turnover), informative_pairs = sum(!is.na(x$link_turnover$sorensen)),
      median_available_links = median_or_na(x$months$available_links),
      median_link_turnover = median_or_na(x$link_turnover$sorensen),
      median_linked_taxon_turnover = median_or_na(x$linked_species_turnover$sorensen),
      median_sampled_taxon_turnover = median_or_na(x$species_turnover$sorensen))
  }))
})
report <- capture.output({
  options(width = 160)
  cat("Patos Lagoon | Temporal availability of documented feeding links\n\n")
  cat("Regional month-level occurrence gates an independent, directed feeding-link inventory.\n")
  cat("Both endpoints sampled: 1 if both recorded, 0 otherwise. Either endpoint unsampled: NA.\n")
  cat("Annual comparisons use the same calendar month and the links observable on both dates.\n")
  cat("A comparison with zero available links on both dates has undefined Sørensen dissimilarity.\n")
  cat("The pilot measures temporal link availability. Realized feeding, rewiring, and whole-web connectance remain unestimated.\n")
  cat("Regional detections do not establish local co-occurrence, prey size, or interaction strength.\n")
  cat("The short period follows the 2009–2013 coverage in the local zooplankton record.\n")
  cat("The scope sensitivity retains estuary diet studies and excludes pooled coast records and the enclosure study.\n\n")
  print(do.call(rbind, summary_rows), row.names = FALSE, digits = 3)
  a <- results$short_matched_four$documented$link_turnover$sorensen
  b <- results$short_matched_five$documented$link_turnover$sorensen
  paired <- is.finite(a) & is.finite(b)
  cat(sprintf("\nMatched zooplankton contrast: %d jointly informative pairs; %d changed Sørensen values; median paired change %.3f.\n",
              sum(paired), sum(abs(a[paired] - b[paired]) > 1e-12), median_or_na(b[paired] - a[paired])))

  cat("\nInventory, including evidence without an exact monitoring match\n")
  for (i in seq_len(nrow(links))) {
    e <- links[i, ]
    cat(sprintf("%s -> %s [%s, %s]\n  %s %s\n", e$from, e$to, e$scope,
      if (e$matched) "matched" else "unmatched", e$note, e$source))
  }
  cat("\nPartial coverage by documented link block\n")
  for (p in c("long_partial", "short_partial")) {
    cat("\n", p, "\n", sep = "")
    x <- results[[p]]$documented
    block <- x$group_coverage
    block$informative_pairs <- vapply(x$block_turnover, function(y) sum(!is.na(y$sorensen)), integer(1))
    block$median_turnover <- vapply(x$block_turnover, function(y) median_or_na(y$sorensen), numeric(1))
    print(block[block$catalogued > 0, ], row.names = FALSE, digits = 3)
    missing_groups <- setdiff(panels[[p]]$groups, unique(c(x$edges$resource_group, x$edges$consumer_group)))
    cat("Groups without a matched feeding link:", paste(missing_groups, collapse = ", "), "\n")
  }

  cat("\nBenthos as prey | independent shape, mobility and living-habit traits\n")
  cat("FDis uses equal prey weights and requires two detected prey species with traits.\n")
  cat("Centroid shifts use trait-matched available prey, conditional on consumer detection at both dates.\n")
  cat("Reviewed consumer-specific prey pools are required for standardized over/underdispersion.\n")
  cat("Taxa with a zero or missing affinity block or conflicting profiles were omitted from the trait calculations.\n")
  for (p in c("long_partial", "short_partial")) {
    cat("\n", p, "\n", sep = "")
    for (id in names(results[[p]]$documented$benthic_traits)) {
      x <- results[[p]]$documented$benthic_traits[[id]]
      cat(sprintf("%s: traits for %d/%d prey; %d FDis months (median %.3f); %d annual trait pairs (median shift %.3f); %d SES months.\n",
        id, x$trait_matched_prey, x$documented_benthic_prey, sum(is.finite(x$monthly$fdis)),
        median_or_na(x$monthly$fdis), sum(is.finite(x$annual$centroid_shift)),
        median_or_na(x$annual$centroid_shift), sum(is.finite(x$monthly$ses))))
    }
  }
  cat("\nMonthly and yearly degree metrics are in the RDS. Annual generality and vulnerability changes use\n")
  cat("the same observable partners on both dates and require detection of the focal taxon at both dates.\n")
})
writeLines(report, file.path(pilot, "temporal-food-web-results.txt"))
writeLines(report)
