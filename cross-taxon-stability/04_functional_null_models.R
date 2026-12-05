panels <- read_local("station-matrices")
stability <- read_local("instability-pre-functional")
src <- read_local("trait-source")

# Trait source definitions fixed before any response estimates.
trait_categories <- function(x) {
  x <- as.character(x)
  good <- !is.na(x) & nzchar(trimws(x)) & !grepl("unknown|indeterminado|^N/A$|^NA$",
                                                 x, ignore.case = TRUE)
  x[!good] <- NA_character_
  x
}
one_hot <- function(x, id) {
  known <- !is.na(x) & !is.na(id)
  x <- x[known]
  id <- id[known]
  z <- unique(data.table(id, x))
  conflict <- z[, .N, by = id][N > 1, id]
  z <- z[!id %chin% conflict]
  if (!nrow(z)) return(NULL)
  out <- outer(z$x, sort(unique(z$x)), "==") * 1
  rownames(out) <- z$id
  out
}
fuzzy <- function(x, id) {
  if (is.null(x)) return(NULL)
  z <- unique(data.table(id = id, as.data.table(x)))
  dup <- z[, .N, by = id][N > 1, id]
  z <- z[!id %chin% dup & !is.na(id)]
  m <- as.matrix(z[, -"id"])
  rownames(m) <- z$id
  good <- rowSums(is.finite(m) & m >= 0) == ncol(m) & rowSums(m, na.rm = TRUE) > 0
  m <- m[good, , drop = FALSE]
  if (!nrow(m)) return(NULL)
  m / rowSums(m)
}
curated <- src$tracos
fish_data <- src$originais$peixes
benthic <- src$originais$macrofauna_bentonica
larval <- as.data.table(src$originais$ictioplancton)
larval <- larval[tolower(Functional_unit) == "larva" & tolower(Occurrence) == "present"]
profiles <- list(
  phyto = list(feeding = one_hot(trait_categories(curated$fitoplancton$modo_trofico), rownames(curated$fitoplancton))),
  zoo = list(feeding = fuzzy(curated$zooplancton, rownames(curated$zooplancton))),
  larvae = list(feeding = one_hot(trait_categories(larval$Resource_acquisition), larval$Spp)),
  benthos = list(feeding = fuzzy(curated$macrofauna_bentonica, rownames(curated$macrofauna_bentonica)),
    mobility = fuzzy(benthic[c("Limitada", "Semi-móvel", "Móvel")], benthic$Species),
    size = fuzzy(benthic[c("0 – 2 cm", "2 – 10 cm", "10 + cm")], benthic$Species)),
  fish = list(feeding = one_hot(trait_categories(curated$peixes$Feed_mode), rownames(curated$peixes)),
              habitat = one_hot(trait_categories(fish_data$Habitat), fish_data$Species))
)
profile_distance <- function(difference, profile) {
  result <- rowSums(abs(difference %*% profile)) / 2
  result[result < 1e-12] <- 0
  result
}

make_permutations <- function(H, lineage, reps = 999L) {
  n <- nrow(H)
  global <- matrix(replicate(reps, sample.int(n)), nrow = n, ncol = reps)
  groups <- split(seq_len(n), lineage)
  varying <- Filter(function(j) length(j) > 1L, groups)
  restricted <- matrix(rep(seq_len(n), reps), nrow = n, ncol = reps)
  for (idx in varying) restricted[idx, ] <- replicate(reps, sample(idx))
  list(global = global, lineage = restricted, movable = sum(lengths(varying)))
}

result <- list()
diag <- list()
distributions <- list()
summaries <- list()
for (g in names(profiles)) {
  group_keys <- grep(paste0("^", g, "/.*/species$"), names(panels), value = TRUE)
  if (!length(group_keys)) next
  species <- unique(unlist(lapply(panels[group_keys], function(p) colnames(p$monthly$occurrence))))
  lineage <- unique(rbindlist(lapply(panels[group_keys], function(p) p$events$lineage), fill = TRUE), by = "label")
  for (trait in names(profiles[[g]])) {
    H <- profiles[[g]][[trait]]
    if (is.null(H)) next
    H <- H[rownames(H) %chin% species, , drop = FALSE]
    if (!nrow(H)) next
    stopifnot(all(abs(rowSums(H) - 1) < 1e-10))
    # Define a species' lineage consistently across all sites and protocols.
    major <- lineage$order[match(rownames(H), lineage$label)]
    missing_lineage <- is.na(major)
    major[missing_lineage] <- paste0("unclassified_", seq_len(sum(missing_lineage)))
    shuffles <- make_permutations(H, major)
    for (key in group_keys) {
      panel <- panels[[key]]$monthly
      a <- stability[panel_key == key]
      if (!nrow(a)) next
      taxonomy_order <- colnames(panel$occurrence)
      map <- match(rownames(H), taxonomy_order)
      available <- which(!is.na(map))
      if (!length(available)) next
      for (basis in c("occurrence", "abundance")) {
        if (basis == "abundance" && !g %chin% c("phyto", "zoo", "fish")) next
        mx <- if (basis == "occurrence") panel$occurrence else panel$abundance
        before <- mx[a$i, map[available], drop = FALSE]
        after <- mx[a$j, map[available], drop = FALSE]
        joint <- !is.na(before) & !is.na(after)
        before[!joint] <- after[!joint] <- 0
        A <- panel$occurrence[a$i, map[available], drop = FALSE]
        B <- panel$occurrence[a$j, map[available], drop = FALSE]
        A[!joint] <- B[!joint] <- 0L
        richness_before <- panel$meta$richness[a$i]
        richness_after <- panel$meta$richness[a$j]
        coverage_taxa <- pmin(rowSums(A, na.rm = TRUE) / richness_before, rowSums(B, na.rm = TRUE) / richness_after)
        coverage_amount <- if (basis == "abundance") pmin(
          rowSums(before) / panel$meta$aggregate_abundance[a$i],
          rowSums(after) / panel$meta$aggregate_abundance[a$j]) else rep(1, nrow(a))
        coverage <- pmin(coverage_taxa, coverage_amount)
        row_before <- rowSums(before)
        row_after <- rowSums(after)
        okay <- which(is.finite(coverage) & coverage >= .60 & row_before > 0 & row_after > 0)
        diag[[length(diag)+1L]] <- data.table(group = g, protocol = a$protocol[1], trait, basis,
          lag = c(1L,12L), available_profiles = nrow(H), varying_profiles = uniqueN(as.data.table(H)),
          total_comparisons = vapply(c(1L,12L), function(l) sum(a$lag == l), integer(1L)),
          median_species_coverage = vapply(c(1L,12L), function(l) finite_median(coverage_taxa[a$lag == l]), numeric(1L)),
          paired_60 = vapply(c(1L,12L), function(l) sum(a$lag[okay] == l), integer(1L)),
          paired_70 = vapply(c(1L,12L), function(l) sum(a$lag[okay] == l & coverage[okay] >= .70), integer(1L)),
          paired_80 = vapply(c(1L,12L), function(l) sum(a$lag[okay] == l & coverage[okay] >= .80), integer(1L)))
        if (!length(okay)) next
        D <- matrix(0, length(okay), nrow(H))
        D[, available] <- before[okay, , drop = FALSE] / row_before[okay] - after[okay, , drop = FALSE] / row_after[okay]
        observed <- profile_distance(D, H)
        ps <- partition(A[okay, , drop = FALSE], B[okay, , drop = FALSE])
        z <- a[okay, .(panel_key, group, protocol, station, date, first_date, lag, year, month, month_id)]
        z[, `:=`(trait = trait, basis = basis, coverage = coverage[okay], coverage_species = coverage_taxa[okay],
          coverage_abundance = if (basis == "abundance") coverage_amount[okay] else NA_real_,
          functional = observed, matched_taxonomic = ps$taxonomic,
          matched_quantitative = if (basis == "abundance")
            bray(before[okay, , drop = FALSE], after[okay, , drop = FALSE], "sqrt", rep(FALSE, length(okay))) else NA_real_)]
        draws <- list()
        for (scheme in c("global", "lineage")) {
          permutations <- shuffles[[scheme]]
          dn <- vapply(seq_len(ncol(permutations)), function(j) profile_distance(D, H[permutations[, j], , drop = FALSE]),
                       numeric(nrow(D)))
          if (is.null(dim(dn))) dn <- matrix(dn, nrow = nrow(D))
          mean_null <- rowMeans(dn)
          std <- sqrt(rowSums((dn - mean_null)^2) / (ncol(dn) - 1))
          ses <- ifelse(std > 1e-12, (observed - mean_null) / std, NA_real_)
          z[, (paste0("ses_", scheme)) := ses]
          z[, (paste0("null_mean_", scheme)) := mean_null]
          z[, (paste0("null_sd_", scheme)) := std]
          draws[[scheme]] <- dn
          i <- which(z$coverage >= .70 & z$lag == 12L)
          if (length(i)) distributions[[length(distributions)+1L]] <- data.table(group = g, protocol = a$protocol[1],
              trait, basis, scheme, replicate = seq_len(ncol(dn)), matched = length(i),
              mean_null_distance = colMeans(dn[i, , drop = FALSE]), mean_observed_distance = mean(observed[i]),
              lineage_movable = shuffles$movable)
        }
        result[[length(result)+1L]] <- z
      }
    }
  }
}
functional <- rbindlist(result, fill = TRUE)
save_local(functional, "functional-pairs")
emit(rbindlist(diag), "trait-coverage")
emit(rbindlist(distributions), "functional-null-distributions")
functional_summaries <- rbindlist(lapply(c(.60, .70, .80), function(threshold) {
  functional[coverage >= threshold, {
    draws <- year_draws(year, 2L)
    summary_metric <- function(v) {
      b <- vapply(draws, function(i) finite_mean(v[i]), numeric(1))
      bounds <- if (uniqueN(year[is.finite(v)]) >= 3L) ci(b) else c(NA_real_, NA_real_)
      c(estimate = finite_mean(v), lower = bounds[1], upper = bounds[2], n = sum(is.finite(v)))
    }
    out <- rbind(summary_metric(functional), summary_metric(matched_taxonomic),
                 summary_metric(matched_quantitative), summary_metric(ses_global), summary_metric(ses_lineage))
    data.table(threshold, metric = c("functional","annotated_taxonomic","annotated_quantitative","ses_global","ses_lineage"),
               estimate = out[,1], lower = out[,2], upper = out[,3], n = out[,4], years = uniqueN(year), stations = uniqueN(station))
  }, by = .(group, protocol, trait, basis, lag)]
}))
emit(functional_summaries, "functional-summary")
# Keep the requested primary feeding occurrence estimate in the shared instability schema.
if (nrow(functional)) {
  f <- functional[trait == "feeding" & basis == "occurrence" & coverage >= .70]
  join_key <- c("panel_key","station","month_id","lag")
  stopifnot(!anyDuplicated(f, by = join_key))
  stability[f, on = join_key, `:=`(functional_feeding = i.functional,
    ses_feeding = i.ses_global, matched_taxonomic_feeding = i.matched_taxonomic)]
}
save_local(stability, "instability")
