records <- read_local("biological-records")
environment <- read_local("environment-events")
panel_records <- records[!is.na(group) & !(group == "zoo" & life_stage %chin% c("larvae", "egg"))]
scale_c <- c(phyto = 1000, zoo = 1, fish = 1, shrimp = 1)
emit(data.table(group = names(scale_c), c = as.numeric(scale_c),
  unit = c("cells/L", "ind./m³", "ind./haul", "ind./haul"),
  meaning = c("one cell per mL", "one organism per cubic metre", "one individual per haul", "one individual per haul"),
  sensitivity_multipliers = "0.5;2"), "abundance-scales")

# Knowns include published exhaustive quantitative taxon lists, explicit zeroes
# and positive measurements. An unresolved taxon masks related missing entries.
event_object <- function(d, resolution) {
  meta <- unique(d[, .(id, group, protocol, station, date, latitude, longitude, habitat)])
  meta[, `:=`(month_id = month_index(date), month = as.integer(format(date, "%m")), year = as.integer(format(date, "%Y")))]
  setorder(meta, date, station, id)
  group <- meta$group[1]
  pos <- d$status == "present"
  tax <- if (resolution == "species") d$accepted else
    fifelse(d$rank %chin% c("species", "subspecies", "genus"), d$genus_name, NA_character_)
  assigned <- !is.na(tax) & nzchar(tax)
  taxa <- sort(unique(tax[assigned & pos]))
  if (!length(taxa)) return(NULL)
  d[, label := tax]
  event_rows <- match(d$id, meta$id)
  tx <- match(tax, taxa)
  X <- Q <- matrix(0, nrow(meta), length(taxa), dimnames = list(meta$id, taxa))
  # A species row without a usable quantity stays unknown for the quantitative matrix.
  a <- d[!is.na(label) & label %chin% taxa, .(present = as.integer(any(status == "present")),
      amount = if (!any(status == "present")) 0 else if (any(!is.finite(standard[status == "present"]))) NA_real_
      else sum(standard[status == "present"])), by = .(id, label)]
  at <- cbind(match(a$id, meta$id), match(a$label, taxa))
  X[at] <- a$present
  Q[at] <- a$amount
  lookup <- d[!is.na(label) & label %chin% taxa, .(label, genus_name, family, order, class)]
  lineage <- lookup[!is.na(family), .SD[1], by = label]
  lineage <- lineage[match(taxa, label)]
  # Genus/family/order ambiguity is carried into pair distances. Taxonomic
  # higher-rank observations are never counted as species or forced into a genus.
  unknown <- d[status == "present" & is.na(label) & rank %chin% c("genus", "family", "order")]
  if (nrow(unknown)) for (i in seq_len(nrow(unknown))) {
    row <- match(unknown$id[i], meta$id)
    field <- if (unknown$rank[i] == "genus") "genus_name" else unknown$rank[i]
    value <- coalesce_string(unknown[[field]][i], unknown$original_name[i])
    uncertain <- which(lineage[[field]] == value & X[row, ] == 0)
    X[row, uncertain] <- Q[row, uncertain] <- NA_real_
  }
  m <- d[, .(aggregate_abundance = if (!any(status == "present")) {
    if (all(status == "absent") && all(is.finite(standard))) 0 else NA_real_
  } else if (any(!is.finite(standard[status == "present"]))) NA_real_
  else sum(standard[status == "present"]),
  positive_records = sum(status == "present"), absent_records = sum(status == "absent")),
  by = id]
  m <- m[match(meta$id, id)]
  meta[, `:=`(richness = rowSums(X > 0, na.rm = TRUE), aggregate_abundance = m$aggregate_abundance,
              non_detection_supported = m$positive_records == 0L & m$absent_records > 0L)]
  meta[!non_detection_supported & richness == 0, richness := NA_real_]
  idx <- match(meta$id, environment$id)
  for (v in c("salinity", "temperature", "rain_mm", paste0("salinity_", c(7,30,90)),
              paste0("temperature_", c(7,30,90)), paste0("discharge_", c(7,30,90)))) {
    meta[, (v) := environment[[v]][idx]]
  }
  meta[, chlorophyll := records$chlorophyll[match(id, records$id)]]
  # Eggs and larvae, and benthos with unresolved published units, enter occurrence only.
  if (!group %chin% names(scale_c)) meta[, aggregate_abundance := NA_real_]
  if (group == "shrimp") meta[, richness := NA_real_]
  relative <- Q / rowSums(Q, na.rm = FALSE)
  relative[!is.finite(relative)] <- NA_real_
  list(meta = meta, occurrence = X, abundance = Q, relative = relative, lineage = lineage,
       resolution = resolution)
}

pool_months <- function(obj) {
  a <- copy(obj$meta)
  a[, ix := .I]
  groups <- a[, .(ix = list(ix)), by = .(station, month_id)]
  ids <- groups$ix
  chosen <- vapply(ids, function(z) z[1], integer(1))
  a <- a[chosen]
  a[, survey_n := lengths(ids)]
  a[, source_event_ids := vapply(ids, function(z) paste(obj$meta$id[z], collapse = ";"), character(1))]
  a[, source_survey_dates := vapply(ids, function(z) paste(obj$meta$date[z], collapse = ";"), character(1))]
  numeric_fields <- intersect(c("richness", "aggregate_abundance", "chlorophyll", "salinity", "temperature", "rain_mm",
                               grep("^(salinity|temperature|discharge)_", names(a), value = TRUE)), names(a))
  for (v in numeric_fields) a[, (v) := vapply(ids, function(z) finite_mean(obj$meta[[v]][z]), numeric(1L))]
  a[, non_detection_supported := vapply(ids, function(z) all(obj$meta$non_detection_supported[z]), logical(1L))]
  merge_values <- function(x, incidence) {
    values <- vapply(ids, function(z) {
      if (length(z) == 1L) return(x[z, ])
      y <- x[z, , drop = FALSE]
      if (incidence) {
        v <- as.numeric(colSums(y > 0, na.rm = TRUE) > 0)
        v[v == 0 & colSums(is.na(y)) > 0] <- NA_real_
        return(v)
      }
      out <- colMeans(y)
      out[is.nan(out)] <- NA_real_
      out
    }, numeric(ncol(x)), USE.NAMES = FALSE)
    t(matrix(values, nrow = ncol(x), ncol = length(ids)))
  }
  X <- merge_values(obj$occurrence, TRUE)
  Q <- merge_values(obj$abundance, FALSE)
  dimnames(X) <- dimnames(Q) <- list(a$id, colnames(obj$occurrence))
  list(meta = a, occurrence = X, abundance = Q)
}

pair_indices <- function(d, lag) {
  previous <- match(paste(d$station, d$month_id - lag), paste(d$station, d$month_id))
  j <- which(!is.na(previous))
  cbind(first = previous[j], second = j)
}
partition <- function(A, B, allow_empty = rep(FALSE, nrow(A))) {
  both <- !is.na(A) & !is.na(B)
  A[!both] <- B[!both] <- 0L
  shared <- rowSums(A * B)
  gone <- rowSums(A) - shared
  gained <- rowSums(B) - shared
  small <- pmin(gone, gained)
  total <- 2 * shared + gone + gained
  one_empty <- (rowSums(A) == 0) != (rowSums(B) == 0)
  valid <- total > 0 & (!one_empty | allow_empty)
  sorensen <- ifelse(valid, (gone + gained) / total, NA_real_)
  replacement <- ifelse(valid, ifelse(shared + small > 0, small / (shared + small), 0), NA_real_)
  data.table(taxonomic = sorensen, replacement, nestedness = pmax(0, sorensen - replacement),
    empty_comparison = fifelse(total == 0, "double empty", fifelse(one_empty,
      fifelse(allow_empty, "one empty verified", "one empty unresolved"), "neither empty")),
    comparable_taxa = rowSums(both))
}
# Verify the implemented decomposition against betapart on nonempty fixtures.
fixture <- rbind(c(1,1,1,0,0), c(1,0,0,1,0), c(1,1,0,0,0))
target <- betapart::beta.pair(fixture, index.family = "sorensen")
known <- partition(fixture[c(1,1,2),], fixture[c(2,3,3),])
stopifnot(isTRUE(all.equal(known$taxonomic, as.vector(target$beta.sor))),
          isTRUE(all.equal(known$replacement, as.vector(target$beta.sim))))

bray <- function(A, B, type, allow_empty) {
  known <- !is.na(A) & !is.na(B)
  A[!known] <- B[!known] <- 0
  absolute_a <- rowSums(A)
  absolute_b <- rowSums(B)
  good <- absolute_a + absolute_b > 0 & ((absolute_a > 0 & absolute_b > 0) | allow_empty)
  if (type == "sqrt") { A <- sqrt(A); B <- sqrt(B) }
  if (type == "relative") {
    good <- good & absolute_a > 0 & absolute_b > 0
    A <- A / pmax(absolute_a, .Machine$double.eps)
    B <- B / pmax(absolute_b, .Machine$double.eps)
  }
  ifelse(good, rowSums(abs(A - B)) / rowSums(A + B), NA_real_)
}

instability_pairs <- function(obj, pairs, lag, group, protocol) {
  d <- obj$meta
  f <- pairs[, 1L]
  t <- pairs[, 2L]
  verified <- (d$non_detection_supported[f] & d$richness[f] == 0) |
              (d$non_detection_supported[t] & d$richness[t] == 0)
  verified[is.na(verified)] <- FALSE
  a <- partition(obj$occurrence[f, , drop = FALSE], obj$occurrence[t, , drop = FALSE], verified)
  result <- cbind(data.table(group = group, protocol = protocol, lag = lag,
    station = d$station[t], date = d$date[t], first_date = d$date[f], month = d$month[t],
    first_contributing_dates = d$source_survey_dates[f], second_contributing_dates = d$source_survey_dates[t],
    year = d$year[t], month_id = d$month_id[t], i = f, j = t,
    richness = abs(d$richness[t] - d$richness[f]) / ave(d$richness, d$station, FUN = finite_mean)[t]), a)
  if (group %chin% names(scale_c) && group != "shrimp") {
    x <- obj$abundance[f, , drop = FALSE]
    y <- obj$abundance[t, , drop = FALSE]
    result[, `:=`(quantitative = bray(x, y, "sqrt", verified),
                  bray_raw = bray(x, y, "raw", verified), bray_relative = bray(x, y, "relative", verified))]
  }
  if (group %chin% names(scale_c)) for (c_mul in c(.5, 1, 2)) {
    col <- if (c_mul == 1) "aggregate" else if (c_mul < 1) "aggregate_half_c" else "aggregate_double_c"
    c <- scale_c[[group]] * c_mul
    result[, (col) := abs(log1p(d$aggregate_abundance[t] / c) - log1p(d$aggregate_abundance[f] / c))]
  }
  if (group == "phyto") result[, chlorophyll_proxy := abs(log1p(d$chlorophyll[t]) - log1p(d$chlorophyll[f]))]
  fields <- c("salinity", "temperature", "rain_mm", grep("^(salinity|temperature|discharge)_", names(d), value = TRUE))
  for (v in fields) {
    x <- d[[v]]
    if (v == "rain_mm" || startsWith(v, "discharge_")) x <- log1p(x)
    result[, (paste0("signed_", v)) := x[t] - x[f]]
    result[, (paste0("difference_", v)) := abs(x[t] - x[f])]
  }
  if (group == "shrimp") result[, c("taxonomic", "replacement", "nestedness") := NA_real_]
  result
}

protocols <- unique(panel_records[, .(group, protocol)])
protocols <- protocols[group != "eggs"]
panels <- list()
pair_tables <- list()
event_cv <- list()
cv_stats <- function(v, s) {
  m <- finite_mean(v)
  if (!is.finite(m) || m <= 0 || length(v) < 3L) return(c(raw = NA_real_, seasonal = NA_real_))
  dd <- length(v) - length(unique(s))
  c(raw = sd(v) / m, seasonal = if (dd > 0) sqrt(sum(adjust(v, s)^2) / dd) / m else NA_real_)
}
for (k in seq_len(nrow(protocols))) {
  group <- protocols$group[k]
  p <- protocols$protocol[k]
  key <- paste(group, p, sep = "/")
  d <- panel_records[group == protocols$group[k] & protocol == p]
  for (resolution in c("species", "genus")) {
    obj <- event_object(copy(d), resolution)
    if (is.null(obj)) next
    monthly <- pool_months(obj)
    panel_key <- paste(key, resolution, sep = "/")
    panels[[panel_key]] <- list(events = obj, monthly = monthly)
    for (lag in if (group == "benthos") 12L else c(12L, 1L)) {
      pairs <- pair_indices(monthly$meta, lag)
      if (!nrow(pairs)) next
      z <- instability_pairs(monthly, pairs, lag, group, p)
      z[, `:=`(panel_key = panel_key, resolution = resolution)]
      pair_tables[[paste(panel_key, lag)]] <- z
    }
    if (resolution != "species") next
    m <- obj$meta
    for (v in c("richness", "aggregate_abundance", if (group == "phyto") "chlorophyll")) {
      for (site in unique(m$station)) {
        x <- m[station == site & is.finite(get(v))]
        if (nrow(x) < 4L) next
        stat <- cv_stats(x[[v]], x$month)
        site_result <- rbindlist(lapply(c(1L, 2L, 3L), function(b) {
          draws <- year_draws(x$year, b)
          values <- vapply(draws, function(i) cv_stats(x[[v]][i], x$month[i]), c(raw = 0, seasonal = 0))
          data.table(group, protocol = p, station = site, metric = v, n_events = nrow(x),
            years = uniqueN(x$year), block = b, raw = stat[1], raw_low = ci(values[1, ])[1],
            raw_high = ci(values[1, ])[2], adjusted = stat[2],
            adjusted_low = ci(values[2, ])[1], adjusted_high = ci(values[2, ])[2])
        }))
        event_cv[[length(event_cv)+1L]] <- site_result
      }
    }
  }
}
stability <- rbindlist(pair_tables, fill = TRUE)
save_local(panels, "station-matrices")
save_local(stability, "instability-pre-functional")
emit(rbindlist(event_cv), "station-cv")
emit(stability[, .N, by = .(group, protocol, lag, resolution, empty_comparison)], "empty-comparison-audit")
