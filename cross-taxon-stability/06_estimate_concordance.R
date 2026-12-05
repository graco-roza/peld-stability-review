cases <- read_local("matching-cases")
min_obs <- 30L
min_years <- 5L
rank_adjusted <- function(x, y, month) safe_cor(adjust(x, month), adjust(y, month))
dep <- function(x, d, interval) {
  by_month <- data.table(month_id = d$month_id, x = x)[, .(x = mean(x)), by = month_id]
  j <- match(by_month$month_id - interval, by_month$month_id)
  sel <- !is.na(j)
  safe_cor(by_month$x[sel], by_month$x[j[sel]])
}
pool_complete <- function(d, xcol, ycol) {
  if (!nrow(d) || !all(c(xcol,ycol) %in% names(d))) return(data.table())
  ini <- d[is.finite(get(xcol)) & is.finite(get(ycol))]
  if (nrow(ini)) ini[, `:=`(x = get(xcol), y = get(ycol))]
  ini
}
support_state <- function(n, years, minimum = 30L) {
  if (n >= minimum && years >= min_years) "eligible"
  else if (n >= 6L && years >= 3L) "exploratory"
  else "unsupported"
}
test_rank <- function(d, interval, block = 2L, reps = 399L, minimum = 30L) {
  n <- length(unique(d$month_id))
  years <- length(unique(d$year))
  status <- support_state(n, years, minimum)
  t <- data.table(n_rows = nrow(d), distinct_months = n, years = years, station_pairs = length(unique(d$site_pair)),
    temporal_lag_a = NA_real_, temporal_lag_b = NA_real_, raw = NA_real_, adjusted = NA_real_,
    low = NA_real_, high = NA_real_, detrended = NA_real_, boot_valid = 0L, support = status)
  if (status == "unsupported") return(t)
  r <- rank_adjusted(d$x, d$y, d$month)
  t[, `:=`(raw = safe_cor(d$x, d$y), adjusted = r,
     detrended = safe_cor(adjust(d$x, d$month, d$month_id), adjust(d$y, d$month, d$month_id)),
     temporal_lag_a = dep(d$x, d, interval), temporal_lag_b = dep(d$y, d, interval))]
  if (!is.finite(r)) { t[, support := "constant series or season-adjusted residual"]; return(t) }
  b <- vapply(year_draws(d$year, block, reps), function(i) rank_adjusted(d$x[i], d$y[i], d$month[i]), numeric(1L))
  bounds <- ci(b)
  t[, `:=`(low = bounds[1L], high = bounds[2L], boot_valid = sum(is.finite(b)))]
  t
}

temporal_null <- function(case, metric, observed, minimum = 30L, reps = 999L) {
  fail <- function(reason, n = 0L) list(p = NA_real_, n = n, reason = reason, draws = numeric())
  if (!is.finite(observed)) return(fail("Unsupported or constant observed series"))
  if ("site_pair" %in% names(case$a)) {
    a <- case$a[is.finite(get(metric)), .(site_pair, month_id, month, year, x = get(metric))]
    b <- case$b[is.finite(get(metric)), .(site_pair, month_id, month, year, y = get(metric))]
  } else return(fail("Missing station crosswalk"))
  if (!nrow(a) || !nrow(b)) return(fail("No finite input series"))
  first <- max(min(a$year), min(b$year))
  last <- min(max(a$year), max(b$year))
  if (last - first + 1L < min_years) return(fail("Fewer than five shared candidate years"))
  years <- seq.int(first, last)
  a <- a[year %in% years]; b <- b[year %in% years]
  if (sum(!years %in% b$year) > .25 * length(years)) return(fail("Too many entirely missing years for block null"))
  if (!nrow(a) || !nrow(b)) return(fail("No finite overlap"))
  # Permute contiguous two-year blocks, leaving within-block month and station
  # order untouched. Sample both block origins. A terminal singleton stays fixed
  # whenever a full block would shift it into another block's interior.
  orders <- list()
  for (offset in 0:1) {
    interior <- seq.int(1L + offset, length(years))
    size <- length(interior) - length(interior) %% 2L
    middle <- interior[seq_len(size)]
    fixed <- setdiff(seq_along(years), middle)
    blocks <- split(middle, rep(seq_len(size / 2L), each = 2L))
    if (length(blocks) < 2L) next
    draws <- replicate(reps, {
      to <- seq_along(years)
      to[middle] <- unlist(blocks[sample.int(length(blocks))], use.names = FALSE)
      stopifnot(all(to[fixed] == fixed))
      to
    }, simplify = FALSE)
    orders <- c(orders, draws)
  }
  orders <- unique(orders)
  orders <- Filter(function(j) !all(j == seq_along(years)), orders)
  orders <- head(orders, reps)
  if (!length(orders)) return(fail("No exchangeable blocks"))
  index_b <- match(b$year, years)
  slot_a <- paste(a$site_pair, a$month_id)
  value <- vapply(orders, function(order) {
    shifted <- years[order[index_b]]
    slot_b <- paste(b$site_pair, shifted * 12L + b$month - 1L)
    idx <- match(slot_a, slot_b)
    keep <- which(!is.na(idx))
    if (uniqueN(a$month_id[keep]) < minimum || uniqueN(a$year[keep]) < min_years) return(NA_real_)
    rank_adjusted(a$x[keep], b$y[idx[keep]], a$month[keep])
  }, numeric(1L))
  value <- value[is.finite(value)]
  # With fewer than 19 accepted distinct permutations, precision cannot resolve 0.05.
  if (length(value) < 19L) return(list(p = NA_real_, n = length(value),
    reason = "Fewer than 19 distinct block permutations retained support", draws = value))
  list(p = (1 + sum(abs(value) >= abs(observed) - 1e-12)) / (length(value) + 1),
       n = length(value), reason = "Two-year block permutation", draws = value)
}

samples <- list()
cross <- list()
null_store <- list()
within <- list()
delta <- list()
observations <- read_local("instability-complete-schema")
specs <- do.call(rbind, combn(group_order, 2L, simplify = FALSE))
for (i in seq_len(nrow(specs))) {
  ga <- specs[i,1]; gb <- specs[i,2]
  for (which_scope in c("station_fixed", "regional_fixed")) {
    key <- paste(ga, gb, which_scope, "species", "12", sep = "/")
    case <- cases[[key]]
    z <- if (is.null(case)) data.table() else case$matched
    for (mt in core_metrics) {
      d <- pool_complete(z, paste0(mt, "_a"), paste0(mt, "_b"))
      obj <- test_rank(d, 12L)
      null <- if (obj$support == "eligible") temporal_null(case, mt, obj$adjusted) else
        list(p = NA_real_, n = 0L, reason = "Primary temporal support rule unmet", draws = numeric())
      cross[[length(cross)+1L]] <- cbind(data.table(group_a = ga, group_b = gb, scope = which_scope, metric = mt),
        obj, data.table(null_p = null$p, valid_null = null$n, null_status = null$reason))
      if (length(null$draws)) null_store[[paste(key, mt)]] <- null$draws
    }
    for (mt in c("functional_feeding", "aggregate")) {
      tax <- if (mt == "functional_feeding") "matched_taxonomic_feeding" else "taxonomic"
      fields <- paste0(rep(c(mt, tax), each = 2), rep(c("_a", "_b"), 2))
      d <- if (nrow(z)) z[Reduce("&", lapply(z[, ..fields], is.finite))] else data.table()
      size <- length(unique(d$month_id))
      yrs <- length(unique(d$year))
      support <- support_state(size, yrs)
      delta_fun <- function(i) {
        f <- function(n) rank_adjusted(d[[fields[n]]][i], d[[fields[n+1L]]][i], d$month[i])
        b <- f(1)
        a <- f(3)
        c(dimension = b, matched_taxonomic = a, delta = b-a)
      }
      stats <- rep(NA_real_, 3L)
      bound <- c(NA_real_, NA_real_)
      if (support != "unsupported") {
        stats <- delta_fun(seq_len(nrow(d)))
        b <- vapply(year_draws(d$year), function(j) delta_fun(j)[3], numeric(1))
        bound <- ci(b)
      }
      delta[[length(delta)+1L]] <- data.table(group_a = ga, group_b = gb, scope = which_scope, metric = mt,
         distinct_months = size, years = yrs, station_pairs = length(unique(d$site_pair)),
         dimension_rho = stats[1], matched_taxonomic_rho = stats[2], difference = stats[3],
         low = bound[1], high = bound[2], support)
    }
  }
}

dim_pairs <- combn(c("richness","taxonomic","nestedness","quantitative","aggregate","functional_feeding","ses_feeding"), 2,
                   simplify = FALSE)
for (g in group_order) {
  scope <- observations[group == g & resolution == "species" & lag == 12L & (group != "fish" | station != "MARAMBAIA")]
  for (prot in unique(scope$protocol)) {
    z <- copy(scope[protocol == prot])
    z[, site_pair := station]
    for (dims in dim_pairs) {
      d <- pool_complete(z, dims[1], dims[2])
      t <- test_rank(d, 12L)
      within[[length(within)+1L]] <- cbind(data.table(group = g, protocol = prot, metric_a = dims[1],
        metric_b = dims[2], mathematically_related = all(c("richness","nestedness") %in% dims) ||
          all(c("taxonomic","nestedness") %in% dims)), t)
    }
  }
}
concordance <- rbindlist(cross)
concordance[, q_BH := p.adjust(null_p, "BH"), by = .(scope, metric)]
emit(concordance, "cross-taxon-concordance")
emit(rbindlist(within), "cross-dimensional-within-group")
emit(rbindlist(delta), "cross-dimensional-delta")
save_local(concordance, "concordance-models")
save_local(null_store, "temporal-null-draws")
