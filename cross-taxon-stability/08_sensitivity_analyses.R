set.seed(2026)

cases <- read_local("matching-cases")
f <- read_local("functional-pairs")
z <- read_local("instability-complete-schema")
panels <- read_local("station-matrices")

cases_near <- function(case) {
  case$scope == "station_fixed" || case$scope == "regional_fixed" ||
  (case$scope == "station_unbalanced" && case$g1 == "larvae" && case$g2 == "fish")
}
bootstrap <- list()
for (key in names(cases)) {
  p <- cases[[key]]
  if (!cases_near(p)) next
  d <- p$matched
  main <- p$resolution == "species" && p$lag == 12L
  extras <- if (main) c("bray_raw","bray_relative","aggregate_half_c","aggregate_double_c") else character()
  targets <- if (p$resolution == "genus") c("richness","taxonomic","replacement","nestedness") else c(core_metrics, extras)
  for (mt in targets) {
    valid <- pool_complete(d, paste0(mt,"_a"), paste0(mt,"_b"))
    if (!nrow(valid)) next
    variants <- if (main && p$scope == "station_fixed" && mt %chin% core_metrics) c(1L, 2L, 3L) else 2L
    for (b in variants) {
      est <- test_rank(valid, p$lag, b, 199L)
      bootstrap[[length(bootstrap)+1L]] <- cbind(data.table(group_a = p$g1, group_b = p$g2,
          scope = p$scope, resolution = p$resolution, lag = p$lag, metric = mt, block_years = b), est)
    }
    if (main && p$scope == "station_fixed" && uniqueN(valid$site_pair) > 1L) {
      for (site in unique(valid$site_pair)) {
        est <- test_rank(valid[site_pair == site], p$lag, 2L, 199L)
        bootstrap[[length(bootstrap)+1L]] <- cbind(data.table(group_a = p$g1, group_b = p$g2,
          scope = paste0("single_station:", site), resolution = p$resolution, lag = p$lag, metric = mt, block_years = 2L), est)
      }
    }
  }
}
sens <- rbindlist(bootstrap)
if (nrow(sens)) for (n in c(20L, 40L)) {
  v <- paste0("support_at_", n)
  sens[, (v) := mapply(support_state, distinct_months, years, MoreArgs = list(minimum = n))]
}
emit(sens, "concordance-sensitivity")

trait_cross <- list()
for (key in names(cases)) {
  p <- cases[[key]]
  if (p$scope != "station_fixed" || p$resolution != "species" || p$lag != 12L) next
  for (cutoff in c(.60,.70,.80)) for (weighting in c("occurrence", "abundance")) {
    candidates <- f[trait == "feeding" & basis == weighting & coverage >= cutoff & lag == 12L]
    a <- candidates[p$a, on = c("panel_key","station","month_id","lag"), nomatch = NULL]
    b <- candidates[p$b, on = c("panel_key","station","month_id","lag"), nomatch = NULL]
    if (!nrow(a) || !nrow(b)) next
    x <- match_slots(a, b)
    for (metric in c("functional","ses_global","ses_lineage")) {
      d <- pool_complete(x, paste0(metric,"_a"), paste0(metric,"_b"))
      st <- test_rank(d, 12L, 2L, 199L)
      trait_cross[[length(trait_cross)+1L]] <- cbind(data.table(group_a = p$g1, group_b = p$g2,
        coverage = cutoff, basis = weighting, metric), st)
    }
  }
}
emit(rbindlist(trait_cross, fill = TRUE), "functional-concordance-sensitivity")

# Report event-scale CV and pair-scale dissimilarity separately, with stations
# weighted equally. Year-block draws preserve the observed cluster structure.
mag_stats <- function(d, vname, kind) {
  if (!nrow(d)) return(NA_real_)
  vals <- d[, .(v = if (kind == "cv") cv_stats(get(vname), month)["seasonal"] else mean(get(vname))),
            by = station]
  finite_mean(vals$v)
}
estimate_magnitude <- function(d, vname, kind, metric, context) {
  d <- d[is.finite(get(vname))]
  if (!nrow(d)) return(NULL)
  d <- copy(d)
  est <- mag_stats(d, vname, kind)
  boots <- if (uniqueN(d$year) >= 3L) vapply(year_draws(d$year, 2L, 399L),
    function(i) mag_stats(d[i], vname, kind), numeric(1L)) else numeric()
  bounds <- ci(boots)
  data.table(group = d$group[1], protocol = d$protocol[1], metric, context, estimate = est,
    low = bounds[1], high = bounds[2], n_rows = nrow(d),
    distinct_months = uniqueN(d$month_id), years = uniqueN(d$year), stations = uniqueN(d$station))
}
mag_rows <- list()
for (key in grep("/species$", names(panels), value = TRUE)) {
  m <- panels[[key]]$events$meta
  m <- m[!(group == "fish" & station == "MARAMBAIA")]
  pairs <- z[panel_key == key & lag == 12L & !(group == "fish" & station == "MARAMBAIA")]
  for (stat in c("richness", "aggregate_abundance", "chlorophyll")) {
    mag_rows[[length(mag_rows)+1L]] <- estimate_magnitude(m, stat, "cv", paste0(stat, "_cv"), "full")
    if (m$group[1] == "benthos" && stat == "richness") for (season in c(3L, 8L)) {
      mag_rows[[length(mag_rows)+1L]] <- estimate_magnitude(m[month == season], stat, "cv",
        "richness_cv", if (season == 3L) "March" else "August")
    }
  }
  for (mt in c("taxonomic", "quantitative", "functional_feeding", "ses_feeding")) {
    mag_rows[[length(mag_rows)+1L]] <- estimate_magnitude(pairs, mt, "mean", mt, "full")
    if (m$group[1] == "benthos") for (season in c(3L, 8L)) {
      mag_rows[[length(mag_rows)+1L]] <- estimate_magnitude(pairs[month == season], mt, "mean", mt,
        if (season == 3L) "March" else "August")
    }
  }
}
for (key in names(cases)) {
  p <- cases[[key]]
  if (p$scope != "station_fixed" || p$resolution != "species" || p$lag != 12L) next
  d <- p$matched
  for (mt in c("taxonomic","quantitative","functional_feeding","ses_feeding","aggregate")) {
    u <- pool_complete(d, paste0(mt,"_a"), paste0(mt,"_b"))
    if (!nrow(u)) next
    for (side in c("a","b")) {
      x <- u[, .(group = get(paste0("group_",side)), protocol = get(paste0("protocol_",side)),
        station = get(paste0("station_",side)), month_id, month, year,
        value = get(paste0(mt,"_",side)))]
      mag_rows[[length(mag_rows)+1L]] <- estimate_magnitude(x, "value", "mean", mt,
        paste0("matched ", p$g1, "–", p$g2))
    }
  }
  # CV uses the same sampling events from both sides of the matched annual
  # comparisons, deduplicating the event shared with a neighboring pair.
  for (v in c("richness", "aggregate_abundance")) {
    selected <- lapply(c("a","b"), function(side) {
      keys <- unique(rbind(
        d[, .(site_pair, station = get(paste0("station_",side)), month_id, protocol = get(paste0("protocol_",side)))],
        d[, .(site_pair, station = get(paste0("station_",side)), month_id = month_id - 12L, protocol = get(paste0("protocol_",side)))]
      ))
      group_code <- if (side == "a") p$g1 else p$g2
      meta <- rbindlist(lapply(panels[grep(paste0("^",group_code,"/.*/species$"),names(panels))], function(obj) obj$events$meta), fill = TRUE)
      meta <- meta[keys, on = c("station","month_id","protocol"), nomatch = NULL]
      meta[is.finite(get(v))]
    })
    # Deduplicate shared endpoints, then retain only the same supported sites
    # and calendar slots for both participants in a matched CV contrast.
    common_slots <- Reduce(function(a, b) merge(a,b,by=c("site_pair","month_id")),
                           lapply(selected, function(x) unique(x[, .(site_pair,month_id)])))
    if (!nrow(common_slots)) next
    for (m in selected) mag_rows[[length(mag_rows)+1L]] <- estimate_magnitude(
      m[common_slots, on=c("site_pair","month_id"), nomatch=NULL], v, "cv", paste0(v,"_cv"),
      paste0("matched ",p$g1,"–",p$g2))
  }
}
magnitude <- rbindlist(mag_rows, fill = TRUE)
emit(magnitude, "stability-magnitude")
emit(magnitude[group == "shrimp"], "pink-shrimp-population")

ungated <- read_local("unverified-regional-sources")
birds <- ungated$aves
emit(rbindlist(lapply(list(early = c("2007-01","2010-12"), late = c("2018-01","2026-03")), function(w) {
  m <- rownames(birds)[rownames(birds) >= w[1] & rownames(birds) <= w[2]]
  data.table(period_start = w[1], period_end = w[2], dated_months = length(m),
    observed_species = sum(colSums(birds[m, , drop = FALSE]) > 0),
    possible_annual_pairs = sum((month_index(as.IDate(paste0(m,"-01"))) - 12L) %in%
                                  month_index(as.IDate(paste0(m,"-01")))),
    status = "Occurrence stability unestimated; visit completion and checklist coverage unresolved")
})), "bird-period-support")

# Within-group trait-specific diagnostics retain the same event pairs and the
# same taxa used to compute each functional profile.
joined_functional <- z[f[coverage >= .70 & lag == 12L],
  on = .(panel_key, station, month_id, lag), nomatch = NULL]
joined_functional <- joined_functional[!(group == "fish" & station == "MARAMBAIA")]
joined_functional[, site_pair := station]
trait_within <- list()
specs <- unique(joined_functional[, .(group, protocol, trait, basis)])
for (i in seq_len(nrow(specs))) {
  spec <- specs[i]
  data <- joined_functional[spec, on = c("group","protocol","trait","basis"), nomatch = NULL]
  for (field in c("richness","matched_taxonomic","matched_quantitative","aggregate","ses_global")) {
    d <- pool_complete(data, field, "functional")
    if (!nrow(d)) next
    stat <- test_rank(d, 12L, 2L, 199L)
    trait_within[[length(trait_within)+1L]] <- cbind(spec, data.table(metric = field), stat)
  }
}
emit(rbindlist(trait_within, fill = TRUE), "within-trait-dimension-sensitivity")

# A whole-series permutation test complements the per-comparison SES results.
# Inference is conditional on the observed taxonomic time series and trait roster.
nd <- fread(file.path(out, "functional-null-distributions.csv"))
null_inference <- nd[, {
  observed <- mean_observed_distance[1]
  centred <- mean(mean_null_distance)
  variability <- sd(mean_null_distance)
  data.table(annual_pairs = matched[1], observed = observed, null_mean = centred,
    null_low = quantile(mean_null_distance, .025), null_high = quantile(mean_null_distance, .975),
    conditional_two_sided_p = if (matched[1] >= 6L && variability > 1e-12)
      (1 + sum(abs(mean_null_distance - centred) >= abs(observed - centred) - 1e-12)) / (.N + 1) else NA_real_)
}, by = .(group, protocol, trait, basis, scheme)]
emit(null_inference, "functional-null-inference")

phyto_traits_file <- file.path(ana, "data", "raw", "trajetorias_ecologicas",
                           "ecologicals_trajectories", "fitoplancton_tracos_complementares.xlsx")
phyto_traits <- as.data.table(readxl::read_excel(phyto_traits_file, sheet = "Tracos"))
phyto <- panels[["phyto/bucket_Utermohl/species"]]$monthly
phyto_sources <- list(ingestion_mechanism =
  phyto_traits[!is.na(mecanismo_alimentacao) & !grepl("determinado|recorded", mecanismo_alimentacao, ignore.case = TRUE), scientificName],
  documented_length = phyto_traits[is.finite(num(comprimento_ref_um)) & num(comprimento_ref_um) > 0 &
    !is.na(fonte_tamanho) & !grepl("determinado", fonte_tamanho, ignore.case = TRUE), scientificName],
  documented_biovolume = phyto_traits[is.finite(num(biovolume_ref_um3)) & num(biovolume_ref_um3) > 0 &
    !is.na(fonte_tamanho) & !grepl("determinado", fonte_tamanho, ignore.case = TRUE), scientificName])
extra_phyto <- rbindlist(lapply(names(phyto_sources), function(domain) {
  taxa <- intersect(phyto_sources[[domain]], colnames(phyto$occurrence))
  coverage <- rowSums(phyto$occurrence[,taxa,drop=FALSE],na.rm=TRUE)/phyto$meta$richness
  ix <- pair_indices(phyto$meta, 12L)
  data.table(trait = domain, annotated_species = length(taxa),
      median_event_coverage = finite_median(coverage), eligible_pairs_70 = sum(pmin(coverage[ix[,1]],coverage[ix[,2]]) >= .70,na.rm=TRUE))
}))
emit(extra_phyto, "phytoplankton-additional-traits")
