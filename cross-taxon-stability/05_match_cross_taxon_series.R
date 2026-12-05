stability <- read_local("instability")
site <- fread(file.path(out, "station-inventory.csv"))
sites <- site[group %chin% group_order & is.finite(latitude) & is.finite(longitude)]
sites[, sid := .I]
links <- CJ(left = sites$sid, right = sites$sid)
links <- links[left < right]
for (v in c("group", "station", "latitude", "longitude", "habitat", "protocol")) {
  links[, (paste0(v, "_a")) := sites[[v]][left]]
  links[, (paste0(v, "_b")) := sites[[v]][right]]
}
links <- links[group_a != group_b]
flip <- match(links$group_a, group_order) > match(links$group_b, group_order)
for (v in c("group","station","latitude","longitude","habitat","protocol")) {
  cols <- paste0(v, c("_a", "_b"))
  temp <- links[[cols[1]]][flip]
  links[flip, (cols[1]) := get(cols[2])]
  links[flip, (cols[2]) := temp]
}
links[, distance_m := 111200 * sqrt((latitude_a - latitude_b)^2 +
    ((longitude_a - longitude_b) * cos((latitude_a + latitude_b) * pi / 360))^2)]
links[, habitat_match := trimws(tolower(habitat_a)) == trimws(tolower(habitat_b))]
links[, same_named_shore := group_a == "larvae" & group_b == "fish" & station_a == station_b]
links[, same_plankton_channel := group_a == "phyto" & group_b == "zoo" &
    ((tolower(station_a) == "museum station" & tolower(station_b) == "inner estuary") |
    (tolower(station_a) == "bar station" & tolower(station_b) == "channel")) &
    protocol_b == "estuary_200um_bongo"]
links[, compatible := !is.na(habitat_match) & habitat_match & distance_m <= 100 &
                       (same_named_shore | same_plankton_channel)]
links[, protocol_reason := fcase(distance_m > 100, "Beyond 100 m",
   is.na(habitat_match) | !habitat_match, "Habitat mismatch or unrecorded habitat",
   same_plankton_channel, "Shared estuarine surface station; quantitative bucket and 200 µm tow",
   same_named_shore, "Named common shallow shore station; distinguish larval tow from beach-seine assemblage",
   default = "No reviewed depth/habitat crosswalk")]
# The same-name shore comparison targets responses of distinct taxa at the
# shallow shoreline; the two gears are never pooled or used interchangeably.
links[, primary_station := compatible & !(group_b == "fish" & station_b == "MARAMBAIA")]
emit(links[, c("group_a","group_b","station_a","station_b","protocol_a","protocol_b","distance_m",
    "habitat_a","habitat_b","compatible","primary_station","protocol_reason"), with = FALSE], "station-compatibility")

# Fixed programme rosters selected from published protocol and continuity:
# all three phyto stations; two estuary zooplankton stations (coast separately);
# established shore sites except the discontinued Marambaia.
regional_roster <- list(phyto = unique(sites[group == "phyto", station]),
  zoo = unique(sites[group == "zoo" & protocol == "estuary_200um_bongo", station]),
  larvae = c("EMA","FRANCESES","MOLHES","PORTO_REI","PRAINHA"),
  benthos = unique(sites[group == "benthos", station]),
  fish = c("EMA","FRANCESES","MANGUEIRA","MOLHES","PORTO_REI","PRAINHA","TOROTAMA"))
emit(rbindlist(lapply(names(regional_roster), function(g)
  data.table(group = g, station = regional_roster[[g]]))), "regional-fixed-roster")

metric_fields <- unique(c(core_metrics, "matched_taxonomic_feeding", "bray_raw", "bray_relative",
                          "aggregate_half_c", "aggregate_double_c", "chlorophyll_proxy",
                          grep("^(difference|signed)_", names(stability), value = TRUE)))
for (v in setdiff(metric_fields, names(stability))) stability[, (v) := NA_real_]
make_region <- function(s, roster) {
  by_group <- lapply(names(roster), function(g) {
    stations <- roster[[g]]
    source <- s[group == g & station %chin% stations]
    if (!nrow(source)) return(NULL)
    source[ , {
      all_present <- uniqueN(station) == length(stations) && !anyDuplicated(station)
      vals <- if (all_present) lapply(.SD, function(z) if (all(is.finite(z))) mean(z) else NA_real_)
        else as.list(rep(NA_real_, length(metric_fields)))
      names(vals) <- metric_fields
      c(list(station = "Fixed regional panel", first_date = min(first_date), date = max(date),
             region_sites = length(stations), complete_roster = all_present), vals)
    }, by = .(group, lag, resolution, month_id, month, year), .SDcols = metric_fields
    ][complete_roster == TRUE]
  })
  rbindlist(by_group, fill = TRUE)
}
regional <- make_region(stability, regional_roster)
save_local(regional, "regional-instability")
save_local(stability, "instability-complete-schema")

# Common dates are matched on phase and both calendar months. An annual
# comparison and a monthly comparison can never share the join key.
match_slots <- function(left, right) {
  keys <- c("site_pair", "lag", "month_id")
  stopifnot(!anyDuplicated(left, by = keys), !anyDuplicated(right, by = keys))
  ans <- merge(left, right, by = keys, suffixes = c("_a","_b"))
  stopifnot(all(month_index(ans$first_date_a) == month_index(ans$first_date_b)),
            all(ans$month_a == ans$month_b), all(ans$year_a == ans$year_b))
  if (nrow(ans)) ans[, `:=`(year = year_a, month = month_a)]
  ans
}
select_series <- function(data, g, stat, p = NULL) {
  z <- data[group == g & station == stat]
  if (!is.null(p)) z <- z[protocol == p]
  z
}
make_input <- function(g1, g2, scope, res, lag_value) {
  if (scope == "regional_fixed") {
    a <- regional[group == g1 & resolution == res & lag == lag_value]
    b <- regional[group == g2 & resolution == res & lag == lag_value]
    a[, site_pair := "region"]
    b[, site_pair := "region"]
    return(list(a = a, b = b))
  }
  use <- links[group_a == g1 & group_b == g2 & compatible == TRUE]
  if (scope == "station_fixed") use <- use[primary_station == TRUE]
  if (!nrow(use)) return(NULL)
  d <- stability[resolution == res & lag == lag_value]
  left <- right <- list()
  for (i in seq_len(nrow(use))) {
    p <- use[i]
    key <- paste(p$station_a, p$station_b, sep = "/")
    a <- select_series(d, g1, p$station_a, p$protocol_a)
    b <- select_series(d, g2, p$station_b, p$protocol_b)
    a[, site_pair := key]
    b[, site_pair := key]
    left[[i]] <- a
    right[[i]] <- b
  }
  list(a = rbindlist(left, fill = TRUE), b = rbindlist(right, fill = TRUE))
}

specs <- do.call(rbind, combn(group_order, 2L, simplify = FALSE))
cases <- list()
overlap <- list()
for (r in c("species", "genus")) for (lg in c(12L, 1L)) for (scope in c("station_fixed", "station_unbalanced", "regional_fixed")) {
  for (i in seq_len(nrow(specs))) {
    g1 <- specs[i, 1]; g2 <- specs[i, 2]
    pair <- make_input(g1, g2, scope, r, lg)
    if (!is.null(pair) && nrow(pair$a) && nrow(pair$b)) {
      d <- match_slots(pair$a, pair$b)
    } else d <- data.table()
    name <- paste(g1, g2, scope, r, lg, sep = "/")
    if (nrow(d)) cases[[name]] <- c(pair, list(matched = d, g1 = g1, g2 = g2, scope = scope,
                                          resolution = r, lag = lg))
    overlap[[length(overlap)+1L]] <- data.table(group_a = g1, group_b = g2, scope, resolution = r, lag = lg,
      station_month_rows = nrow(d), distinct_months = length(unique(d$month_id)), years = length(unique(d$year)),
      station_pairs = length(unique(d$site_pair)),
      reason = if (nrow(d)) "compatible contributing periods" else "no compatible known station panel or dates")
  }
}
save_local(cases, "matching-cases")
emit(rbindlist(overlap), "temporal-overlap")
