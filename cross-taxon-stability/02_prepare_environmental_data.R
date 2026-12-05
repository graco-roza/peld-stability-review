water <- read_dwca("daily_water")
w <- merge(water$measure, water$event[, .(id, date = date_parse(eventDate),
          latitude = num(decimalLatitude), longitude = num(decimalLongitude))], by = "id")
w[, `:=`(variable = fifelse(grepl("salinity", measurementType, ignore.case = TRUE), "salinity", "temperature"),
          value = num(measurementValue))]
stopifnot(!anyDuplicated(w, by = c("date", "variable")))
daily <- dcast(w, date + latitude + longitude ~ variable, value.var = "value")
rain_path <- Sys.glob(file.path(ana, "results", "clima_ana_oni", "*", "tables", "*_clima_mensal.csv"))
stopifnot(length(rain_path) == 1L)
rain <- fread(rain_path)[, .(month_string = month, rain_mm = Precip_ANA_BR_mm)]
stopifnot(!anyDuplicated(rain$month_string))
events <- read_local("biological-events")
env <- events[, .(id, group, station, date, latitude, longitude, salinity, temperature)]
env[!between(salinity, 0, 45), salinity := NA_real_]
env[!between(temperature, 0, 45), temperature := NA_real_]
locations <- unique(daily[, .(latitude, longitude)])
env[, porto_rei_m := vapply(seq_len(.N), function(i) {
  if (!is.finite(latitude[i]) || !is.finite(longitude[i])) return(NA_real_)
  max(111200 * sqrt((latitude[i] - locations$latitude)^2 +
      ((longitude[i] - locations$longitude) * cos(latitude[i] * pi / 180))^2))
}, numeric(1L))] # Require proximity under both published coordinate encodings.
env[, date := as.IDate(date)]
env[, rain_mm := rain$rain_mm[match(format(date, "%Y-%m"), rain$month_string)]]
# Optional checked daily basin discharge series. The user must supply a declared
# outlet/basin series, QA and valid daily m³/s. There is none in the verified inputs.
discharge_file <- Sys.getenv("PELD_VALIDATED_DISCHARGE", "")
flow <- NULL
if (nzchar(discharge_file)) {
  flow <- fread(discharge_file)
  stopifnot(all(c("date", "discharge_m3s", "validated", "series_id") %in% names(flow)),
    all(flow$validated %in% TRUE), uniqueN(flow$series_id) == 1L, !anyDuplicated(flow$date),
    all(is.finite(flow$discharge_m3s) & flow$discharge_m3s >= 0))
  flow[, date := as.IDate(date)]
}
daily_window <- function(date, series, variable, days) {
  # Require >=80% of prior daily observations; do not extend the station radius.
  values <- series[[variable]][match(seq.int(as.integer(date) - days, as.integer(date) - 1L), as.integer(series$date))]
  if (mean(is.finite(values)) < .80) return(NA_real_)
  mean(values, na.rm = TRUE)
}
for (n in c(7L, 30L, 90L)) {
  for (v in c("salinity", "temperature")) {
    col <- paste(v, n, sep = "_")
    env[, (col) := NA_real_]
    env[!is.na(porto_rei_m) & porto_rei_m <= 100,
        (col) := vapply(date, daily_window, numeric(1L), series = daily, variable = v, days = n)]
  }
  col <- paste("discharge", n, sep = "_")
  env[, (col) := NA_real_]
  if (!is.null(flow)) env[, (col) := vapply(date, daily_window, numeric(1L),
                                            series = flow, variable = "discharge_m3s", days = n)]
}
save_local(env, "environment-events")
emit(env[, .(events = .N, salinity = sum(is.finite(salinity)), temperature = sum(is.finite(temperature)),
             basin_precipitation = sum(is.finite(rain_mm)), porto_rei_30_day = sum(is.finite(salinity_30)),
             validated_discharge_30_day = sum(is.finite(discharge_30))), by = group], "environment-coverage")
