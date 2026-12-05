ana <- list.dirs(project, full.names = TRUE, recursive = FALSE)
ana <- ana[grepl("^An.* R$", basename(ana))]
stopifnot(length(ana) == 1L)
traits_original <- readRDS(file.path(ana, "data", "processed", "acoplamento_pipeline_2026_11_16",
                                     "03_base_funcional_atual", "dados_com_ruppia_recalculados.rds"))
taxonomy <- as.data.table(traits_original$mapa)
taxgroups <- c(phyto = "fitoplancton", zoo = "zooplancton", ichthyo = "ictioplancton",
               benthos = "macrofauna_bentonica", fish = "peixes", shrimp = "crustaceos")
log_exclusions <- function(d, group_id, audit_scope, explanation) {
  d[, .(group = group_id, scope = audit_scope, reason = explanation, n = .N),
    by = .(year = format(date, "%Y"))]
}

read_group <- function(key) {
  a <- read_dwca(key)
  e <- a$event
  o <- a$occurrence
  m <- a$measure
  stopifnot(!anyDuplicated(e$id))
  if (key == "fish") {
    e[, id := month_ids(id)]
    o[, `:=`(id = month_ids(id), occurrenceID = month_ids(occurrenceID))]
    m[, `:=`(id = month_ids(id), occurrenceID = month_ids(occurrenceID))]
  }
  stopifnot(!anyDuplicated(e$id))
  for (col in setdiff(c("decimalLatitude", "decimalLongitude", "sampleSizeValue", "sampleSizeUnit",
                        "samplingEffort", "habitat", "eventRemarks"), names(e))) e[, (col) := NA_character_]
  e[, `:=`(date = date_parse(eventDate), station = trimws(locality), latitude = num(decimalLatitude),
           longitude = num(decimalLongitude), effort_number = num(sampleSizeValue))]
  key_month <- sub("^.*:((?:19|20)[0-9]{2})[:-]([0-9]{1,2})(?::|-).*$", "\\1-\\2", e$id, perl = TRUE)
  compare <- grepl("^[0-9]{4}-[0-9]{1,2}$", key_month)
  key_month[compare] <- sub("-(\\d)$", "-0\\1", key_month[compare], perl = TRUE)
  e[, date_conflict := compare & key_month != format(date, "%Y-%m")]
  e[, protocol := switch(key, phyto = "bucket_Utermohl", zoo = ifelse(grepl("Cassino", station, ignore.case = TRUE),
             "coastal_200um_frame", "estuary_200um_bongo"), ichthyo = "shore_surface_tow",
             benthos = "PVC_core_March_August", fish = "beach_seine_five_hauls", shrimp = "beach_seine_five_hauls")]
  e[, group := key]
  invalid <- e[, is.na(date) | date_conflict %in% TRUE | is.na(station) | !nzchar(station)]
  exclusions <- log_exclusions(e[invalid], key, "event", "Unresolved date, date/key disagreement or missing station")
  if (key == "zoo") {
    outside <- !invalid & (e$date < as.IDate("2009-04-01") | e$date > as.IDate("2013-03-31"))
    exclusions <- rbind(exclusions, log_exclusions(e[outside], key, "event", "Outside verified early 200-µm archive window"))
    invalid <- invalid | outside
  }
  environmental <- m[tolower(measurementType) %chin% c("salinity", "water temperature", "chlorophyl a", "chlorophyll a")]
  environmental[, variable := fifelse(tolower(measurementType) == "salinity", "salinity",
                                      fifelse(tolower(measurementType) == "water temperature", "temperature", "chlorophyll"))]
  environmental <- environmental[, .(value = if (uniqueN(num(measurementValue), na.rm = TRUE) == 1L)
    finite_mean(num(measurementValue)) else NA_real_), by = .(id, variable)]
  env <- dcast(environmental, id ~ variable, value.var = "value")
  e <- merge(e[!invalid], env, by = "id", all.x = TRUE)
  if (!"chlorophyll" %in% names(e)) e[, chlorophyll := NA_real_]
  o[, `:=`(rank = tolower(taxonRank), status = tolower(occurrenceStatus), original_name = trimws(scientificName))]
  if (!"lifeStage" %in% names(o)) o[, lifeStage := NA_character_]
  # Retain exactly one observed quantity for a one-to-one occurrence linkage.
  q <- m[grepl("^individual[ ]*count$", measurementType, ignore.case = TRUE)]
  if ("occurrenceID" %in% names(q) && any(!is.na(q$occurrenceID))) {
    q[, key := occurrenceID]
    o[, key := occurrenceID]
  } else {
    q[, key := as.character(serial(measurementID))]
    o[, key := as.character(serial(occurrenceID))]
  }
  q[, observed := num(measurementValue)]
  q <- q[!is.na(key) & !duplicated(q, by = c("id", "key")) & !duplicated(q, by = c("id", "key"), fromLast = TRUE)]
  o[, repeated := duplicated(o, by = c("id", "key")) | duplicated(o, by = c("id", "key"), fromLast = TRUE)]
  o <- merge(o, q[, .(id, key, observed, measurementUnit)], by = c("id", "key"), all.x = TRUE)
  o <- merge(e, o, by = "id", allow.cartesian = TRUE)
  is_species <- o$rank %in% c("species", "subspecies")
  binomial <- sub("^([A-Z][[:alpha:]-]+ [a-z][[:alpha:]-]+).*$", "\\1", o$original_name)
  is_species <- is_species & grepl("^[A-Z][[:alpha:]-]+ [a-z][[:alpha:]-]+$", binomial) &
    !grepl("\\b(cf|aff|sp|unidentified)\\b", binomial, ignore.case = TRUE)
  xwalk <- unique(taxonomy[grupo == taxgroups[[key]] & !is.na(especie) & nzchar(especie), .(rotulo_original, especie)])
  xwalk <- xwalk[!duplicated(rotulo_original) & !duplicated(rotulo_original, fromLast = TRUE)]
  resolved <- xwalk$especie[match(o$original_name, xwalk$rotulo_original)]
  o[, accepted := fifelse(is_species, coalesce_string(resolved, binomial), NA_character_)]
  o[, taxon_authority := fifelse(is.na(accepted), "higher or unresolved rank",
       fifelse(!is.na(resolved), "local reviewed crosswalk", "publisher species name"))]
  o[, genus_name := fifelse(!is.na(accepted), sub(" .*", "", accepted), genus)]
  o[rank == "genus" & is.na(genus_name), genus_name := sub(" .*", "", original_name)]
  o[, life_stage := tolower(trimws(lifeStage))]
  if (key == "ichthyo") {
    exclusions <- rbind(exclusions, log_exclusions(o[!is.finite(effort_number) | effort_number <= 0],
      key, "quantity", "Nonpositive or missing sampled volume; no volume conversion"))
  }
  rejected <- o[, (!status %chin% c("present", "absent")) | observed < 0 |
      (status == "absent" & observed > 0) | (status == "present" & observed == 0)]
  rejected[is.na(rejected)] <- FALSE
  exclusions <- rbind(exclusions,
    log_exclusions(o[rejected], key, "record", "Contradictory status/abundance, invalid status or negative quantity"),
    log_exclusions(o[!rejected & is.na(accepted)], key, "species analysis", "Higher or unresolved taxonomic rank"))
  o <- o[!rejected]
  exclusions <- rbind(exclusions, log_exclusions(o[!is.finite(observed)], key, "quantity",
    "Missing finite one-to-one species quantity; occurrence kept when supported"))
  # The publisher methods describe zooplankton output per m³, corroborated by
  # noninteger measured values, and phytoplankton explicitly reports cell/litre.
  # The boat seine event is the five-haul pooled catch in both seine archives.
  source_group <- key
  o[, standard := switch(source_group,
    phyto = fifelse(tolower(measurementUnit) == "cell/litre", observed, NA_real_),
    zoo = observed,
    fish = fifelse(tolower(samplingEffort) == "five hauls" & effort_number == 60, observed / 5, NA_real_),
    shrimp = fifelse(tolower(samplingEffort) == "five hauls" & effort_number == 60, observed / 5, NA_real_),
    rep(NA_real_, .N))]
  # Benthic archive includes fractional quantities despite an individual-count
  # label. Ichthyoplankton documentation describes both raw and scaled values.
  # Neither release unambiguously identifies the exported scaling denominator.
  if (key == "zoo") {
    o[life_stage %chin% c("egg", "larvae"), protocol := paste(protocol, life_stage, sep = "_")]
    # Whole-community primary uses the resolved resident taxa in the sorted fraction.
    exclusions <- rbind(exclusions, log_exclusions(o[life_stage %chin% c("egg", "larvae")],
      key, "primary resident panel", "Identified meroplankton stage retained locally, excluded from resident panel"))
  }
  if (key == "ichthyo") {
    o[, group := fifelse(life_stage == "larvae", "larvae", fifelse(life_stage == "egg", "eggs", NA_character_))]
    o[, protocol := paste(protocol, group, sep = "_")]
  }
  e[, has_records := id %chin% o$id]
  exclusions <- rbind(exclusions, log_exclusions(e[has_records == FALSE], key, "event", "Event without usable biotic records; no zeros assigned"))
  list(records = o, events = e, exclusions = exclusions)
}

input_keys <- names(taxgroups)
prepared <- setNames(lapply(input_keys, read_group), input_keys)
records <- rbindlist(lapply(prepared, "[[", "records"), fill = TRUE)
events <- rbindlist(lapply(prepared, "[[", "events"), fill = TRUE)
save_local(records, "biological-records")
save_local(events, "biological-events")
save_local(traits_original[c("tracos", "originais", "mapa")], "trait-source")
# Local regional occurrence matrices and original sheet coverage are retained
# separately. They do not enter a temporal inference without coverage evidence.
source_audit <- readRDS(file.path(ana, "archive", "estrutura_original_2026_11_16", "Ecologicals trajectories",
                         "Ecological_trajectories_feasibility_2026-11-13", "01_data_audit", "PREPARED_DATA.rds"))$full
save_local(source_audit[c("crustaceos", "aves")], "unverified-regional-sources")
exclusions <- rbindlist(lapply(prepared, "[[", "exclusions"), fill = TRUE)
emit(exclusions[order(group, year, scope)], "exclusions")
record_audit <- records[, .(rows = .N, first = min(date), last = max(date), events = uniqueN(id),
                 stations = uniqueN(station), taxa = uniqueN(accepted, na.rm = TRUE),
                 explicitly_absent_rows = sum(status == "absent"), quantitative_rows = sum(is.finite(standard)),
                 source_density_fractional_rows = sum(abs(observed - round(observed)) > 1e-8, na.rm = TRUE)),
                 by = .(group, protocol)]
emit(record_audit, "record-and-protocol-audit")
emit(records[, .(latitude = median(latitude), longitude = median(longitude), habitat = paste(sort(unique(habitat)), collapse = "; "),
                events = uniqueN(id), earliest = min(date), latest = max(date)), by = .(group, protocol, station)], "station-inventory")
emit(data.table(group = c("phyto", "zoo", "larvae", "eggs", "benthos", "fish", "shrimp", "crust", "birds_early", "birds_late"),
  primary_quantity = c("cells/L", "ind./m³", NA, NA, NA, "ind./haul", "ind./haul", NA, NA, NA),
  decision = c("Public quantitative bucket Utermöhl cell concentration",
    "Publisher reports sorted 200 µm fraction in ind./m³; decimals support density; no volume redivision",
    "Raw count versus published ind./100 m³ scale unresolved; 126 nonpositive or missing effort events",
    "Egg quantities have same unresolved scale; no egg-density estimate",
    "Paper reports counts per fixed corer, but 62 fractional source quantities and incompatible effort label prevent conversion",
    "Pooled nominal five-haul event quantity confirmed by event packaging and published protocol; date conflicts excluded",
    "Single-population five-haul event quantity; date conflicts excluded",
    "Multispecies survey completion, station identity and effort unavailable; no occurrence series judged consistently exhaustive",
    "2007–2010; checklist effort and completion rules unavailable",
    "2018–2026; checklist effort and completion rules unavailable; 2024 month fields missing")), "analysis-gates")
