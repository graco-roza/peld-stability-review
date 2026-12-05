# Usage: Rscript --vanilla research-development/audit-local.R /path/to/PELD-project
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
root <- normalizePath(args[1])
out <- "research-development/tables"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
ana <- list.dirs(root, full.names = TRUE, recursive = FALSE)
ana <- ana[grepl("^An.* R$", basename(ana))]
stopifnot(length(ana) == 1L)
archive <- file.path(ana, "archive", "estrutura_original_2026_11_16", "Ecologicals trajectories")
p <- file.path(archive, "Ecological_trajectories_feasibility_2026-11-13", "01_data_audit", "PREPARED_DATA.rds")
mats <- readRDS(p)$full
f <- readRDS(file.path(ana, "data", "processed", "acoplamento_pipeline_2026_11_16",
                       "03_base_funcional_atual", "dados_com_ruppia_recalculados.rds"))

groups <- c(fitoplancton = "Phytoplankton", zooplancton = "Zooplankton", ictioplancton = "Ichthyoplankton",
            macrofauna_bentonica = "Benthos", vas = "Submerged vegetation", peixes = "Fish",
            crustaceos = "Crustaceans", boto = "Dolphins", aves = "Birds")
focal <- setdiff(names(groups), c("vas", "boto"))
write <- function(d, name) write.csv(d, file.path(out, paste0(name, ".csv")), row.names = FALSE, na = "")
as_month <- function(year, month) {
  ok <- !is.na(year) & !is.na(month) & year >= 1900 & year <= 2100 & month %in% 1:12
  ifelse(ok, sprintf("%04d-%02d", as.integer(year), as.integer(month)), NA_character_)
}
idx <- function(month) 12L * as.integer(substr(month, 1, 4)) + as.integer(substr(month, 6, 7))
span <- function(m) if (length(m)) seq(min(idx(m)), max(idx(m))) else integer()
bounds <- function(x) if (length(x)) c(min(x), max(x)) else c(NA, NA)
months <- function(x) sort(unique(x[!is.na(x)]))
num <- function(x) {
  value <- suppressWarnings(as.numeric(gsub(",", ".", x, fixed = TRUE)))
  value[!is.finite(value)] <- NA_real_
  value
}
value_known <- function(x) !is.na(x) & nzchar(trimws(as.character(x))) &
  !grepl("^(na|n/a|unknown|unk|nd|não determinado|nao determinado|not determined|indeterminado|sem informação|not applicable|[-–])$", trimws(as.character(x)), ignore.case = TRUE)

book <- file.path(root, "Matrizes", "All_groups_data.xlsx")
sheet_names <- readxl::excel_sheets(book)
stopifnot(length(sheet_names) == length(groups))
read_sheet <- function(s) {
  a <- readxl::read_excel(book, sheet = s, col_types = "text", progress = FALSE)
  names(a) <- trimws(names(a))
  a$month_key <- as_month(num(a$Year), num(a$Month))
  a
}
raw <- setNames(lapply(sheet_names, read_sheet), names(groups))
month_sets <- setNames(lapply(names(groups), function(g) {
  if (g %in% names(mats)) rownames(mats[[g]]) else months(raw[[g]]$month_key)
}), names(groups))
valid_month_sets <- month_sets
valid_month_sets$zooplancton <- month_sets$zooplancton[month_sets$zooplancton < "2014-01"]
paired_window <- lapply(valid_month_sets, function(m) m[m >= "2009-04" & m <= "2013-12"])

bio <- do.call(rbind, lapply(names(groups), function(g) {
  a <- raw[[g]]
  a <- a[rowSums(!is.na(a[setdiff(names(a), "month_key")])) > 0, ]
  b <- bounds(month_sets[[g]])
  rb <- bounds(months(a$month_key))
  count <- intersect(c("Abundance", "Contagem_individual", "Biomassa aerea (g m-2)"), names(a))
  occurrence <- tolower(trimws(a$Occurrence))
  n <- if (length(count)) num(a[[count]]) else rep(NA_real_, nrow(a))
  cal <- sort(idx(month_sets[[g]]))
  pos <- valid_month_sets[[g]]
  data.frame(group = groups[[g]], raw_sheet = sheet_names[match(g, names(groups))],
    cohort = if (g %in% focal) "focal" else "historical_context",
    raw_rows = nrow(a), invalid_or_missing_date_rows = sum(is.na(a$month_key)),
    raw_start = rb[1], raw_end = rb[2], raw_dated_months = length(months(a$month_key)),
    raw_months_with_detection = length(months(a$month_key[which(occurrence == "present")])),
    raw_months_with_positive_value = length(months(a$month_key[which(n > 0)])),
    raw_quantitative_field = paste(count, collapse = "; "), raw_numeric_missing_rows = sum(is.na(n)),
    raw_explicit_absent_rows = sum(occurrence == "absent", na.rm = TRUE),
    raw_absent_with_positive_value = sum(occurrence == "absent" & n > 0, na.rm = TRUE),
    raw_present_with_zero_value = sum(occurrence == "present" & n == 0, na.rm = TRUE),
    analysis_calendar = if (g == "boto") "original worksheet dates" else "processed occurrence matrix",
    start = b[1], end = b[2], observed_months = length(cal), gap_months = length(span(month_sets[[g]])) - length(cal),
    max_missing_run = max(c(0, diff(cal) - 1L)),
    calendar_months = paste(sort(unique(substr(month_sets[[g]], 6, 7))), collapse = " "),
    resolved_taxa = if (g %in% names(mats)) ncol(mats[[g]]) else NA_integer_,
    zero_resolved_detection_months = if (g %in% names(mats)) sum(rowSums(mats[[g]]) == 0L) else NA_integer_,
    screened_months = length(pos), screened_annual_pairs = sum((idx(pos) - 12L) %in% idx(pos)))
}))
write(bio, "biological-coverage")

overlap <- function(sets, keys, lag = 0L) {
  obs <- lapply(sets[keys], idx)
  x <- outer(seq_along(keys), seq_along(keys),
    Vectorize(function(i, j) sum((obs[[i]] + lag) %in% obs[[j]]), USE.NAMES = FALSE))
  if (lag == 0L) stopifnot(identical(x, t(x)))
  colnames(x) <- unname(groups[keys])
  data.frame(group = unname(groups[keys]), x, check.names = FALSE)
}
write(overlap(month_sets, names(groups)), "overlap-all-original-calendars")
write(overlap(valid_month_sets, focal), "overlap-screened-focal-months")
write(overlap(paired_window, focal), "overlap-focal-2009-2013")
for (offset in c(1L, 3L)) write(overlap(valid_month_sets, focal, offset), paste0("overlap-focal-lag", offset))

climate <- read.csv(Sys.glob(file.path(ana, "results", "clima_ana_oni", "*", "tables", "*_clima_mensal.csv")))
stopifnot(nrow(climate) == length(unique(climate$month)))
climate_fields <- c("Precip_ANA_BR_mm", "Precip_cobertura", "Precip_n_estacoes", "coverage_Guaiba",
                    "coverage_Camaqua", "coverage_Mirim", "fraction_consisted", "ONI_NOAA_C")
climate_summary <- do.call(rbind, lapply(climate_fields, function(v) {
  x <- climate[[v]]
  b <- bounds(climate$month[is.finite(x)])
  data.frame(variable = v, start = b[1], end = b[2],
             observed_months = sum(is.finite(x)), expected_months = nrow(climate),
             missing_months = sum(!is.finite(x)), min = min(x, na.rm = TRUE), max = max(x, na.rm = TRUE))
}))
write(climate_summary, "climate-coverage")

water <- do.call(rbind, lapply(names(groups), function(g) {
  a <- raw[[g]]
  fields <- grep("^(temp|water temperature|salinity)", names(a), ignore.case = TRUE, value = TRUE)
  variable <- c("Temperature", "Salinity")
  do.call(rbind, lapply(variable, function(v) {
    match_field <- grep(if (v == "Temperature") "temp" else "salinity", fields, ignore.case = TRUE, value = TRUE)
    x <- if (length(match_field)) num(a[[match_field]]) else rep(NA_real_, nrow(a))
    valid <- !is.na(a$month_key)
    d <- months(a$month_key[valid & is.finite(x)])
    duplicates <- split(x[valid & is.finite(x)], a$month_key[valid & is.finite(x)])
    lim <- if (length(d)) range(x[valid], na.rm = TRUE) else c(NA, NA)
    source_dates <- bounds(d)
    supported <- valid_month_sets[[g]]
    data.frame(group = groups[[g]], variable = v, original_column = paste(match_field, collapse = ""),
      start = source_dates[1], end = source_dates[2], raw_dated_months = length(months(a$month_key)),
      finite_months = length(d), raw_months_missing = length(setdiff(months(a$month_key), d)),
      raw_dated_rows = sum(valid), dated_rows_missing = sum(valid & !is.finite(x)),
      months_multiple_values = sum(vapply(duplicates, function(w) length(unique(w)) > 1, logical(1))),
      min = lim[1], max = lim[2], analysis_months = length(supported), paired_months = sum(supported %in% d))
  }))
}))
write(water, "internal-water-coverage")

joined <- do.call(rbind, lapply(names(groups), function(g) {
  m <- valid_month_sets[[g]]
  valid <- climate$month[is.finite(climate$Precip_ANA_BR_mm)]
  data.frame(group = groups[[g]], biological_months = length(m),
    precipitation = sum(m %in% valid), precipitation_and_prior_month = sum(idx(m) %in% idx(valid) & (idx(m) - 1L) %in% idx(valid)),
    ONI = sum(m %in% climate$month[is.finite(climate$ONI_NOAA_C)]),
    temperature = water$paired_months[water$group == groups[[g]] & water$variable == "Temperature"],
    salinity = water$paired_months[water$group == groups[[g]] & water$variable == "Salinity"],
    n_contiguous_month_triples = sum((idx(m) - 1L) %in% idx(m) & (idx(m) + 1L) %in% idx(m)))
}))
write(joined, "environment-biology-calendar-joins")
blocks <- list(plankton = c("fitoplancton", "zooplancton"),
  larval_and_shore_fish = c("ictioplancton", "peixes"),
  fish_and_crustaceans = c("peixes", "crustaceos"),
  benthic_and_shore = c("macrofauna_bentonica", "peixes", "crustaceos"),
  fixed_focal_without_zooplankton = c("fitoplancton", "ictioplancton", "peixes", "crustaceos"),
  focal_plankton_and_shore = c("fitoplancton", "zooplancton", "ictioplancton", "peixes", "crustaceos"),
  all_focal = focal)
rain <- climate$month[is.finite(climate$Precip_ANA_BR_mm)]
block_support <- do.call(rbind, lapply(names(blocks), function(block) {
  m <- Reduce(intersect, valid_month_sets[blocks[[block]]])
  ix <- idx(m)
  joint_pre_post <- (ix - 1L) %in% ix & (ix + 1L) %in% ix
  rain_now <- m %in% rain
  data.frame(block, groups = paste(unname(groups[blocks[[block]]]), collapse = "; "),
    calendar_years = length(unique(substr(m, 1, 4))), shared_months = length(m),
    valid_monthly_rain = sum(rain_now), valid_rain_current_and_prior = sum(rain_now & (ix - 1L) %in% idx(rain)),
    same_block_contiguous_pre_during_post = sum(joint_pre_post),
    same_block_pre_during_post_plus_rain = sum(joint_pre_post & rain_now))
}))
write(block_support, "candidate-block-calendar-support")


write(do.call(rbind, lapply(names(groups), function(g)
  data.frame(group = groups[[g]], month = month_sets[[g]],
             period = ifelse(g == "zooplancton" & month_sets[[g]] >= "2014-01",
                             "zooplankton restricted record", if (g %in% focal) "focal" else "context only")))),
  "biological-month-index")
write(data.frame(month = climate$month, precipitation = is.finite(climate$Precip_ANA_BR_mm),
                 ONI = is.finite(climate$ONI_NOAA_C)), "climate-month-index")

# Trait fields are explicitly selected. Numeric zero is accepted for validated
# binary membership; a fuzzy block needs at least one nonzero entry.
traits <- list(
  fitoplancton = list(feeding = "modo_trofico", body_size = c("limite_inferior_um", "limite_superior_um")),
  zooplancton = list(feeding = c("Suspensivoro_filtrador","Predador_raptorial","Onivoro","Detritivoro","Parasita"),
                    habitat = c("Pelagico", "Associado_bentos"), mobility = "Nadador_ativo", reproduction = "Carrega_ovos_brooding"),
  ictioplancton = list(feeding = "Resource_acquisition", mobility = "Swimming_capacity"),
  macrofauna_bentonica = list(feeding = c("Depositívoro","Pastejador","Predador","Suspensívoro"),
    mobility = c("Limitada","Semi-móvel","Móvel"), body_size = c("0 – 2 cm","2 – 10 cm","10 + cm"),
    lifespan_proxy = c("0 – 3 anos","3 – 5 anos","> 5 anos"), salinity_candidate = c("0 – 10","10 – 20","> 20")),
  peixes = list(feeding = "Feed_mode", habitat = "Habitat", movement_proxy = "Dispersion",
                reproduction = "Reproductive_mode"),
  crustaceos = list(feeding = "Feeding_strategy", habitat = "Habitat", movement_proxy = "Dispersion",
                       reproduction = "Reproductive_mode"),
  aves = list(feeding = grep("^Diet-", names(f$originais$aves), value = TRUE)[1:10],
              habitat_proxy = "PelagicSpecialist", mobility = "ForStrat-aerial")
)
domains <- c("feeding", "trophic_position", "habitat", "salinity_tolerance", "mobility",
             "body_size", "generation_time", "reproduction", "movement_proxy", "habitat_proxy",
             "lifespan_proxy", "salinity_candidate")
trait_rows <- do.call(rbind, lapply(focal, function(g) {
  original <- f$originais[[g]]
  key <- intersect(c("Species", "SPP", "Spp"), names(original))
  stopifnot(length(key) == 1L)
  matrix <- mats[[g]][rownames(mats[[g]]) %in% valid_month_sets[[g]], , drop = FALSE]
  target <- colnames(matrix)[colSums(matrix) > 0]
  month_richness <- rowSums(matrix)
  do.call(rbind, lapply(domains, function(domain) {
    fields <- traits[[g]][[domain]]
    if ("ForStrat-aerial" %in% fields) fields <- NULL # Foraging behavior is not locomotor capacity.
    local <- original[original[[key]] %in% target, c(key, fields), drop = FALSE]
    known <- if (length(fields)) Reduce("&", lapply(local[fields], value_known)) else rep(FALSE, nrow(local))
    if (length(fields) > 1L && all(vapply(local[fields], is.numeric, logical(1)))) {
      known <- known & rowSums(local[fields], na.rm = TRUE) > 0
    }
    annotated <- unique(local[[key]][known])
    unique_codes <- unique(local[known, , drop = FALSE])
    conflicts <- unique(unique_codes[[key]][duplicated(unique_codes[[key]])])
    stable <- setdiff(annotated, conflicts)
    coverage <- rowSums(matrix[, stable, drop = FALSE]) / month_richness
    data.frame(group = groups[[g]], domain = domain, source_fields = paste(fields, collapse = "; "),
      detected_species = length(target), any_annotation = length(annotated), varying_or_conflicting = length(conflicts),
      single_profile = length(stable), median_detected_fraction = median(coverage, na.rm = TRUE))
  }))
}))
write(trait_rows, "trait-coverage")

phyto_traits <- readxl::read_excel(file.path(ana, "data", "raw", "trajetorias_ecologicas",
       "ecologicals_trajectories", "fitoplancton_tracos_complementares.xlsx"), sheet = "Tracos")
phyto_taxa <- colnames(mats$fitoplancton)
known_phyto <- phyto_traits[phyto_traits$scientificName %in% phyto_taxa, ]
phyto_counts <- vapply(c("modo_trofico", "comprimento_ref_um", "biovolume_ref_um3", "fixacao_N2", "mobilidade"),
  function(field) {
    if (!field %in% names(known_phyto)) return(0L)
    good <- value_known(known_phyto[[field]])
    if (field %in% c("comprimento_ref_um", "biovolume_ref_um3")) {
      good <- good & num(known_phyto[[field]]) > 0 & value_known(known_phyto$fonte_tamanho)
    }
    length(unique(known_phyto$scientificName[which(good)]))
  }, integer(1))
curated <- do.call(rbind, lapply(focal, function(g) {
  m <- mats[[g]][rownames(mats[[g]]) %in% valid_month_sets[[g]], , drop = FALSE]
  target <- colnames(m)[colSums(m) > 0]
  prof <- intersect(target, rownames(f$tracos[[g]]))
  if (g == "ictioplancton") {
    d <- f$originais[[g]]
    use <- d$Spp %in% target & value_known(d$Functional_unit) & value_known(d$Resource_acquisition) &
      tolower(d$Occurrence) == "present"
    prof <- unique(d$Spp[which(use)])
  }
  coverage <- rowSums(m[, prof, drop = FALSE]) / rowSums(m)
  data.frame(group = groups[[g]], detected_species = length(target), mapped_species = length(prof),
    median_coverage_on_nonempty_months = median(coverage, na.rm = TRUE),
    stage_aware = g == "ictioplancton")
}))
write(curated, "curated-feeding-coverage")
write(data.frame(field = names(phyto_counts), exact_name_matches_with_value = unname(phyto_counts),
                 focal_detected_species = length(phyto_taxa)), "phytoplankton-literature-coverage")
