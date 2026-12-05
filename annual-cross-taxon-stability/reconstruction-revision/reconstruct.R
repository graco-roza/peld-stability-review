# Load verified event, quantity and nomenclature readers without running the old
# species-only workflow or loading the excluded monitoring programmes.
old_reader <- parse(file.path("cross-taxon-stability", "01_prepare_biological_data.R"))
reader_setup <- which(vapply(old_reader, function(x) is.call(x) &&
  identical(x[[1L]], as.name("<-")) && identical(x[[2L]], as.name("read_group")), logical(1)))
stopifnot(length(reader_setup) == 1L)
for (expr in old_reader[seq_len(reader_setup)]) eval(expr)
included <- c("phyto", "ichthyo", "benthos", "fish", "shrimp")
data <- setNames(lapply(included, read_group), included)
events <- rbindlist(lapply(data, "[[", "events"), fill = TRUE)
records <- rbindlist(lapply(data, "[[", "records"), fill = TRUE)
legacy_log <- rbindlist(lapply(data, "[[", "exclusions"), fill = TRUE)
emit(legacy_log[scope != "species analysis"], "source-validation-log")
stopifnot(!anyDuplicated(events$id), !anyNA(events$date), !anyNA(events$station),
  all(records$id %chin% events$id))
events[, year := as.integer(format(date, "%Y"))]
clean_name <- function(x) trimws(gsub("[[:space:]\u00a0]+", " ", x, perl = TRUE))
records[, `:=`(label = clean_name(original_name), year = as.integer(format(date, "%Y")),
  month = as.integer(format(date, "%m")), remarks = clean_name(taxonRemarks))]
# Resolve exact reviewed names, including original names that contain NBSP.
crosswalk <- unique(taxonomy[!is.na(especie) & nzchar(especie),
  .(grupo, source = clean_name(rotulo_original), canonical = clean_name(especie))])
crosswalk <- crosswalk[, if (uniqueN(canonical) == 1L) .(canonical = canonical[1L]), by = .(grupo, source)]
group_key <- c(phyto = "fitoplancton", larvae = "ictioplancton", eggs = "ictioplancton",
  benthos = "macrofauna_bentonica", fish = "peixes", shrimp = "crustaceos",
  crust = "crustaceos", birds = "aves")
harmonise <- function(programme, label) {
  key <- unname(group_key[programme])
  canonical <- crosswalk$canonical[match(paste(key,label), paste(crosswalk$grupo,crosswalk$source))]
  fifelse(is.na(canonical), label, canonical)
}
records[, rank_clean := fcase(!is.na(rank), rank, label == "Eukaryota", "domain", default = "undetermined")]
records[, species_level := rank_clean %chin% c("species", "subspecies") &
  grepl("^[A-Z][[:alpha:]-]+ [a-z][[:alpha:]-]+$", label) &
  !grepl("\\b(cf|aff|sp|unidentified)\\b", label, ignore.case = TRUE)]
records[species_level==TRUE, label := harmonise(group, label)]
# Use the independently recorded microscopy group and size suffix for the
# generic phytoplankton bins. Named species keep their reviewed names.
records[, bin := label]
records[group == "phyto" & !species_level & !is.na(remarks) & nzchar(remarks),
  bin := paste(label, remarks, sep = " | ")]
records[, operational_taxon := paste(rank_clean, bin, sep = ":")]
records[is.na(label) | !nzchar(label), operational_taxon := NA_character_]
records[, genus_taxon := operational_taxon]
records[species_level==TRUE, genus_taxon := paste0("genus:", sub(" .*", "", label))]
records[rank_clean == "genus", genus_taxon := paste0("genus:", label)]
records[, period := ifelse(group == "benthos", sprintf("%02d",month),
  c("summer","summer","autumn","autumn","autumn","winter","winter","winter","spring","spring","spring","summer")[month])]
stopifnot(!anyNA(records$group), !anyDuplicated(records[status == "present", .(group, occurrenceID)]))
# Preserve every validated incidence row. Abundance can have stricter support
# independently of identification rank.
records[, quantity := standard]
records[group == "shrimp" & status == "absent", quantity := 0]
# The common corer protocol and effort are documented. Fractions concentrated
# in 2015–2016 indicate a possible change in export/aggregation scale.
benthic_scales <- records[group == "benthos", .(
  events = uniqueN(id), finite_values = sum(is.finite(observed)),
  fractional_values = sum(abs(observed-round(observed))>1e-8,na.rm=TRUE),
  effort_signatures = uniqueN(paste(samplingProtocol, effort_number, samplingEffort, sampleSizeUnit, measurementUnit))),
  by = year]
stopifnot(all(benthic_scales$effort_signatures == 1L),
  uniqueN(records[group == "benthos", .(samplingProtocol, effort_number, samplingEffort, sampleSizeUnit, measurementUnit)]) == 1L)
review_years <- benthic_scales[fractional_values > 0L, year]
benthic_scales[, use_for_abundance := !year %in% review_years]
records[group == "benthos" & !year %in% review_years, quantity := observed]
emit(benthic_scales, "benthic-quantity-scale-audit")
emit(unique(records[,.(group,protocol,samplingProtocol,samplingEffort,sampleSizeUnit,measurementUnit,effort_number)])[
  , .(recorded_effort_values = uniqueN(effort_number, na.rm = TRUE),
      min_effort = if (any(is.finite(effort_number))) min(effort_number, na.rm = TRUE) else NA_real_,
      max_effort = if (any(is.finite(effort_number))) max(effort_number, na.rm = TRUE) else NA_real_),
  by = .(group,protocol,samplingProtocol,samplingEffort,sampleSizeUnit,measurementUnit)],
  "effort-signatures")

# Event identity is required for a completed survey. Operational zeros in a
# sampled, enumerated catch/census refer to the recorded bin, and do not imply
# biological absence of every descendant of a higher-rank identification.
make_panel <- function(d, taxon_field) {
  meta <- unique(d[,.(id,group,protocol,station,date,year,month,period)])
  programme <- meta$group[1L]
  if (programme %chin% c("larvae","eggs")) {
    # The published laboratory protocol sorts both stages from the same
    # completed tow. A biological record of either stage confirms processing.
    # Archive headers with neither stage still give no biological completion.
    both <- records[group %chin% c("larvae","eggs"), unique(.SD),
      .SDcols=c("id","station","date","year","month","period")]
    missing_stage <- both[!id %chin% meta$id]
    missing_stage[, `:=`(group=programme,protocol=meta$protocol[1L])]
    meta <- rbind(meta,missing_stage,use.names=TRUE)
  }
  meta[, direct_stage_record := id %chin% d$id]
  stopifnot(!anyDuplicated(meta$id), uniqueN(meta$protocol) == 1L, !anyNA(meta$period))
  setorder(meta, year,month,station,id)
  taxa <- sort(unique(d[status=="present", get(taxon_field)]),na.last=NA)
  X <- Q <- matrix(0, nrow(meta), length(taxa), dimnames=list(meta$id,taxa))
  valid_names <- d[[taxon_field]] %chin% taxa
  a <- d[valid_names, .(detected=as.integer(any(status=="present")),
     amount=if(!any(status=="present"))0 else if(all(is.finite(quantity[status=="present"])))
       sum(quantity[status=="present"]) else NA_real_),by=.(id,taxon=get(taxon_field))]
  at <- cbind(match(a$id,meta$id),match(a$taxon,taxa))
  X[at] <- a$detected
  Q[at] <- a$amount
  no_bin <- unique(d[status=="present" & !valid_names,id])
  # An unlabelled positive cannot be counted as a taxon or turned into a
  # confirmed empty community. Keep the event and mark ambiguity separately.
  meta[, incomplete_labels := id %chin% no_bin]
  meta[, quantity_ok := FALSE]
  if (meta$group[1L] %chin% c("phyto","benthos","fish","shrimp")) {
    total <- d[, .(complete=all(is.finite(quantity[status=="present"])),
      total=sum(quantity[status=="present"])),by=id]
    meta[, quantity_ok := total$complete[match(id,total$id)] & !incomplete_labels]
    if (meta$group[1L]=="benthos") meta[year %in% review_years,quantity_ok:=FALSE]
    good <- which(meta$quantity_ok)
    stopifnot(all(abs(rowSums(Q[good,,drop=FALSE])-total$total[match(meta$id[good],total$id)]) <
      1e-9*pmax(1,total$total[match(meta$id[good],total$id)])))
  }
  Q[!meta$quantity_ok,] <- NA_real_
  list(meta=meta, incidence=X, abundance=Q)
}
panels <- lapply(split(records,by="group"),make_panel,taxon_field="operational_taxon")
genus_panels <- lapply(split(records,by="group"),make_panel,taxon_field="genus_taxon")
stopifnot(all(vapply(names(panels),function(g) {
  a <- panels[[g]]
  b <- genus_panels[[g]]
  identical(a$meta$id,b$meta$id) && isTRUE(all.equal(rowSums(a$abundance),rowSums(b$abundance)))
},logical(1))))

# Workbooks without visit keys form regional detection ledgers. A dated
# positive is informative, and a missing row remains unknown.
workbook <- file.path(project,"Matrizes","All_groups_data.xlsx")
regional_ledgers <- lapply(c(crust="Crust",birds="Aves"),function(sheet_prefix){
  sheet <- grep(paste0("^",sheet_prefix),readxl::excel_sheets(workbook),value=TRUE)
  stopifnot(length(sheet)==1L)
  z <- as.data.table(readxl::read_excel(workbook,sheet=sheet,col_types="text",progress=FALSE))
  z <- z[!is.na(Year)|!is.na(Month)|!is.na(Species)|!is.na(Occurrence)|!is.na(Abundance)]
  z[, `:=`(year=as.integer(num(Year)),month=as.integer(num(Month)), occ=tolower(trimws(Occurrence)),
     label=clean_name(Species), amount=num(Abundance))]
  z[, group := if(sheet_prefix=="Aves")"birds"else"crust"]
  z[, label := harmonise(group,label)]
  z[, date_ok := is.finite(year)&year>=1900L&month%in%seq_len(12L)]
  z[, contradictory := (!is.na(amount)&amount<0) | (occ=="absent"&is.finite(amount)&amount>0) |
     (occ=="present"&amount%in%0)]
  z[is.na(contradictory),contradictory:=FALSE]
  z[, era := if(sheet_prefix=="Aves")fcase(year %between% c(2007L,2010L),"2007–2010",
    year%between%c(2018L,2026L),"2018–2026",default=NA_character_)else"1996–2025"]
  z[, usable := date_ok & !is.na(era) & !is.na(label) & nzchar(label) &
      occ%chin%c("present","absent") & !contradictory]
  z
})
save_local(list(operational=panels,genus=genus_panels,original_rows=records,
  events=events,regional_ledgers=regional_ledgers),"reconstructed-events")
source(file.path(base,"summarise.R"))
