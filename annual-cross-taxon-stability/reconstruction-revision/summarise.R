source(file.path(base,"sampling.R"))
prior_rosters <- fread(file.path("annual-cross-taxon-stability","results","station-rosters.csv"))
previous <- fread(file.path("annual-cross-taxon-stability","results","annual-retention.csv"))
panel_audit <- list()
annual_support <- list()
strict_support <- list()
annual_objects <- list()
for (g in names(panels)) {
  p <- panels[[g]]
  a <- annualise(p)
  g1 <- annualise(genus_panels[[g]])
  annual_objects[[g]] <- list(operational=a,genus=g1)
  m <- p$meta
  legacy_group <- if(g %chin% c("larvae","eggs"))"ichthyo"else g
  e <- events[group==legacy_group]
  audit <- data.table(group=g, evidence="Verified archive community events", first=as.character(min(m$date)), last=as.character(max(m$date)),
    operational_taxa=ncol(p$incidence), genus_sensitivity_taxa=ncol(genus_panels[[g]]$incidence),
    recorded_species_taxa=uniqueN(records[group==g&status=="present"&species_level,operational_taxon],na.rm=TRUE),
    verified_archive_event_metadata=nrow(e), recovered_events=nrow(m),
    direct_stage_or_programme_records=sum(m$direct_stage_record),
    paired_stage_nondetections=sum(!m$direct_stage_record), recovered_stations=uniqueN(m$station),
    observed_months=uniqueN(format(m$date,"%Y-%m")), annual_communities=ncol(a$incidence),
    quantitative_events=sum(m$quantity_ok), quantitative_years=sum(a$support$abundance_events>0),
    descriptive_detection_years=ncol(a$incidence))
  if(g %chin% c("larvae","eggs")) audit[, evidence := "Both stages sorted in verified completed biological tows"]
  panel_audit[[g]] <- audit
  annual_support[[g]] <- a$support
  # Apply the published strict spatial/seasonal rules to the new taxonomy.
  for (response_layer in c("incidence","abundance")) {
    if(g=="shrimp"&&response_layer=="incidence")next
    ids <- if(response_layer=="abundance")which(m$quantity_ok)else seq_len(nrow(m))
    sites <- prior_rosters[panel == if(g=="eggs")"larvae"else g,station]
    if(!length(sites))sites<-sort(unique(m$station))
    d <- strict_calendar(m[ids],sites,benthic=g=="benthos")
    old <- previous[panel==g&rule=="primary_9"&season_panel=="combined"&layer==response_layer,years_all_stations]
    strict_support[[paste(g,response_layer)]] <- data.table(group=g,response=response_layer,old_strict_years=if(length(old))old else NA_integer_,
      revised_strict_years=sum(d$complete),revised_available_years=uniqueN(m$year[ids]),
      revised_strict_events=sum(d[complete==TRUE,events]),revised_strict_station_roster=length(sites))
  }
}
regional_audit <- list()
regional_annual <- list()
for (g in names(regional_ledgers)) {
  d <- regional_ledgers[[g]]
  emit(d[,.(rows=.N,dated_rows=sum(date_ok),missing_or_invalid_date=sum(!date_ok),
    contradictory_rows=sum(contradictory),rows_used_for_dated_evidence=sum(usable)),
    by=.(group,era)],paste0(g,"-regional-input-diagnostics"))
  for(window in unique(na.omit(d$era))){
    d0 <- d[era==window&usable==TRUE]
    pos <- d0[occ=="present"]
    yr <- sort(unique(d0$year))
    regional_audit[[paste(g,window)]] <- data.table(group=g,era=window,
      evidence="Regional workbook evidence with unverified event effort",
      first=min(sprintf("%04d-%02d",d0$year,d0$month)),last=max(sprintf("%04d-%02d",d0$year,d0$month)),
      operational_taxa=uniqueN(pos$label),genus_sensitivity_taxa=uniqueN(sub(" .*","",pos$label)),
      recorded_species_taxa=uniqueN(pos$label),verified_archive_event_metadata=NA_integer_,
      recovered_events=NA_integer_,recovered_stations=NA_integer_,
      observed_months=uniqueN(d0[,.(year,month)]),annual_communities=0L,
      quantitative_events=0L,quantitative_years=0L,descriptive_detection_years=uniqueN(pos$year))
    regional_annual[[paste(g,window)]] <- d0[,.(dated_months=uniqueN(month),
      months_with_reported_detections=uniqueN(month[occ=="present"]),
      recorded_detected_taxa=uniqueN(label[occ=="present"]),
      explicitly_recorded_absence_rows=sum(occ=="absent"),
      verified_survey_events=NA_integer_, verified_stations=NA_integer_),by=.(group,era,year)]
    # Store detections and explicit absences separately. Never fill unobserved
    # taxa, months or years with zeros in these otherwise unverified ledgers.
    taxa <- sort(unique(pos$label))
    x <- matrix(NA_integer_,nrow=length(taxa),ncol=length(yr),dimnames=list(taxa,yr))
    x[cbind(match(pos$label,taxa),match(pos$year,yr))] <- 1L
    annual_objects[[paste(g,window)]] <- x
  }
}
save_local(annual_objects,"annual-reconstruction")
# Build an effort-matched analytical input for each consecutive-year pair,
# leaving inference and repeated draws to the separate ecological workflow.
matched_inputs <- list()
matched_support <- list()
for(g in names(panels)){
  p <- panels[[g]]
  yr <- sort(unique(p$meta$year))
  for(i in which(diff(yr)==1L))for(layer in c("incidence","abundance")){
    if(g=="shrimp"&&layer=="incidence")next
    yy <- yr[c(i,i+1L)]
    key <- paste(g,layer,yy[1L],sep="/")
    input <- balanced_profiles(p,yy,replicates=1L,quantitative=layer=="abundance")
    if(!is.null(input))matched_inputs[[key]] <- input[[1L]]
    q <- if(is.null(input))NULL else input[[1L]]$support
    matched_support[[key]] <- data.table(group=g,response=layer,first_year=yy[1L],second_year=yy[2L],
      events_per_year=if(is.null(q))0L else q$events[1L],
      stations_per_year=if(is.null(q))0L else q$stations[1L],
      sampled_months_per_year=if(is.null(q))0L else q$months[1L])
  }
}
save_local(matched_inputs,"matched-composition-inputs")
emit(rbindlist(matched_support),"matched-composition-support")
emit(rbindlist(c(panel_audit,regional_audit),fill=TRUE),"recovery-by-programme")
emit(rbindlist(annual_support),"annual-sampling-support")
emit(rbindlist(regional_annual),"regional-detection-calendar")
emit(rbindlist(strict_support),"strict-panel-sensitivity")
positive <- records[status=="present"]
rank_year <- positive[,.(rows=.N, events=uniqueN(id),taxa=uniqueN(operational_taxon,na.rm=TRUE)),by=.(group,year,rank=rank_clean)]
emit(rank_year,"identification-ranks-by-year")
resolution <- positive[,.(detections=.N, species_detections=sum(species_level),
  species_fraction=mean(species_level), high_rank_fraction=mean(!rank_clean%chin%c("species","subspecies","genus")),
  quantified_species_fraction=if(any(is.finite(quantity))&&sum(quantity,na.rm=TRUE)>0)
    sum(quantity[species_level],na.rm=TRUE)/sum(quantity,na.rm=TRUE)else NA_real_),by=.(group,year)]
emit(resolution,"identification-completeness-by-year")
# Calendar diagnostics use event-level fractions so record-rich samples do
# not automatically dominate the trend. Slopes are descriptive only.
per_event <- positive[,.(fraction=mean(species_level)),by=.(group,year,id)]
rank_check <- per_event[,{
  a <- .SD[,.(level=mean(fraction)),by=year][order(year)]
  trend <- if(nrow(a)>=3L)unname(coef(lm(level~year,data=a))[2L])*10 else NA_real_
  .(years=nrow(a), first_year=min(a$year),last_year=max(a$year),first_year_fraction=a$level[1L],
    last_year_fraction=tail(a$level,1L),min_year_fraction=min(a$level),max_year_fraction=max(a$level),
    change_per_decade=trend)
},by=group]
emit(rank_check,"identification-resolution-check")
repeat_bins <- positive[!is.na(operational_taxon),.(rows=.N),by=.(group,year,id,operational_taxon)][rows>1L]
emit(repeat_bins[,.(repeated_positive_bin_events=uniqueN(id),bins=.N),by=.(group,year)],"repeated-bin-diagnostic")
# Include missing biological coverage for stage records and archive-only events.
coverage <- panel_audit
emit(rbindlist(list(
  data.table(decision="Exclude zooplankton and aquatic vegetation from the revised primary design",
    scientific_basis="Researcher-defined programme scope and heterogeneous zooplankton identification",scope="both programmes"),
  data.table(decision="Keep documented event metadata without creating a zero community",
    scientific_basis="No usable taxon records or independently confirmed zero census",
    scope="13 phytoplankton, 503 ichthyoplankton (neither stage) and 45 fish events after source validation"),
  data.table(decision="Do not model larval or egg abundance as constant-effort catch",
    scientific_basis="Variable flowmeter volume and unresolved exported count versus density scale",
    scope=paste(coverage$larvae$recovered_events,"paired-stage tows retained for incidence")),
  data.table(decision="Recover verified non-detections in the paired ichthyoplankton stage",
    scientific_basis="Published laboratory protocol sorts both stages. A biological record from either stage confirms processing.",
    scope=paste(coverage$larvae$paired_stage_nondetections,"larval and",coverage$eggs$paired_stage_nondetections,"egg-stage non-detection events")),
  data.table(decision="Flag inconsistent benthic quantity scale while retaining incidence",
    scientific_basis="Fractional abundance values concentrated in two calendar years under identical archive effort labels",
    scope=paste("Quantities held aside in",paste(review_years,collapse=" and "),"/",sum(!panels$benthos$meta$quantity_ok),"event quantities")),
  data.table(decision="Retain dates and detections for birds and multispecies crustaceans",
    scientific_basis="No independent visit or station key. No estimated rarefaction or effort-standardised profiles.",
    scope="Only regional evidence profiles retained from the workbook"),
  data.table(decision="Retain higher-rank archive bins and collapse repeated bins within events",
    scientific_basis="An occurrence key links each recorded quantity to its sorted bin. Duplicate canonical labels contribute one incidence.",
    scope="All original-resolution archive events with biological rows retained. Repeated positive quantities flagged separately")
),fill=TRUE),"reconstruction-decisions")
