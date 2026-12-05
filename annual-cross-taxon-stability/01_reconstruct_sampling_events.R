# Reuse the reviewed archive reader and taxonomic crosswalk, from raw inputs.
# Redirect all its writes into this run's ignored ingest directory.
sandbox <- new.env()
sandbox$project <- project; sandbox$archives <- archives
sandbox$base <- file.path(local,"ingest")
sys.source(file.path(anc,"common.R"),envir=sandbox)
for (step in c("01_prepare_biological_data.R","02_prepare_environmental_data.R")) {
  sys.source(file.path(anc,step),envir=sandbox)
}
for (e in parse(file.path(anc,"03_calculate_stability_metrics.R"))) {
  if (is.call(e) && identical(e[[1]],as.name("<-")) && identical(e[[2]],as.name("event_object"))) eval(e,sandbox)
}
sandbox$records <- sandbox$read_local("biological-records")
sandbox$environment <- sandbox$read_local("environment-events")
sandbox$scale_c <- scale_c
source_rows <- sandbox$records
ev <- sandbox$read_local("biological-events")
stopifnot(!anyDuplicated(ev,by="id"))
source_rows[, `:=`(year=as.integer(format(date,"%Y")),month=as.integer(format(date,"%m")),
  sampling_depth_m=if("minimumDepthInMeters"%in%names(source_rows)) num(minimumDepthInMeters) else NA_real_)]
source_rows[, `:=`(season=seas(month), stage=life_stage,
   gear=fcase(group=="phyto","quantitative bucket and Utermöhl microscopy",
      group=="zoo"&grepl("coastal",protocol),"200 µm coastal frame",
      group=="zoo","200 µm estuarine bongo fraction",
      group%chin%c("larvae","eggs"),"flowmeter-equipped shore surface tow",
      group=="benthos","10 cm PVC corer",default="shallow beach seine"),
   quantity_unit=fcase(group=="phyto","cells/L",group=="zoo","individuals/m³",
      group%chin%c("fish","shrimp"),"individuals/haul",default=NA_character_),
   source_archive=fcase(group%chin%c("larvae","eggs"),"ichthyo",default=group),
   data_quality=fcase(is.na(accepted),"unresolved species identification",
     status=="absent","recorded non-detection",!is.finite(observed),"missing measured quantity",
     default="detected"))]
stopifnot(!any(source_rows[status=="present"&is.finite(observed),observed<=0]))
save_local(source_rows[,.(group,accepted,original_name,taxon_authority,rank,id,date,year,month,season,
    station,latitude,longitude,habitat,sampling_depth_m,protocol,gear,samplingProtocol,
    samplingEffort,effort_number,sampleSizeUnit,observed,standard,measurementUnit,quantity_unit,
    status,stage,source_archive,data_quality,salinity,temperature,chlorophyll)],"harmonised-observations")
file.copy(file.path(sandbox$base,"results",c("exclusions.csv","record-and-protocol-audit.csv",
  "analysis-gates.csv","station-inventory.csv","environment-coverage.csv")),out,overwrite=TRUE)
save_local(ev,"archive-events")
save_local(sandbox$environment,"environment-events")
records <- source_rows[!is.na(group) & !(group=="zoo" & life_stage%chin%c("egg","larvae")) & group!="eggs"]
records[, panel := fifelse(group=="zoo" & grepl("coastal",protocol),"zoo_coast",group)]
objects <- list()
restore <- list()
raw_species <- sandbox$records
for (panel_id in unique(records$panel)) {
  d <- records[panel==panel_id]
  p <- sandbox$event_object(copy(d),"species")
  if(is.null(p)) next
  # The archive explicitly records which resolved taxa were checked but
  # undetected in the quantitative census. Restore those observed taxon zeros
  # only, after guarding against positive entries under the same accepted name.
  # A higher-rank positive bin is not redistributed among named species.
  x <- d[!is.na(accepted),.(negative=all(status=="absent"),
                           zero_verified=all(!is.finite(observed)|observed==0)),by=.(id,accepted)]
  x <- x[negative==TRUE & zero_verified==TRUE & accepted%chin%colnames(p$occurrence)]
  at <- cbind(match(x$id,p$meta$id),match(x$accepted,colnames(p$occurrence)))
  stopifnot(all(complete.cases(at)))
  missing <- is.na(p$occurrence[at])
  p$occurrence[at[missing,,drop=FALSE]] <- 0L
  supported <- panel_id%chin%c("phyto","zoo","zoo_coast","fish","shrimp")
  if(supported) p$abundance[at[missing,,drop=FALSE]] <- 0
  stopifnot(!anyDuplicated(p$meta$id),all(p$occurrence%in%c(0,1,NA)))
  p$meta[, `:=`(season=seas(month), panel=panel_id, incidence_ok=complete.cases(p$occurrence),
                abundance_ok=if(supported) complete.cases(p$abundance) else FALSE)]
  p$meta[, abundance_ok:=abundance_ok & incidence_ok]
  p$meta[, sampled:=TRUE]
  p$meta[, chl:=d$chlorophyll[match(id,d$id)]]
  p$meta[, `:=`(all_bins_ok=supported & is.finite(aggregate_abundance),
               chlorophyll_ok=panel_id=="phyto" & is.finite(chl))]
  # Independent reconstruction of the aggregate over all disjoint archive bins.
  total <- d[,.(total=if(any(status=="present")) {
    if(all(is.finite(standard[status=="present"])))sum(standard[status=="present"]) else NA_real_
  } else if(all(status=="absent") && all(is.finite(standard))) 0 else NA_real_),by=id]
  b <- p$meta[all_bins_ok==TRUE]
  stopifnot(all(abs(b$aggregate_abundance-total$total[match(b$id,total$id)]) < 1e-7*pmax(1,b$aggregate_abundance)))

  # Retain exact event totals of named species; a separately reported aggregate
  # over all bins is not the denominator for the population decomposition.
  named <- d[status=="present" & !is.na(accepted) & accepted%chin%colnames(p$abundance),
    .(species_total=if (all(is.finite(standard))) sum(standard) else NA_real_),by=id]
  p$meta[, named_total:=named$species_total[match(id,named$id)]]
  p$meta[abundance_ok==TRUE & is.na(named_total) & rowSums(p$abundance,na.rm=TRUE)==0,named_total:=0]
  sums <- rowSums(p$abundance)
  pass <- which(p$meta$abundance_ok)
  stopifnot(all(is.finite(p$meta$named_total[pass])),all(abs(sums[pass]-p$meta$named_total[pass]) < 1e-7*pmax(1,sums[pass])))
  restore[[panel_id]] <- p$meta[,.(panel=panel_id,events=.N, explicit_species_nondetections_restored=sum(missing),
      unresolved_incidence_events=sum(!incidence_ok),missing_or_unresolved_abundance_events=sum(!abundance_ok),
      events_complete_incidence=sum(incidence_ok),events_complete_abundance=sum(abundance_ok))]
  objects[[panel_id]] <- p
}
save_local(objects,"event-panels")
emit(rbindlist(restore),"incidence-and-quantity-validation")
regional <- sandbox$read_local("unverified-regional-sources")
bird <- regional$aves
emit(rbindlist(lapply(list(early=c("2007-01","2010-12"),late=c("2018-01","2026-03")),function(lim){
 m<-rownames(bird)[rownames(bird)>=lim[1]&rownames(bird)<=lim[2]]
 data.table(start=lim[1],end=lim[2],monthly_rows=length(m),years=uniqueN(substr(m,1,4)),
   decision="Unverified visit-level checklist coverage; no incidence-frequency or abundance analysis")
})), "bird-periods")
emit(data.table(group=c("phyto","zoo","zoo_coast","larvae","eggs","benthos","fish","shrimp","birds","crust"),
  transformation=c("Retain verified quantitative archive cells/L; independently sum all measured identification bins for aggregate concentration",
    "Retain published 200 µm bongo densities as individuals/m³","Retain published 200 µm coastal-frame densities as individuals/m³",
    "Retain identified larval incidence only; never divide an unresolved abundance field by volume",
    "Preserve egg-stage provenance; aggregate density blocked by unresolved quantity scale",
    "Retain fixed corer incidence by March and August; density blocked by unresolved sampled area and pooling",
    "Divide documented pooled five-haul count by five; reject event-date conflicts",
    "Divide documented pooled five-haul count by five; separate single-population series",
    "Keep both monitoring periods separate; visits and census effort unverified",
    "Retain feasibility audit; completed multispecies surveys unverified"),
  order=seq_len(10)),"quantity-transformation-log")
