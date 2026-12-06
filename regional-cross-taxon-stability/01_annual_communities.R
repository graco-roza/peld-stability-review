input_path <- file.path(recon,"_local","reconstructed-events.rds")
if(!file.exists(input_path))stop("Run the reconstruction audit to create the local data: ",input_path)
original <- readRDS(input_path)
roster <- list(phyto=sort(unique(original$operational$phyto$meta$station)),
  larvae=sort(unique(original$operational$larvae$meta$station)),
  eggs=sort(unique(original$operational$eggs$meta$station)),
  benthos=sort(unique(original$operational$benthos$meta$station)),
  fish=setdiff(sort(unique(original$operational$fish$meta$station)),"MARAMBAIA"))
published_effort <- unique(original$original_rows[group%chin%c(quant,"larvae","eggs"),
  .(group,protocol,samplingEffort,sampleSizeUnit,measurementUnit,effort_number)])
emit(published_effort[,.(effort_values=uniqueN(effort_number,na.rm=TRUE)),
  by=.(group,protocol,samplingEffort,sampleSizeUnit,measurementUnit)],"effort-audit")

# Require each station to contribute every nominal period only in the fixed
# sensitivity. Use a separate eligible footprint for the quantitative layer.
fixed_selection <- function(m,g,quantity=FALSE){
  z <- m[station%chin%roster[[g]] & (!quantity|quantity_ok)]
  z <- z[,.(complete=all((if(g=="benthos")c("03","08")else c("summer","autumn","winter","spring"))%chin%period)),
         by=.(year,station)]
  accepted <- z[,.N==length(roster[[g]])&&all(complete),by=year][V1==TRUE,year]
  m$station%chin%roster[[g]] & m$year%in%accepted & (!quantity|m$quantity_ok)
}
make_scenario <- function(family,design){
  sel <- original[[family]][names(roster)]
  lapply(names(sel),function(g){
    p <- sel[[g]]
    m <- p$meta
    include <- !(g=="fish"&m$year%in%c(2020L,2021L)) | design=="available_all"
    if(design=="fixed"){
      iq <- fixed_selection(m,g,TRUE)
      ii <- fixed_selection(m,g)
      # A usable quantity year must independently meet fixed coverage.
      p$meta <- copy(m)
      p$meta[,quantity_ok:=iq]
      include <- include & ii
    }
    subset_panel(p,which(include))
  })|>setNames(names(sel))
}
panels <- list(primary=make_scenario("operational","primary"),genus=make_scenario("genus","primary"),
  fixed=make_scenario("operational","fixed"),available_all=make_scenario("operational","available_all"))
profiles <- lapply(panels,function(x)lapply(Filter(function(p)nrow(p$meta)>0L,x),annualise))
sampling <- rbindlist(lapply(names(profiles),function(s)rbindlist(lapply(names(profiles[[s]]),function(g){
  d<-copy(profiles[[s]][[g]]$support)
  m<-panels[[s]][[g]]$meta
  expected<-if(g=="benthos")2L else 4L
  cc<-m[,.(periods=uniqueN(period),qperiods=uniqueN(period[quantity_ok])),by=.(year,station)]
  cc<-cc[,.(stations_all_periods=sum(periods==expected),qstations_all_periods=sum(qperiods==expected)),by=year]
  d<-merge(d,cc,by="year")
  n_available <- uniqueN(original$operational[[g]]$meta$station)
  d[, `:=`(scenario=s,expected_stations=if(s=="fixed")length(roster[[g]])else n_available,
            expected_periods=expected)]
  d[, `:=`(incomplete=stations_all_periods<expected_stations,
            incomplete_quantitative=abundance_events>0&qstations_all_periods<expected_stations)]
  d
}))))
emit(sampling,"annual-sampling")
save_local(profiles,"annual-community-matrices")
crust_ledger<-original$regional_ledgers$crust[usable==TRUE]
crust_positive<-crust_ledger[occ=="present"]
crust_matrix<-matrix(NA_integer_,nrow=uniqueN(crust_positive$label),ncol=uniqueN(crust_ledger$year),
 dimnames=list(sort(unique(crust_positive$label)),sort(unique(crust_ledger$year))))
crust_matrix[cbind(match(crust_positive$label,rownames(crust_matrix)),match(crust_positive$year,colnames(crust_matrix)))]<-1L
save_local(crust_matrix,"crustacean-detection-matrix")
emit(crust_ledger[,.(recorded_taxa=uniqueN(label[occ=="present"]),documented_months=uniqueN(month),
  event_count=NA_integer_,station_count=NA_integer_,status="Detection evidence; completeness unverified"),
  by=year],"crustacean-detection-support")
# Binned taxa include separately standardised morphology/size counts and
# species/genus determinations. Compare matched occasion sums with the raw
# archive occurrence quantities, separately from independent-total availability.
phyto_raw <- original$original_rows[group=="phyto"]
phyto_ev <- panels$primary$phyto
raw_total <- phyto_raw[,.(density=if(all(is.finite(quantity[status=="present"])))sum(quantity[status=="present"])else NA_real_,
  entries=sum(status=="present")),by=id]
v <- match(phyto_ev$meta$id,raw_total$id)
good <- phyto_ev$meta$quantity_ok
diff_total <- rowSums(phyto_ev$abundance[good,,drop=FALSE])-raw_total$density[v[good]]
stopifnot(all(abs(diff_total)<1e-9*pmax(1,raw_total$density[v[good]])),
  !anyDuplicated(phyto_raw[status=="present",occurrenceID]))
total_file<-Sys.getenv("PELD_VALIDATED_PHYTO_TOTALS")
crosscheck<-data.table(independent_total_events=0L,independent_mean_relative_bias=NA_real_,
                      independent_median_absolute_relative_error=NA_real_,independent_pearson=NA_real_)
if(nzchar(total_file)){
  independent<-fread(total_file)
  stopifnot(all(c("id","cells_per_litre","validated")%in%names(independent)),
    !anyNA(independent$id),!anyDuplicated(independent$id),all(independent$validated==TRUE),
    all(is.finite(independent$cells_per_litre)&independent$cells_per_litre>=0))
  observed<-data.table(id=phyto_ev$meta$id[good],
    reconstructed=rowSums(phyto_ev$abundance[good,,drop=FALSE]))
  z<-merge(independent,observed,by="id")
  pos<-z[cells_per_litre>0]
  crosscheck<-data.table(independent_total_events=nrow(z),
    independent_mean_relative_bias=if(nrow(pos))mean((pos$reconstructed-pos$cells_per_litre)/pos$cells_per_litre)else NA_real_,
    independent_median_absolute_relative_error=if(nrow(pos))median(abs(pos$reconstructed-pos$cells_per_litre)/pos$cells_per_litre)else NA_real_,
    independent_pearson=safe_cor(z$reconstructed,z$cells_per_litre))
}
emit(cbind(data.table(events_checked=sum(good),max_absolute_difference=max(abs(diff_total)),
  labelled_microscopy_bins=uniqueN(phyto_raw[status=="present"&!species_level&!is.na(remarks),operational_taxon]),
  repeated_positive_bins=phyto_raw[status=="present",.N,by=.(id,operational_taxon)][N>1,.N],
  documented_empty_events=sum(good&phyto_ev$meta$id%chin%raw_total[entries==0L,id]),
  criterion="Published separately counted bins plus unique occurrence-quantity links",
  reference="doi:10.5194/essd-14-1015-2022"),crosscheck),"phytoplankton-count-verification")
