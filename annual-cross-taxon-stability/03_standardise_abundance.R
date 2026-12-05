event_panels <- read_local("event-panels")
harmonised <- read_local("harmonised-observations")
allowed <- c(phyto="cells/L",zoo="individuals/m³",fish="individuals/haul",shrimp="individuals/haul")
quant <- harmonised[is.finite(standard)]
stopifnot(all(quant$quantity_unit==allowed[quant$group]))
stopifnot(!any(quant$standard<0),!any(quant[status=="absent",standard>0]))
stopifnot(all(quant[group%chin%c("fish","shrimp"),effort_number==60 & tolower(samplingEffort)=="five hauls"]))
emit(quant[,.(records=.N,events=uniqueN(id),effort_min=min(effort_number,na.rm=TRUE),
    effort_max=max(effort_number,na.rm=TRUE)),by=.(group,protocol,quantity_unit,sampleSizeUnit)],"quantitative-unit-audit")

# Event weights sum to one per station-year. Events in a month are averaged
# before months, seasons and stations receive equal weights at their scale.
weights_for <- function(meta) {
  stopifnot(nrow(meta)>0L, all(meta$sampled),!anyDuplicated(meta$id),
            uniqueN(meta$protocol)==1L)
  meta <- copy(meta)
  if(all(meta$panel%chin%c("fish","shrimp"))) {
    effort <- 5
    meta[,event_w:=effort/sum(rep(effort,.N)),by=.(station,year,month)]
  } else meta[,event_w:=1/.N,by=.(station,year,month)]
  meta[,month_w:=1/uniqueN(month),by=.(station,year,season)]
  meta[,season_w:=1/uniqueN(season),by=.(station,year)]
  meta[,station_w:=1/uniqueN(station),by=year]
  w <- with(meta,event_w*month_w*season_w*station_w)
  stopifnot(all(abs(tapply(w, meta$year, sum)-1)<1e-10))
  w
}
weighted_vector <- function(meta,x) {
  stopifnot(nrow(meta)==nrow(x),all(complete.cases(x)),all(x>=0))
  drop(crossprod(weights_for(meta),x))
}
