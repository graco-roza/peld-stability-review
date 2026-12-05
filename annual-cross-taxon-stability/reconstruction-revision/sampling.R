# The same weighting rule applies in every year. Missed station/period cells
# carry no weight. Resulting changes in sampling footprints remain visible.
event_weights <- function(meta) {
  stopifnot(nrow(meta)>0L, !anyDuplicated(meta$id), uniqueN(meta$protocol)==1L)
  z <- copy(meta)
  z[,w_event:=1/.N,by=.(year,station,month)]
  z[,w_month:=1/uniqueN(month),by=.(year,station,period)]
  z[,w_period:=1/uniqueN(period),by=.(year,station)]
  z[,w_station:=1/uniqueN(station),by=year]
  z[,w_event*w_month*w_period*w_station]
}
annualise <- function(panel) {
  m <- panel$meta
  samples <- split(seq_len(nrow(m)),m$year)
  mean_quantity <- function(j) {
    j <- j[m$quantity_ok[j]]
    q <- panel$abundance[j,,drop=FALSE]
    if(!length(j))return(rep(NA_real_,ncol(q)))
    w <- event_weights(m[j])
    estimate <- drop(crossprod(w,q))
    stopifnot(abs(sum(w)-1)<1e-10,
      abs(sum(estimate)-sum(w*rowSums(q)))<1e-8*pmax(1,sum(estimate)))
    estimate
  }
  as_profile <- function(l) {
    z <- do.call(rbind,l)
    dimnames(z) <- list(names(samples),colnames(panel$incidence))
    t(z)
  }
  inc <- as_profile(lapply(samples,function(i)colSums(panel$incidence[i,,drop=FALSE])))
  abundance <- as_profile(lapply(samples,mean_quantity))
  support <- m[,.(events=.N, stations=uniqueN(station),months=uniqueN(month),periods=uniqueN(period),
    abundance_events=sum(quantity_ok),abundance_stations=uniqueN(station[quantity_ok]),
    abundance_months=uniqueN(month[quantity_ok]),abundance_periods=uniqueN(period[quantity_ok]),
    footprint=paste(sort(unique(station)),collapse=";")),by=.(group,year)]
  list(incidence=inc,abundance=abundance,support=support)
}
strict_calendar <- function(m,sites,benthic) {
  if(!nrow(m))return(data.table(complete=logical(),events=integer()))
  z <- m[station%chin%sites,.(eligible=if(benthic)all(c(3L,8L)%in%month)else
    uniqueN(month)>=9L && all(table(factor(period[!duplicated(month)],
        levels=c("summer","autumn","winter","spring")))>=2L),events=.N),by=.(year,station)]
  z[,.(complete=.N==length(sites)&&all(eligible),events=sum(events)),by=year]
}
# Incidence coverage is conditioned on actual independent sampling events.
# This function prepares later rarefaction without estimating a metric here.
coverage_input <- function(panel) {
  m <- panel$meta
  lapply(split(seq_len(nrow(m)),m$year),function(i){
    y <- panel$incidence[i,,drop=FALSE]
    stopifnot(all(y%in%0:1), !any(m$incomplete_labels[i]))
    obs <- colSums(y)
    c(nrow(y),obs[obs>0])
  })
}
coverage_diversity <- function(panel) {
  f <- coverage_input(panel)
  cover <- vapply(f,function(x)if(length(x)>1L&&x[1L]>1L)
    iNEXT:::Chat.Sam(x,x[1L])else NA_real_,numeric(1))
  target <- if(any(is.finite(cover)))min(cover,na.rm=TRUE)else NA_real_
  rbindlist(lapply(names(f),function(y){
    x <- f[[y]]
    d <- data.table(year=as.integer(y),events=x[1L],observed_coverage=cover[[y]],target=target)
    if(!is.finite(cover[[y]])||target<iNEXT:::Chat.Sam(x,1L)-1e-8)
      return(cbind(d,data.table(status="No attainable interpolation",q=c(0,1,2),diversity=NA_real_)))
    at_observed <- abs(target-cover[[y]])<1e-10
    q <- iNEXT::estimateD(x,q=c(0,1,2),datatype="incidence_freq",
      base=if(at_observed)"size"else"coverage",level=if(at_observed)x[1L]else target,nboot=0L)
    stopifnot(all(q$t<=x[1L]+1e-8))
    cbind(d,data.table(status=q$Method,q=q$Order.q,diversity=q$qD))
  }))
}
# Comparisons use only station/month strata sampled in the requested years.
# All original events remain in the primary annual profiles.
balanced_profiles <- function(panel,years,replicates=999L,seed=2026L,quantitative=FALSE) {
  m <- copy(panel$meta)
  m[, row_index:=.I]
  d <- m[year%in%years & (!quantitative|quantity_ok)]
  if (!nrow(d)) return(NULL)
  d[,stratum:=paste(station,month)]
  overlap <- d[,.(eligible_years=uniqueN(year),per_year_min=min(table(year))),by=stratum]
  eligible <- overlap[eligible_years==length(years)]
  if(!nrow(eligible))return(NULL)
  d <- d[stratum %chin% eligible$stratum]
  strata <- d[,.(ix=list(row_index)),by=.(stratum,year)]
  strata[,n:=eligible$per_year_min[match(stratum,eligible$stratum)]]
  set.seed(seed)
  replicate(replicates,{
    ii<-unlist(Map(function(i,n)i[sample.int(length(i),n)],strata$ix,strata$n),use.names=FALSE)
    sample<-list(meta=m[ii],incidence=panel$incidence[ii,,drop=FALSE],abundance=panel$abundance[ii,,drop=FALSE])
    a<-annualise(sample)
    stopifnot(length(unique(a$support$events))==1L,all(a$support$year%in%years))
    a
  },simplify=FALSE)
}
