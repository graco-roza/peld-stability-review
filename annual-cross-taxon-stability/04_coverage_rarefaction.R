event_panels <- read_local("event-panels")
eligibility <- read_local("eligibility")
roster <- read_local("rosters")
get_event_rows <- function(panel_id,layer_id="incidence",rule_id="primary_9",period="combined",station_id=NULL) {
  e <- eligibility[panel==panel_id & layer==layer_id & rule==rule_id & season_panel==period]
  if(is.null(station_id)){
    a <- e[roster_member==TRUE,.(valid=all(pass)),by=year][valid==TRUE,year]
    e <- e[year%in%a & roster_member==TRUE & pass==TRUE]
  } else e <- e[station==station_id & pass==TRUE]
  meta <- event_panels[[panel_id]]$meta
  wanted <- if(period=="March") 3L else if(period=="August") 8L else 1:12
  filters <- meta[[paste0(layer_id,"_ok")]] & meta$month%in%wanted &
    paste(meta$station,meta$year)%in%paste(e$station,e$year)
  ids <- which(filters)
  check <- unique(meta[ids,.(station,year)])
  stopifnot(nrow(check)==nrow(e),!anyDuplicated(check),all(meta$sampled[ids]))
  ids
}
make_input <- function(panel, rule="primary_9", period="combined", station_id=NULL) {
  if(panel=="shrimp") return(NULL)
  d <- event_panels[[panel]]
  ix <- get_event_rows(panel,"incidence",rule,period,station_id)
  if(!length(ix)) return(NULL)
  yr <- split(ix,d$meta$year[ix])
  rbindlist(lapply(names(yr),function(y){
    j<-yr[[y]]
    a<-d$occurrence[j,,drop=FALSE]
    stopifnot(all(complete.cases(a)),all(a%in%c(0,1)),!anyDuplicated(d$meta$id[j]))
    total<-colSums(a)
    x<-c(length(j),total[total>0])
    stopifnot(all(x==floor(x)),all(x[-1L]<=x[1L]))
    sc<-if(length(x)>1L) iNEXT:::Chat.Sam(x,x[1]) else NA_real_
    data.table(panel,rule,period,site=if(is.null(station_id)) "region" else station_id,year=as.integer(y),
       events=length(j),stations=uniqueN(d$meta$station[j]),months=uniqueN(d$meta$month[j]),
       seasons=uniqueN(d$meta$season[j]),observed_richness=length(x)-1L,coverage=sc,
       freq=list(x))
  }))
}
inputs <- rbindlist(lapply(setdiff(names(event_panels),"shrimp"),function(g){
  rbindlist(lapply(if(g=="benthos") c("combined","March","August") else "combined",function(p)
    rbindlist(lapply(if(g=="benthos") "primary_9" else c("primary_9","six","ten","complete_12"),
       function(w)make_input(g,w,p)))))
}),fill=TRUE)
inputs[,common_target:=if(all(is.finite(coverage))) min(coverage) else {
  if(any(is.finite(coverage))) min(coverage,na.rm=TRUE) else NA_real_
},by=.(panel,rule,period,site)]
eligible_primary <- inputs[rule=="primary_9" & period=="combined" & is.finite(common_target)]
shared_target <- if(nrow(eligible_primary)) min(eligible_primary$common_target) else NA_real_
run_inext <- function(i) {
  d<-inputs[i]
  freq<-d$freq[[1L]]
  t<-d$coverage
  if(!is.finite(t)||length(freq)<2L) return(list(est=data.table(),curves=data.table()))
  settings<-c(common=d$common_target,coverage80=.80,coverage90=.90,coverage95=.95)
  primary <- d$rule=="primary_9" & d$period=="combined"
  if(primary)settings<-c(settings,shared=shared_target)
  est<-rbindlist(lapply(names(settings),function(target_name){
    target<-settings[[target_name]]
    init<-data.table(setting=target_name,target=target)
    if(!is.finite(target)||target>t+1e-10||target+1e-8<iNEXT:::Chat.Sam(freq,1)||target<=0){
      return(cbind(init,data.table(q=c(0,1,2),estimate=NA_real_,lower=NA_real_,upper=NA_real_,
                                  attained=NA_real_,effort=NA_real_,status="target outside attainable interpolation range")))
    }
    # Estimate at exactly observed effort if target equals observed coverage.
    nboot<-if(primary && target_name=="common") 50 else 0
    estimate_at<-function(nboot)iNEXT::estimateD(freq,q=c(0,1,2),datatype="incidence_freq",
        base=if(abs(target-t)<1e-10)"size" else "coverage",
        level=if(abs(target-t)<1e-10)freq[1] else target,nboot=nboot)
    z<-estimate_at(0)
    boot<-if(nboot>0)tryCatch(estimate_at(nboot),error=function(e)NULL)else NULL
    stopifnot(all(z$t<=freq[1]+1e-7),all(z$Method%in%c("Observed","Rarefaction")))
    cbind(init,data.table(q=z$Order.q,estimate=z$qD,
       lower=if(!is.null(boot))boot$qD.LCL else NA_real_,upper=if(!is.null(boot))boot$qD.UCL else NA_real_,
       interval_status=if(nboot==0)"not requested"else if(is.null(boot))"iNEXT interval failed"else "estimated",
       attained=z$SC,effort=z$t,status=z$Method))
  }),fill=TRUE)
  curves<-data.table()
  if(primary){
    effort_grid<-sort(unique(c(freq[1],round(seq(1,2*freq[1],length.out=30)))))
    curves<-as.data.table(iNEXT::estimateD(freq,q=c(0,1,2),datatype="incidence_freq",
      base="size",level=effort_grid,nboot=0))[,.(effort=t,q=Order.q,method=Method,coverage=SC,diversity=qD)]
  }
  info<-d[,.(panel,year,rule,period,site)]
  if(nrow(est))est<-cbind(info,est)
  if(nrow(curves))curves<-cbind(info,curves)
  list(est=est,curves=curves)
}
div_out <- parallel_map(seq_len(nrow(inputs)),run_inext,workers=workers)
emit(inputs[, -"freq"],"annual-sample-coverage")
hill <- rbindlist(lapply(div_out,"[[","est"),fill=TRUE)
emit(hill,"coverage-standardised-diversity")
emit(rbindlist(lapply(div_out,"[[","curves")),"rarefaction-and-completeness-curves")
save_local(inputs,"incidence-frequency-inputs")
