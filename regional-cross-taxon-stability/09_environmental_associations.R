basin <- fread(file.path("annual-cross-taxon-stability","results","annual-basin-environment.csv"))
stopifnot(!anyDuplicated(basin$year),all(!is.finite(basin$precipitation)|basin$precip_months==12L))
flow_path<-Sys.getenv("PELD_VALIDATED_DISCHARGE")
basin[,discharge:=NA_real_]
if(nzchar(flow_path)){
  q<-fread(flow_path)
  required<-c("date","discharge_m3s","validated","series_id")
  stopifnot(all(required%in%names(q)),all(q$validated==TRUE),uniqueN(q$series_id)==1L,
    all(is.finite(q$discharge_m3s)&q$discharge_m3s>=0))
  q[,date:=as.IDate(date)]
  stopifnot(!anyNA(q$date),!anyDuplicated(q$date))
  days<-data.table(date=as.IDate(seq(as.Date(paste0(format(min(q$date),"%Y"),"-01-01")),
    as.Date(paste0(format(max(q$date),"%Y"),"-12-31")),by="day")))
  days<-merge(days,q[,.(date,discharge_m3s)],by="date",all.x=TRUE)
  season<-c("summer","summer","autumn","autumn","autumn","winter","winter","winter","spring","spring","spring","summer")
  days[,`:=`(year=as.integer(format(date,"%Y")),season=season[as.integer(format(date,"%m"))])]
  flow<-days[,.(m=if(mean(is.finite(discharge_m3s))>=.8)mean(discharge_m3s,na.rm=TRUE)else NA_real_),
    by=.(year,season)][,.(discharge=if(.N==4&&all(is.finite(m)))mean(m)else NA_real_),by=year]
  basin<-merge(basin[,!"discharge"],flow,by="year",all=TRUE)
}
envvars<-c("salinity","temperature","precipitation","discharge")
emit(data.table(variable=envvars,source=c("Station-specific co-sampled surface water",
  "Station-specific co-sampled surface water","Validated monthly basin reconstruction, hydrological proxy",
  if(nzchar(flow_path))"Validated daily gauge or basin series"else"Unavailable"),
  verified=c(TRUE,TRUE,any(is.finite(basin$precipitation)),any(is.finite(basin$discharge)))),"environmental-source-audit")

archive_water<-original$events[,.(id,salinity,temperature)]
archive_water[!is.finite(salinity)|salinity<0|salinity>45,salinity:=NA_real_]
archive_water[!is.finite(temperature)|temperature<0|temperature>45,temperature:=NA_real_]
environment<-rbindlist(lapply(names(panels),function(s)rbindlist(lapply(names(panels[[s]]),function(g){
  p<-panels[[s]][[g]]
  rbindlist(lapply(c("incidence","abundance"),function(ly){
    m<-p$meta
    if(ly=="abundance")m<-m[quantity_ok==TRUE]
    if(!nrow(m))return(NULL)
    z<-merge(m,archive_water,by="id",all.x=TRUE)
    out<-rbindlist(lapply(split(z,by="year"),function(d){
      exp<-function(v){
        x<-d[is.finite(get(v))]
        if(!nrow(x))return(c(NA_real_,0,0,0))
        c(sum(event_weights(x)*x[[v]]),nrow(x),uniqueN(x$station),uniqueN(x[,.(station,period)]))
      }
      a<-exp("salinity"); b<-exp("temperature")
      data.table(scenario=s,group=g,layer=ly,year=d$year[1],events=nrow(d),stations=uniqueN(d$station),
        footprint=d[,uniqueN(.SD),.SDcols=c("station","period")],
        salinity=a[1],temperature=b[1],salinity_events=a[2],temperature_events=b[2],
        salinity_stations=a[3],temperature_stations=b[3],salinity_station_periods=a[4],temperature_station_periods=b[4])
    }))
    merge(out,basin[,.(year,precipitation,precip_months,discharge)],by="year",all.x=TRUE)
  }))
}))))
environment[, `:=`(incomplete_local=salinity_station_periods<footprint|temperature_station_periods<footprint,
  measured_salinity_average=salinity,measured_temperature_average=temperature,
  local_salinity_supported=salinity_stations>=pmin(stations,2L)&salinity_stations>0,
  local_temperature_supported=temperature_stations>=pmin(stations,2L)&temperature_stations>0)]
# A single measured station is an observation at that site. Withhold it
# from models for a multi-station regional response.
environment[local_salinity_supported==FALSE,salinity:=NA_real_]
environment[local_temperature_supported==FALSE,temperature:=NA_real_]
emit(environment,"annual-environment")
predictor_cor<-rbindlist(lapply(split(environment,by=c("scenario","group","layer")),function(d){
  rbindlist(lapply(combn(envvars,2,simplify=FALSE),function(k){
    z<-d[is.finite(get(k[1]))&is.finite(get(k[2]))]
    data.table(scenario=d$scenario[1],group=d$group[1],layer=d$layer[1],variable_x=k[1],
      variable_y=k[2],years=seqstr(z$year),observations=nrow(z),pearson=safe_cor(z[[k[1]]],z[[k[2]]]))
  }))
}))
emit(predictor_cor,"environmental-predictor-correlations")

env_response<-c("abundance","incidence_q0","incidence_q1","incidence_q2","absolute_abundance","sorensen","bray_sqrt")
pair_response<-env_response
env_join <- function(s,g,m,v){
  d<-all_series[scenario==s&group==g&metric==m&is.finite(value)]
  ly<-if(m%chin%c("abundance","absolute_abundance","bray_sqrt"))"abundance"else"incidence"
  p<-environment[scenario==s&group==g&layer==ly,.(year,current=get(v))]
  z<-merge(d,p,by="year")
  if(m%chin%c("absolute_abundance","sorensen","bray_sqrt")){
    setnames(p,c("year","current"),c("first_year","prior"))
    z<-merge(z,p,by="first_year")
    z[,predictor:=abs(current-prior)]
  } else z[,predictor:=current]
  z[is.finite(predictor)][order(year)]
}
fit_univariate <- function(y,p) {
  dy<-y-mean(y); dx<-p-mean(p)
  sx<-sum(dx*dx); sy<-sum(dy*dy)
  if(length(y)<3L || sx<=1e-24||sy<=1e-24)
    return(list(beta=NA_real_,residual=rep(NA_real_,length(y))))
  cross<-sum(dx*dy)
  list(beta=cross/sqrt(sx*sy),residual=(dy-cross/sx*dx)/sqrt(sy/(length(y)-1L)))
}
fit_scenario <- function(s) {
coef_rows<-list(); adj_rows<-list()
for(m in env_response)for(v in envvars){
  if(v=="discharge"&&!nzchar(flow_path))next
  local_env<-setNames(lapply(names(roster),function(g)env_join(s,g,m,v)),names(roster))
  for(w in c("prespecified","full")){
    d<-if(w=="full")local_env else lapply(local_env,period_subset,window=h4_window(m))
    for(g in names(d)){
      z<-d[[g]]
      q<-if(nrow(z)>=10L)bootstrap(z$year,function(i)c(beta=fit_univariate(z$value[i],z$predictor[i])$beta)) else
        data.table(metric="beta",estimate=NA_real_,lower=NA_real_,upper=NA_real_,boot_valid=0L)
      coef_rows[[length(coef_rows)+1L]]<-q[,`:=`(scenario=s,group=g,response=m,variable=v,window=w,
        years=seqstr(z$year),first_years=seqstr(z$first_year),observations=nrow(z),events=sum(z$events_used),
        stations_min=range_or_na(z$stations_used),stations_max=max_or_na(z$stations_used),status=support_class(nrow(z)))]
    }
    for(gr in pair_list){
      if(any(!gr%chin%names(d)))next
      x<-d[[gr[1]]][,.(year,first_year,x=value,px=predictor,events_x=events_used,stations_x=stations_used)]
      y<-d[[gr[2]]][,.(year,first_year,y=value,py=predictor,events_y=events_used,stations_y=stations_used)]
      z<-merge(x,y,by=c("first_year","year"))
      method<-metric_methods[[m]]
      f<-function(i){
        a<-fit_univariate(z$x[i],z$px[i]);b<-fit_univariate(z$y[i],z$py[i])
        r0<-safe_cor(z$x[i],z$y[i],method);r1<-safe_cor(a$residual,b$residual,method)
        c(observed=r0,residual=r1,difference=r0-r1)
      }
      q<-if(nrow(z)>=10L)bootstrap(z$year,f)else
        data.table(metric=c("observed","residual","difference"),estimate=NA_real_,lower=NA_real_,upper=NA_real_,boot_valid=0L)
      adj_rows[[length(adj_rows)+1L]]<-q[,`:=`(scenario=s,group_x=gr[1],group_y=gr[2],response=m,
        variable=v,window=w,observations=nrow(z),years=seqstr(z$year),first_years=seqstr(z$first_year),
        events_x=sum(z$events_x),events_y=sum(z$events_y),status=support_class(nrow(z)),
        stations_x_min=range_or_na(z$stations_x),stations_x_max=max_or_na(z$stations_x),
        stations_y_min=range_or_na(z$stations_y),stations_y_max=max_or_na(z$stations_y))]
    }
  }
}
list(coefficients=rbindlist(coef_rows),adjusted=rbindlist(adj_rows))
}
jobs<-names(panels)
workers<-as.integer(Sys.getenv("PELD_REGIONAL_WORKERS","4"))
stopifnot(is.finite(workers)&&workers>=1L)
fits<-if(.Platform$OS.type!="windows"&&workers>1L)
  parallel::mclapply(jobs,fit_scenario,mc.cores=min(workers,length(jobs)),mc.set.seed=FALSE)else
  lapply(jobs,fit_scenario)
if(any(vapply(fits,inherits,logical(1),"try-error")))stop("Environmental scenario failed")
env_coeff<-rbindlist(lapply(fits,"[[","coefficients"))
env_adjusted<-rbindlist(lapply(fits,"[[","adjusted"))
emit(env_coeff,"environmental-associations")
emit(env_adjusted,"h4-environmental-adjustment")
