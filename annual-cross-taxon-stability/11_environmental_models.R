climate_path <- list.files(project,pattern="_clima_mensal[.]csv$",full.names=TRUE,recursive=TRUE)
stopifnot(length(climate_path)==1L)
climate <- fread(climate_path)
stopifnot(!anyDuplicated(climate,by=c("Year","Month")))
annual_climate <- climate[,.(precipitation=if(uniqueN(Month)==12L&&all(is.finite(Precip_ANA_BR_mm)))sum(Precip_ANA_BR_mm)else NA_real_,
    precip_months=sum(is.finite(Precip_ANA_BR_mm)),oni_months=sum(is.finite(ONI_NOAA_C)),
    ENSO=if(uniqueN(Month)==12L&&all(is.finite(ONI_NOAA_C)))mean(tapply(ONI_NOAA_C,seas(Month),mean))else NA_real_),by=.(year=Year)]
flow_path <- Sys.getenv("PELD_VALIDATED_DISCHARGE")
hydrology <- if(nzchar(flow_path))"discharge"else"precipitation"
annual_climate[, `:=`(discharge=NA_real_,discharge_days=0L)]
if(nzchar(flow_path)){
  flow<-fread(flow_path); flow[,date:=as.IDate(date)]
  stopifnot(!anyNA(flow$date),!anyDuplicated(flow$date),uniqueN(flow$series_id)==1L,all(flow$validated==TRUE),
            all(is.finite(flow$discharge_m3s)&flow$discharge_m3s>=0))
  daily<-data.table(date=as.IDate(seq(as.Date(paste0(min(annual_climate$year),"-01-01")),
      as.Date(paste0(max(annual_climate$year),"-12-31")),by="day")))
  daily<-merge(daily,flow[,.(date,discharge_m3s)],by="date",all.x=TRUE)
  daily[, `:=`(year=as.integer(format(date,"%Y")),season=seas(as.integer(format(date,"%m"))))]
  f<-daily[,.(n=sum(is.finite(discharge_m3s)),mean=if(mean(is.finite(discharge_m3s))>=.8)mn(discharge_m3s)else NA_real_),by=.(year,season)]
  f<-f[,.(discharge=if(.N==4L&&all(is.finite(mean)))mean(mean)else NA_real_,discharge_days=sum(n)),by=year]
  annual_climate[f,on="year", `:=`(discharge=i.discharge,discharge_days=i.discharge_days)]
}
event_environment <- read_local("environment-events")
annual_environment <- rbindlist(lapply(names(event_panels),function(g){
  d<-event_panels[[g]]
  keep<-if(g=="phyto")"all_bins"else if(g%chin%c("fish","shrimp","zoo","zoo_coast"))"abundance"else"incidence"
  id<-get_event_rows(g,keep)
  if(!length(id))return(NULL)
  d<-copy(d$meta[id])
  d[event_environment,on="id",`:=`(salinity=i.salinity,temperature=i.temperature)]
  d[,{
    current_year<-.BY$year
    exposure<-function(v){
      rows<-is.finite(.SD[[v]])
      if(!any(rows))return(c(NA_real_,NA_real_))
      obs<-copy(.SD[rows])
      obs[, `:=`(year=current_year,panel=g)]
      info<-obs[,.(months=uniqueN(month),season_min=min(table(factor(season,levels=unique(seas(1:12)))[!duplicated(month)]))),by=station]
      if(nrow(info)!=length(roster[[g]]) ||
          (g=="benthos" && any(info$months!=2L)) ||
          (g!="benthos" && any(info$months<9L|info$season_min<2L)))return(c(NA_real_,NA_real_))
      w<-weights_for(obs); x<-obs[[v]]; m<-sum(w*x)
      c(m,if(sum(w^2)<1)sqrt(sum(w*(x-m)^2)/(1-sum(w^2)))else NA_real_)
    }
    salt<-exposure("salinity"); temp<-exposure("temperature")
    .(salinity=salt[1],salinity_sd=salt[2],temperature=temp[1],
      salinity_events=sum(is.finite(salinity)),temperature_events=sum(is.finite(temperature)),
      exposure_footprint=keep,biological_events=.N,stations=uniqueN(station))
  },by=.(panel,year)]
}),fill=TRUE)
annual_environment <- merge(annual_environment,annual_climate,by="year",all.x=TRUE)
annual_environment[, `:=`(complete_local=is.finite(salinity)&is.finite(temperature),
  hydrological_predictor=hydrology,hydrological_complete=is.finite(get(hydrology)))]
emit(annual_climate,"annual-basin-environment")
emit(annual_environment,"annual-environmental-coverage")
envvars <- c("salinity","temperature",hydrology)
annual_environment_data <- merge(annual_responses[response%chin%c("total","q0","q1","q2")],
                      annual_environment[,c("panel","year",envvars),with=FALSE],by=c("panel","year"))
predictor_overlap<-rbindlist(lapply(split(annual_environment,by="panel"),function(d){
  rbindlist(lapply(combn(envvars,2,simplify=FALSE),function(k){
    z<-d[complete.cases(d[,..k])]
    a<-z[[k[1]]]; b<-z[[k[2]]]
    rho<-safe_cor(a,b)
    data.table(panel=d$panel[1],predictor_x=k[1],predictor_y=k[2],years=nrow(z),pearson=rho,
               strong_collinearity=if(is.finite(rho))abs(rho)>=.8 else NA)
  }))
}))
emit(predictor_overlap,"environmental-predictor-correlations")
fit_env <- function(y,X,train=seq_along(y),test=seq_along(y)) {
  X<-as.matrix(X); sd_x<-apply(X[train,,drop=FALSE],2,sd); means<-colMeans(X[train,,drop=FALSE])
  sd_y<-sd(y[train]); mean_y<-mean(y[train])
  if(any(!is.finite(sd_x)|sd_x<1e-12)||!is.finite(sd_y)||sd_y<1e-12)return(NULL)
  X<-cbind(1,sweep(sweep(X,2,means),2,sd_x,"/"))
  f<-lm.fit(X[train,,drop=FALSE],(y[train]-mean_y)/sd_y)
  if(f$rank!=ncol(X))return(NULL)
  prediction<-drop(X[test,,drop=FALSE]%*%f$coefficients)*sd_y+mean_y
  list(prediction=prediction,residual=y[test]-prediction,coef=unname(f$coefficients[-1L]))
}
env_fits <- list(); environmental_coefficients <- list(); env_diagnostics<-list()
for(g in unique(annual_environment_data$panel))for(r in c("total","q0","q1","q2")){
  d<-annual_environment_data[panel==g&response==r&is.finite(value)]
  dt<-d[complete.cases(d[,..envvars])]
  models<-if(nrow(dt)>=20L)list(envvars)else as.list(envvars)
  for(v in models){
    z<-if(length(v)>1L)copy(dt)else d[is.finite(get(v))]
    setorder(z,year); n<-nrow(z); X<-as.matrix(z[,..v])
    p<-if(n>=10L)fit_env(z$value,X)else NULL
    set.seed(2026)
    b<-if(!is.null(p))vapply(bootstrap_year(z$year,2L),function(j){
      o<-fit_env(z$value[j],X[j,,drop=FALSE]); if(is.null(o))rep(NA_real_,length(v))else o$coef
    },numeric(length(v)))else NULL
    q<-if(is.null(b))matrix(NA_real_,2,length(v))else apply(matrix(b,nrow=length(v)),1,ci)
    environmental_coefficients[[length(environmental_coefficients)+1L]]<-data.table(panel=g,response=r,
      model=paste(v,collapse="+"),predictor=v,years=n,events=sum(z$events),stations=if(n)max(z$stations)else NA_integer_,
      estimate=if(is.null(p))NA_real_ else p$coef,lower=q[1,],upper=q[2,],
      status=if(n<10L)"insufficient complete years"else if(is.null(p))"constant or rank deficient"else "estimated")
    if(n>=3L){
      C<-suppressWarnings(cor(X))
      vif<-tryCatch(diag(solve(C)),error=function(e)rep(NA_real_,length(v)))
      for(i in seq_along(v))for(j in seq_along(v))
        env_diagnostics[[length(env_diagnostics)+1L]]<-data.table(panel=g,response=r,predictor=v[i],
           predictor_y=v[j],predictor_r=C[i,j],VIF=vif[i],years=n,
           residual_lag1=if(!is.null(p)){k<-which(diff(z$year)==1L);safe_cor(p$residual[k],p$residual[k+1L])}else NA_real_)
    }
    if(!is.null(p))env_fits[[paste(g,r,paste(v,collapse="+"),sep="/")]]<-list(year=z$year,fit=p)
  }
}
environmental_coefficients<-rbindlist(environmental_coefficients)
emit(environmental_coefficients,"environmental-associations")
emit(rbindlist(env_diagnostics),"environmental-model-diagnostics")
env_pair_matches <- list()
cross_validate <- function(d,X,Y,origin=min(d$year)) {
  # Hold out consecutive calendar intervals. Use a fixed model in each fold.
  fold<- (d$year-origin) %/% 3L
  pred<-matrix(NA_real_,nrow(d),2)
  for(k in unique(fold)){
    te<-which(fold==k); tr<-which(fold!=k)
    if(length(tr)<if(ncol(X)>1L)20L else 10L)next
    fx<-fit_env(d$x,X,tr,te);fy<-fit_env(d$y,Y,tr,te)
    if(!is.null(fx)&&!is.null(fy))pred[te,]<-cbind(fx$prediction,fy$prediction)
  }
  j<-which(complete.cases(pred))
  list(years=length(j),pred=pred,idx=j)
}
environment_pairs <- rbindlist(lapply(pairs,function(gr)rbindlist(lapply(c("total","q0","q1","q2"),function(r){
  a<-annual_environment_data[panel==gr[1]&response==r&is.finite(value),c("year","value","events","stations",envvars),with=FALSE]
  b<-annual_environment_data[panel==gr[2]&response==r&is.finite(value),c("year","value","events","stations",envvars),with=FALSE]
  d<-merge(a,b,by="year",suffixes=c("_x","_y")); n_pre<-nrow(d)
  if(n_pre) d<-d[complete.cases(d)]
  if(ncol(d)>1L) setnames(d,c("value_x","value_y"),c("x","y"))
  setorder(d,year); N<-nrow(d); method<-if(r=="total")"pearson"else"spearman"
  models<-if(N>=20L)list(envvars)else as.list(envvars)
  rbindlist(lapply(models,function(v){
    types<-c("observed","predicted","residual","observed minus residual")
    if(N<10L)return(data.table(group_x=gr[1],group_y=gr[2],response=r,model=paste(v,collapse="+"),
      validation=rep(c("in sample","out of sample"),each=length(types)),metric=rep(types,2),
      years=N,overlap_before_environment=n_pre,status="insufficient complete years",
      estimate=NA_real_,lower=NA_real_,upper=NA_real_,events_x=sum(d$events_x),events_y=sum(d$events_y)))
    X<-as.matrix(d[,paste0(v,"_x"),with=FALSE]);Y<-as.matrix(d[,paste0(v,"_y"),with=FALSE])
    compare_predictions<-function(x,y,p) {
      c0<-safe_cor(x,y,method)
      c1<-safe_cor(p[,1],p[,2],method)
      c2<-safe_cor(x-p[,1],y-p[,2],method)
      c(c0,c1,c2,c0-c2)
    }
    stat<-function(i,pred=NULL) {
      if(!is.null(pred))return(compare_predictions(d$x[i],d$y[i],pred[i,,drop=FALSE]))
      f<-fit_env(d$x[i],X[i,,drop=FALSE])
      h<-fit_env(d$y[i],Y[i,,drop=FALSE])
      if(is.null(f)||is.null(h))return(rep(NA_real_,4))
      compare_predictions(d$x[i],d$y[i],cbind(f$prediction,h$prediction))
    }
    cv<-cross_validate(d,X,Y)
    env_pair_matches[[paste(gr[1],gr[2],r,paste(v,collapse="+"),sep="/")]]<<-list(year=d$year,pred=cv$pred)
    rbindlist(lapply(c("in sample","out of sample"),function(mode){
      ins<-mode=="in sample"; i<-if(ins)seq_len(N)else cv$idx
      point<-if(length(i)>=10L)stat(i,if(ins)NULL else cv$pred)else rep(NA_real_,4L)
      set.seed(2026)
      boot<-if(any(is.finite(point))){
        refit<-if(ins)stat else function(j){
          # Keep fold boundaries fixed. All copies of a year belong to the
          # same fold, and each replicate refits both response models.
          r<-cross_validate(d[j],X[j,,drop=FALSE],Y[j,,drop=FALSE],min(d$year))
          q<-r$idx
          if(length(unique(d$year[j[q]]))<10L)return(rep(NA_real_,4L))
          compare_predictions(d$x[j[q]],d$y[j[q]],r$pred[q,,drop=FALSE])
        }
        vapply(bootstrap_year(d$year,2L),refit,numeric(4))
      }else NULL
      q<-if(is.null(boot))matrix(NA_real_,2,4L)else apply(boot,1,ci)
      data.table(group_x=gr[1],group_y=gr[2],response=r,model=paste(v,collapse="+"),validation=mode,
        metric=types,years=length(i),overlap_before_environment=n_pre,
        events_x=sum(d$events_x[i]),events_y=sum(d$events_y[i]),
        status=if(length(i)<10L)"insufficient held-out predictions"else support_class(length(i)),
        estimate=point,lower=q[1,],upper=q[2,])
    }))
  }))
}))))
emit(environment_pairs,"environmental-adjustment")
save_local(list(groups=env_fits,pairs=env_pair_matches),"annual-environmental-models")
