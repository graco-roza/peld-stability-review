# The scale constants are only used for a verified annual zero. Define
# them before evaluating annual changes so all comparisons share the same rule.
zero_scale<-c(phyto=1000,benthos=1,fish=1)
responses<-list()
for(s in names(panels))for(g in names(profiles[[s]])){
  ls<-levels_series[scenario==s&group==g&metric%chin%c("abundance","incidence_q0","incidence_q1","incidence_q2","richness")]
  for(m in unique(ls$metric)){
    z<-ls[metric==m & is.finite(value)][order(year)]
    i<-which(diff(z$year)==1L)
    if(!length(i))next
    y<-z[i+1L];x<-z[i]
    ab<-m=="abundance"
    scale<-if(ab&&any(z$value==0))zero_scale[[g]] else NA_real_
    delta<-if(!ab) (y$value-x$value)/mean(z$value) else if(is.finite(scale))
      log1p(y$value/scale)-log1p(x$value/scale) else log(y$value/x$value)
    for(v in c("signed","absolute")){
      responses[[length(responses)+1L]]<-data.table(scenario=s,group=g,
        metric=paste(v,m,sep="_"),first_year=x$year,year=y$year,
        value=if(v=="signed")delta else abs(delta),events_used=x$events_used+y$events_used,
        stations_used=pmin(x$stations_used,y$stations_used),trait="interval",zero_scale=scale)
    }
    if(is.finite(scale))for(factor in c(0.5,2)){
      a<-log1p(y$value/(scale*factor))-log1p(x$value/(scale*factor))
      responses[[length(responses)+1L]]<-data.table(scenario=s,group=g,
        metric=paste0("absolute_abundance_scale_",factor),first_year=x$year,year=y$year,
        value=abs(a),events_used=x$events_used+y$events_used,
        stations_used=pmin(x$stations_used,y$stations_used),trait="interval",zero_scale=scale*factor)
    }
  }
}
changes<-rbindlist(responses)
stopifnot(all(changes$year-changes$first_year==1L))
emit(changes,"annual-instability")
all_series<-rbindlist(list(levels_series,comp_series,changes),fill=TRUE)
within_metrics<-list(
  c("absolute_abundance","sorensen"),c("absolute_abundance","bray_sqrt"),
  c("absolute_abundance","bray_relative"),
  c("absolute_incidence_q0","sorensen"),c("absolute_incidence_q0","absolute_abundance"))
within_compare<-function(d,a,b){
  merge(d[metric==a,.(first_year,year,x=value,events_x=events_used,stations_x=stations_used)],
        d[metric==b,.(first_year,year,y=value,events_y=events_used,stations_y=stations_used)],by=c("first_year","year"))
}
multidim<-list(); exceptional<-list()
for(s in names(panels))for(g in quant)for(p in within_metrics){
  d<-all_series[scenario==s&group==g&is.finite(value)]
  x<-within_compare(d,p[1],p[2])
  n<-nrow(x)
  if(n<3L)next
  for(k in if(s=="primary")1:3 else 2L){
    q<-bootstrap(x$year,function(i)c(rho=safe_cor(x$x[i],x$y[i],"spearman")),k)
    multidim[[length(multidim)+1L]]<-q[,`:=`(scenario=s,group=g,metric_x=p[1],metric_y=p[2],
        observations=n,years=seqstr(x$year),block=k,events_x=sum(x$events_x),events_y=sum(x$events_y),
        stations_x_min=min(x$stations_x),stations_x_max=max(x$stations_x),
        stations_y_min=min(x$stations_y),stations_y_max=max(x$stations_y))]
  }
  if(p[1]=="absolute_abundance"&&p[2]%chin%c("sorensen","bray_sqrt")){
    lo<-quantile(x$x,.25);hi<-quantile(x$y,.75)
    exceptional[[length(exceptional)+1L]]<-x[,`:=`(scenario=s,group=g,turnover=p[2],
       lower_quartile_abundance=lo,upper_quartile_turnover=hi,qualifies=x<=lo&y>=hi)]
  }
}
within_results<-rbindlist(multidim)
emit(within_results,"h3-within-community")
emit(rbindlist(exceptional),"h3-turnover-with-low-abundance-change")
