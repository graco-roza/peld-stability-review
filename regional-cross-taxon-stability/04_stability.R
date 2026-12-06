levels_series<-levels_long[,.(scenario,group,metric,year,first_year=year,value,events_used,
  stations_used,trait="level")]
comp_series<-composition[,.(scenario,group,metric,year,first_year,value,events_used=2L*events_per_year,
  stations_used=stations,trait="interval")]
h1_series<-rbind(levels_series,comp_series)
is_comp <- function(x)x%chin%c("sorensen","replacement","nestedness","bray_sqrt","bray_relative")
window_for <- function(metric){if(is_comp(metric))comp_window else main_window}
period_subset <- function(d,window)d[year%in%window&first_year%in%window]
pairs_of <- function(d,a,b){
  merge(d[group==a,.(first_year,year,x=value,events_x=events_used,stations_x=stations_used)],
        d[group==b,.(first_year,year,y=value,events_y=events_used,stations_y=stations_used)],
        by=c("first_year","year"))
}
descr <- function(v,y,trend=FALSE,dist=FALSE) {
  m<-mean(v)
  if(dist)return(c(mean_instability=m,composition_stability=1-m))
  s<-if(trend)sd(remove_trend(matrix(v,ncol=1L),y))else sd(v)
  c(mean=m,sd=s,cv=if(m>0)s/m else NA_real_,
    stability=if(is.finite(s)&&s>0)m/s else NA_real_)
}
range_or_na <- function(x)if(length(x))min(x)else NA_integer_
max_or_na <- function(x)if(length(x))max(x)else NA_integer_
h1_group <- list(); h1_pair <- list()
h1_field_names <- unique(h1_series$metric)
for(s in names(panels)) for(m in h1_field_names){
  pool <- h1_series[is.finite(value)&scenario==s&metric==m]
  for(w in c("full","prespecified")){
    window<-if(w=="full")sort(unique(pool$year))else window_for(m)
    d<-if(w=="full")pool else period_subset(pool,window)
    for(g in unique(d$group)){
      z<-d[group==g][order(year)]
      if(nrow(z)<3L)next
      for(tr in if(m=="abundance")c(FALSE,TRUE)else FALSE)
      for(k in if(s=="primary")1:3 else 2L){
        q<-bootstrap(z$year,function(i)descr(z$value[i],z$year[i],tr,is_comp(m)),k)
        h1_group[[length(h1_group)+1L]]<-q[,`:=`(scenario=s,group=g,response=m,window=w,
          trend=if(tr)"detrended"else"raw",block=k,observations=nrow(z),years=seqstr(z$year),
          first_years=seqstr(z$first_year),events=sum(z$events_used),
          stations_min=min(z$stations_used),stations_max=max(z$stations_used))]
      }
    }
  }
  for(gr in pair_list)for(w in c("prespecified","longest_shared")){
    p<-pairs_of(if(w=="prespecified")period_subset(pool,window_for(m))else pool,gr[1],gr[2])
    if(nrow(p)<3L)next
    for(tr in if(m=="abundance")c(FALSE,TRUE)else FALSE)
    for(k in if(s=="primary")1:3 else 2L){
      calc<-function(i){
        x<-descr(p$x[i],p$year[i],tr,is_comp(m)); y<-descr(p$y[i],p$year[i],tr,is_comp(m))
        v<-x-y
        if(m=="abundance")v<-v[c("cv","stability")] # no differences in incompatible measurement units
        c(setNames(x[match(names(v),names(x))],paste0("x_",names(v))),
          setNames(y[match(names(v),names(y))],paste0("y_",names(v))), v)
      }
      q<-bootstrap(p$year,calc,k)
      h1_pair[[length(h1_pair)+1L]]<-q[,`:=`(scenario=s,group_x=gr[1],group_y=gr[2],response=m,
        window=w,trend=if(tr)"detrended"else"raw",block=k,observations=nrow(p),
        years=seqstr(p$year),first_years=seqstr(p$first_year),events_x=sum(p$events_x),
        events_y=sum(p$events_y),stations_x_min=min(p$stations_x),stations_x_max=max(p$stations_x),
        stations_y_min=min(p$stations_y),stations_y_max=max(p$stations_y))]
    }
  }
}
stability <- rbindlist(h1_group)
stability_differences <- rbindlist(h1_pair)
emit(stability,"h1-stability")
emit(stability_differences,"h1-paired-differences")
