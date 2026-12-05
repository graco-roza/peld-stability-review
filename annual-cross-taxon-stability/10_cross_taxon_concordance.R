metrics <- c(abundance_pearson="total",abundance_spearman="total",richness="q0",hill_q1="q1",hill_q2="q2",
             signed_abundance_change="signed",absolute_abundance_change="absolute",taxonomic_turnover="sorensen",
             quantitative_turnover="bray_sqrt")
assoc_method <- function(metric)if(metric=="abundance_pearson")"pearson"else"spearman"
response_rows <- function(rule_id="primary_9",shared=FALSE) {
  eligible <- annual_index[site=="region"&period=="combined"&
     ((panel=="benthos"&rule=="primary_9")|(panel!="benthos"&rule==rule_id))]
  abund <- eligible[(panel=="phyto"&layer=="all_bins")| (panel!="phyto"&layer=="abundance"),
    .(panel,year,response="total",value=community_total,events,stations,layer)]
  dif <- rbindlist(lapply(split(abund,by="panel"),function(d){
    setorder(d,year); before<-which(diff(d$year)==1L)
    if(!length(before))return(NULL)
    z<-d[before+1L]; prev<-d[before]
    delta<-log1p(z$value/unname(scale_c[sub("_coast","",z$panel)]))-
      log1p(prev$value/unname(scale_c[sub("_coast","",z$panel)]))
    z[,`:=`(response="signed",value=delta,events=events+prev$events)]
    rbind(z,copy(z)[,`:=`(response="absolute",value=abs(value))])
  }))
  divers <- merge(hill[setting==if(shared)"shared"else"common", .SD],
    eligible[layer=="incidence",.(panel,year,rule,period,site,events,stations,layer)],
    by=c("panel","year","rule","period","site"))
  divers <- divers[is.finite(estimate),.(panel,year,response=paste0("q",q),value=estimate,events,stations,layer)]
  richness_change <- rbindlist(lapply(split(divers[response=="q0"],by="panel"),function(d){
    setorder(d,year); n<-which(diff(d$year)==1L)
    if(!length(n)||mean(d$value)<=0)return(NULL)
    z<-d[n+1L]; z[,`:=`(response="signed_richness",value=(value-d$value[n])/mean(d$value),events=events+d$events[n])]
    rbind(z,copy(z)[,`:=`(response="absolute_richness",value=abs(value))])
  }))
  turnover <- annual_turnover[site=="region"&period=="combined"&
    ((panel=="benthos"&rule=="primary_9")|(panel!="benthos"&rule==rule_id))&metric%chin%c(
    "bray_sqrt","bray_untransformed","bray_relative","hellinger_euclidean","sorensen","replacement","nestedness")]
  replace_panels <- if(rule_id=="primary_9")unique(turnover$panel) else "benthos"
  turnover <- rbind(turnover[!(layer=="incidence" & panel%chin%replace_panels)],
    balanced_turnover[layer=="incidence" & panel%chin%replace_panels &
      metric%chin%c("sorensen","replacement","nestedness")],fill=TRUE)
  support <- eligible[,.(panel,year,layer,events,stations)]
  turnover <- merge(turnover,support,by=c("panel","year","layer"))
  setnames(support,c("year","events","stations"),c("first_year","first_events","first_stations"))
  turnover<- merge(turnover,support,by=c("panel","first_year","layer"))
  rbindlist(list(abund,dif,divers,richness_change,turnover[,.(panel,year,response=metric,
      value=estimate,events=events+first_events,stations,layer)]),use.names=TRUE,fill=TRUE)
}
annual_responses <- response_rows()
zscore <- function(x) if(length(x)>1L && sd(x)>0)as.numeric(scale(x))else rep(NA_real_,length(x))
annual_responses[,anomaly:=zscore(value),by=.(panel,response)]
save_local(annual_responses,"annual-responses")
emit(annual_responses,"annual-responses")
matched <- function(d,a,b,metric){
  w<-d[response==metric&is.finite(value)]
  merge(w[panel==a,.(year,x=value,events_x=events,stations_x=stations)],
        w[panel==b,.(year,y=value,events_y=events,stations_y=stations)],by="year")
}
pairs <- combn(group_order,2,simplify=FALSE)
support_class <- function(n)if(n>=15L)"stronger support"else if(n>=10L)"limited support"else "unsupported"
concordance_one <- function(a,b,metric,response,table=annual_responses,scenario="primary",ks=1:3){
  d<-matched(table,a,b,response); n<-nrow(d); method<-assoc_method(metric)
  vals<-if(n>=10L)safe_cor(d$x,d$y,method)else NA_real_
  shift<-if(is.finite(vals)&&all(diff(d$year)==1L))vapply(seq_len(n-1L),function(k)
    safe_cor(d$x,d$y[(seq_len(n)+k-1L)%%n+1L],method),numeric(1)) else numeric()
  p<-if(length(shift))(1+sum(abs(shift)>=abs(vals)-1e-12))/(1+length(shift))else NA_real_
  rbindlist(lapply(ks,function(k){
    q<-c(lower=NA_real_,upper=NA_real_)
    if(is.finite(vals)){
      set.seed(2026)
      q<-ci(vapply(bootstrap_year(d$year,k),function(i)safe_cor(d$x[i],d$y[i],method),numeric(1)))
    }
    data.table(group_x=a,group_y=b,metric,response,method,scenario,block=k,estimate=vals,lower=q[1],upper=q[2],
      years=n,year_list=paste(d$year,collapse=";"),events_x=sum(d$events_x),events_y=sum(d$events_y),
      stations_x=if(n)max(d$stations_x)else NA_integer_,stations_y=if(n)max(d$stations_y)else NA_integer_,status=support_class(n),
      shift_n=length(shift),p_shift=p,p_resolution=if(length(shift))1/(1+length(shift))else NA_real_,
      null_status=if(length(shift))"all distinct nonzero shifts"else if(n<10)"insufficient matched years"else
        if(!is.finite(vals))"constant response"else "matched years contain calendar gaps")
  }))
}
run_concordance <- function(table=annual_responses,scenario="primary",ks=1:3,m=metrics) {
  rbindlist(lapply(pairs,function(p)rbindlist(lapply(names(m),function(k)
    concordance_one(p[1],p[2],k,m[[k]],table,scenario,ks)))))
}
concordance <- run_concordance()
concordance[,p_bh:=p.adjust(p_shift,method="BH"),by=.(metric,block)]
emit(concordance,"annual-cross-taxon-concordance")
paired_dimensions <- rbindlist(lapply(pairs,function(p){
  d<-merge(matched(annual_responses,p[1],p[2],"total"),matched(annual_responses,p[1],p[2],"absolute"),
           by="year",suffixes=c("_total","_change"))
  stat<-function(i)c(directional=safe_cor(d$x_total[i],d$y_total[i]),absolute=safe_cor(d$x_change[i],d$y_change[i],"spearman"))
  rbindlist(lapply(1:3,function(k){
    point<-rep(NA_real_,2); l<-u<-rep(NA_real_,3)
    if(nrow(d)>=10L){
      point<-stat(seq_len(nrow(d))); set.seed(2026)
      b<-vapply(bootstrap_year(d$year,k),function(i){v<-stat(i);c(v,v[1]-v[2])},numeric(3))
      q<-apply(b,1,ci);l<-q[1,];u<-q[2,]
    }
    data.table(group_x=p[1],group_y=p[2],block=k,years=nrow(d),status=support_class(nrow(d)),
      metric=c("directional","absolute","directional minus absolute"),estimate=c(point,point[1]-point[2]),lower=l,upper=u)
  }))
}))
emit(paired_dimensions,"paired-directional-and-instability")
