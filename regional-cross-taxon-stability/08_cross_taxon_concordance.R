metric_methods<-c(abundance="pearson",incidence_q0="spearman",incidence_q1="spearman",incidence_q2="spearman",
  signed_abundance="spearman",absolute_abundance="spearman",absolute_incidence_q0="spearman",
  sorensen="spearman",replacement="spearman",bray_sqrt="spearman",bray_relative="spearman")
h4_window <- window_for
cor_results<-list(); same_intervals<-list()
for(s in names(panels))for(m in names(metric_methods))for(gr in pair_list)for(w in c("prespecified","longest_shared")){
  d<-all_series[scenario==s&metric==m&is.finite(value)]
  if(w=="prespecified")d<-period_subset(d,h4_window(m))
  z<-pairs_of(d,gr[1],gr[2])
  kset<-if(s=="primary")1:3 else 2L
  for(k in kset){
    q<-if(nrow(z)>=10L)bootstrap(z$year,function(i)c(correlation=safe_cor(z$x[i],z$y[i],metric_methods[[m]])),k)else
      data.table(metric="correlation",estimate=NA_real_,lower=NA_real_,upper=NA_real_,boot_valid=0L)
    cor_results[[length(cor_results)+1L]]<-q[,`:=`(scenario=s,response=m,method=metric_methods[[m]],group_x=gr[1],
      group_y=gr[2],window=w,block=k,observations=nrow(z),years=seqstr(z$year),first_years=seqstr(z$first_year),
      events_x=sum(z$events_x),events_y=sum(z$events_y),status=support_class(nrow(z)),
      stations_x_min=range_or_na(z$stations_x),stations_x_max=max_or_na(z$stations_x),
      stations_y_min=range_or_na(z$stations_y),stations_y_max=max_or_na(z$stations_y))]
  }
}
for(s in names(panels)) for(gr in pair_list)for(w in c("prespecified","longest_shared")){
  d<-all_series[scenario==s&is.finite(value)]
  if(w=="prespecified")d<-period_subset(d,main_window)
  stock<-pairs_of(d[metric=="abundance"],gr[1],gr[2])[,.(year,stock_x=x,stock_y=y)]
  signed<-pairs_of(d[metric=="signed_abundance"],gr[1],gr[2])
  abs_pair<-pairs_of(d[metric=="absolute_abundance"],gr[1],gr[2])
  p<-merge(merge(signed,stock,by="year"),abs_pair[,.(first_year,year,absolute_x=x,absolute_y=y)],by=c("first_year","year"))
  if(nrow(p)<10L)next
  for(k in if(s=="primary")1:3 else 2L){
    calc<-function(i){
      a<-safe_cor(p$stock_x[i],p$stock_y[i])
      b<-safe_cor(p$x[i],p$y[i],"spearman")
      c<-safe_cor(p$absolute_x[i],p$absolute_y[i],"spearman")
      c(annual_abundance=a,signed_change=b,absolute_change=c,levels_minus_absolute=a-c,signed_minus_absolute=b-c)
    }
    same_intervals[[length(same_intervals)+1L]]<-bootstrap(p$year,calc,k)[,`:=`(scenario=s,
      group_x=gr[1],group_y=gr[2],window=w,observations=nrow(p),years=seqstr(p$year),block=k,
      events_x=sum(p$events_x),events_y=sum(p$events_y))]
  }
}
concordance<-rbindlist(cor_results)
emit(concordance,"h4-pairwise-concordance")
emit(rbindlist(same_intervals),"h4-direction-versus-instability")
multivar_stat <- function(A){
  if(any(!is.finite(A))||any(apply(A,2,sd)<1e-12))return(c(mean_pairwise_r=NA_real_,PC1_fraction=NA_real_))
  M<-cor(A)
  c(mean_pairwise_r=mean(M[upper.tri(M)]),PC1_fraction=max(eigen(M,symmetric=TRUE,only.values=TRUE)$values)/ncol(M))
}
multi_sum<-list();multi_draws<-list()
for(s in names(panels))for(m in c("abundance","incidence_q0","incidence_q1","incidence_q2")){
  biology<-if(m=="abundance")quant else c("phyto","larvae","benthos","fish")
  d<-all_series[scenario==s&metric==m&is.finite(value)&group%chin%biology]
  x<-dcast(d,year~group,value.var="value")
  if(!all(biology%in%names(x)))next
  x<-x[complete.cases(x)]
  for(w in c("prespecified","longest_shared")){
    xx<-if(w=="prespecified")x[year%in%h4_window(m)]else x
    years0<-xx$year
    if(length(years0)<10L)next
    A<-as.matrix(xx[,..biology])
    AA<-scale(A)
    save_local(list(year=years0,anomalies=AA),paste("anomalies",s,m,w,sep="-"))
    summary<-bootstrap(years0,function(i)multivar_stat(A[i,,drop=FALSE]))
    fields<-d[year%in%years0,.(events=sum(events_used),min=min(stations_used),max=max(stations_used)),by=group]
    multi_sum[[length(multi_sum)+1L]]<-summary[,`:=`(scenario=s,response=m,window=w,
      domain="all matched years",start=min(years0),end=max(years0),years=seqstr(years0),observations=length(years0),
      groups=paste(biology,collapse=";"),events_by_group=paste(fields$group,fields$events,sep="=",collapse=";"))]
    for(j in runs(years0)){
      if(length(j)<3L)next
      years<-years0[j];Y<-AA[j,,drop=FALSE]
      point<-multivar_stat(Y)
      set.seed(2026)
      null<-replicate(R,multivar_stat(shift_columns(Y)))
      q<-apply(null,1,ci)
      multi_sum[[length(multi_sum)+1L]]<-data.table(scenario=s,response=m,window=w,
        domain="contiguous randomisation block",metric=names(point),estimate=as.numeric(point),
        lower=q[1,],upper=q[2,],null_mean=rowMeans(null),valid_null_draws=rowSums(is.finite(null)),
        start=min(years),end=max(years),years=seqstr(years),observations=length(j),groups=paste(biology,collapse=";"))
      multi_draws[[length(multi_draws)+1L]]<-data.table(scenario=s,response=m,window=w,first=min(years),last=max(years),
        iteration=seq_len(R),mean_pairwise_r=null[1,],PC1_fraction=null[2,])
    }
  }
}
multivar<-rbindlist(multi_sum,fill=TRUE)
emit(multivar,"h4-multivariate-anomalies")
emit(rbindlist(multi_draws),"h4-multivariate-null-draws")
