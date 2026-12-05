# Use equal event counts across station-season-year cells. When sufficient
# months exist, sample one event per month before allowing another from a month.
choose_events <- function(ids,month,n) {
  if(length(ids)==n) return(ids)
  mm<-split(ids,month)
  ordinary<-sample(seq_along(mm))
  queues<-lapply(mm[ordinary],function(k)k[sample.int(length(k))])
  rowidx<-sequence(lengths(queues)); cc<-rep(seq_along(queues),lengths(queues))
  selection<-unlist(queues,use.names=FALSE)[order(rowidx,cc)][seq_len(n)]
  stopifnot(length(unique(selection))==n)
  selection
}
annual_sample <- function(g,layer,iter=R) {
  d<-event_panels[[g]]
  idx<-get_event_rows(g,layer)
  if(!length(idx))return(NULL)
  meta<-d$meta[idx]
  sets<-split(seq_len(nrow(meta)),paste(meta$station,meta$year,meta$season))
  n<-min(lengths(sets))
  yr<-sort(unique(meta$year))
  P<-d$occurrence[idx,,drop=FALSE]
  Q<-d$abundance[idx,,drop=FALSE]
  is_quant<-layer=="abundance"
  if(is_quant)stopifnot(all(is.finite(Q)),all(Q>=0)) else stopifnot(all(complete.cases(P)))
  simple<-!anyDuplicated(meta, by=c("station","year","month"))
  profiles<-function(yearly,M,fun) {
    v<-vapply(yearly,fun,numeric(ncol(M)))
    z<-t(matrix(v,nrow=ncol(M),ncol=length(yearly)))
    colnames(z)<-colnames(M)
    z
  }
  results<-parallel_map(seq_len(iter),function(k) {
    selected<-unlist(lapply(sets,function(j)choose_events(j,meta$month[j],n)),use.names=FALSE)
    yearly<-split(selected,meta$year[selected])
    stopifnot(identical(as.integer(names(yearly)),yr))
    freq<-profiles(yearly,P,function(j)colSums(P[j,,drop=FALSE]))
    val<-if(is_quant)profiles(yearly,Q,function(j) {
      if(simple)colMeans(Q[j,,drop=FALSE])else weighted_vector(meta[j],Q[j,,drop=FALSE])
    }) else NULL
    if(is_quant)colnames(val)<-colnames(Q)
    colnames(freq)<-colnames(P)
    if(is_quant)stopifnot(all(abs(rowSums(val)-vapply(yearly,
      function(j)if(simple)mean(meta$named_total[j])else sum(weights_for(meta[j])*meta$named_total[j]),numeric(1))) < 1e-7*pmax(1,rowSums(val))))
    list(incidence=freq,abundance=val)
  },workers=workers)
  diagnostic<-data.table(panel=g,layer, years=length(yr),stations=uniqueN(meta$station),
    seasons=uniqueN(meta$season),min_events_per_stratum=n, original_events=nrow(meta),
    balanced_events=n*length(sets),events_lost=nrow(meta)-n*length(sets),
    iterations=iter, low_minimum=n<2L)
  list(years=yr,draws=results,diagnostic=diagnostic)
}
balanced <- list()
for(g in names(event_panels)) for(layer in c("incidence","abundance")){
 if((g=="shrimp"&&layer=="incidence")||(layer=="abundance"&&!g%chin%c("phyto","zoo","zoo_coast","fish","shrimp")))next
 a<-annual_sample(g,layer)
 if(!is.null(a))balanced[[paste(g,layer,sep="/")]]<-a
}
save_local(balanced,"balanced-annual-matrices")
emit(rbindlist(lapply(balanced,"[[","diagnostic")),"stratified-resampling-diagnostics")
rich<-rbindlist(lapply(names(balanced),function(k){
 p<-balanced[[k]]
 s<-vapply(p$draws,function(x)rowSums(x$incidence>0),numeric(length(p$years)))
 s<-matrix(s,nrow=length(p$years),ncol=length(p$draws))
 rbindlist(lapply(seq_along(p$years),function(i) {q<-ci(s[i,]); data.table(panel=p$diagnostic$panel,layer=p$diagnostic$layer,
  year=p$years[i],mean_richness=mean(s[i,]),median_richness=median(s[i,]),lower=q[1],upper=q[2],iterations=ncol(s))}))
}))
emit(rich,"balanced-richness")
