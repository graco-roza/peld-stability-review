phi_only <- function(M) {
  z<-sweep(M,2,colMeans(M))
  denom<-sum(sqrt(colSums(z*z)))^2
  if(!is.finite(denom)||denom<=0)return(NA_real_)
  x<-sum(rowSums(z)^2)/denom
  stopifnot(x>=-1e-10&&x<=1+1e-10)
  max(0,min(1,x))
}
shift_columns <- function(M) {
  n<-nrow(M)
  offset<-sample.int(n,ncol(M),replace=TRUE)-1L
  idx<-outer(seq_len(n)-1L,offset,"+")%%n+1L
  matrix(M[cbind(as.vector(idx),rep(seq_len(ncol(M)),each=n))],nrow=n)
}
perm_cache<-new.env(parent=emptyenv())
null_for <- function(X,yr,detrend,key){
  stopifnot(all(diff(yr)==1L))
  if(exists(key,perm_cache,inherits=FALSE))return(get(key,perm_cache,inherits=FALSE))
  tr<-if(detrend)remove_trend(X,yr)else X
  observed<-phi_only(tr)
  if(length(yr)<if(detrend)3L else 2L)observed<-NA_real_
  set.seed(2026)
  sim<-if(is.finite(observed))replicate(R,phi_only(shift_columns(tr)))else rep(NA_real_,R)
  mean_phi<-if(any(is.finite(sim)))mean(sim,na.rm=TRUE)else NA_real_
  sd_phi<-sd(sim,na.rm=TRUE)
  delta<-observed-mean_phi
  ses<-if(is.finite(sd_phi)&&sd_phi>1e-12)delta/sd_phi else NA_real_
  ans<-list(observed=observed,sim=sim,expected=mean_phi,sd=sd_phi,delta=delta,ses=ses)
  assign(key,ans,perm_cache)
  ans
}
nuls<-list();null_agg<-list()
for(key in names(null_inputs)){
  d<-null_inputs[[key]]
  for(i in runs(d$y)){
    y<-d$y[i]
    if(length(y)<if(d$detrend)3 else 2){
      nuls[[length(nuls)+1L]]<-data.table(group=d$group,sensitivity=d$mode,window=d$window,
        start=min(y),end=max(y),years=length(y),status="Contiguous block too short")
      next
    }
    id<-paste(key,min(y),max(y),sep="/")
    x<-null_for(d$X[i,,drop=FALSE],y,d$detrend,id)
    q<-ci(x$sim)
    nuls[[length(nuls)+1L]]<-data.table(group=d$group,sensitivity=d$mode,window=d$window,
      start=min(y),end=max(y),years=length(y),events=sum(d$support$abundance_events[i]),
      stations_min=min(d$support$abundance_stations[i]),stations_max=max(d$support$abundance_stations[i]),
      observed=x$observed,expected=x$expected,null_sd=x$sd,delta=x$delta,ses=x$ses,
      null_lower=q[1],null_upper=q[2],status=if(is.finite(x$ses))"Estimated"else"Zero or undefined null variance",
      valid_draws=sum(is.finite(x$sim)))
    null_agg[[length(null_agg)+1L]]<-data.table(group=d$group,sensitivity=d$mode,window=d$window,
      first=min(y),last=max(y),draw=seq_len(R),phi=x$sim)
  }
}
null_summary<-rbindlist(nuls,fill=TRUE)
emit(null_summary,"h2-synchrony-null")
emit(rbindlist(null_agg),"h2-synchrony-null-draws")
# Fixed-calendar null references are held constant in the paired observed
# bootstrap. This separates uncertainty in observed synchrony from the
# 999-draw calendar-conditioned randomisation distribution.
ses_pairs<-list()
for(j in seq_len(nrow(mechanism_modes))) {
  option<-mechanism_modes[j];s<-option$scenario;m<-option$sensitivity
  for(gr in combn(quant,2,simplify=FALSE))for(w in c("matched_2000_2014","longest_shared")){
    y<-sort(if(w=="matched_2000_2014")intersect(main_window,shared_all(s))else
      intersect(quant_panel(s,gr[1])$y,quant_panel(s,gr[2])$y))
    for(jj in runs(y)){
      yy<-y[jj]
      if(length(yy)<3L)next
      a<-quant_panel(s,gr[1],yy,option$min_occ)
      b<-quant_panel(s,gr[2],yy,option$min_occ)
      ax<-null_for(a$X,yy,option$detrend,paste(m,gr[1],min(yy),max(yy),sep="/"))
      bx<-null_for(b$X,yy,option$detrend,paste(m,gr[2],min(yy),max(yy),sep="/"))
      if(!all(is.finite(c(ax$ses,bx$ses))))next
      f<-function(i){
        x<-decomp(a$X[i,,drop=FALSE],yy[i],option$detrend)["phi"]
        y<-decomp(b$X[i,,drop=FALSE],yy[i],option$detrend)["phi"]
        c(ses_x=unname((x-ax$expected)/ax$sd),ses_y=unname((y-bx$expected)/bx$sd),
          ses_difference=unname((x-ax$expected)/ax$sd-(y-bx$expected)/bx$sd))
      }
      for(k in if(m=="primary")1:3 else 2L)
        ses_pairs[[length(ses_pairs)+1L]]<-bootstrap(yy,f,k)[,`:=`(group_x=gr[1],group_y=gr[2],
          sensitivity=m,window=w,block=k,observations=length(yy),years=seqstr(yy),
          events_x=sum(a$support$abundance_events),events_y=sum(b$support$abundance_events))]
    }
  }
}
emit(rbindlist(ses_pairs),"h2-paired-ses")
