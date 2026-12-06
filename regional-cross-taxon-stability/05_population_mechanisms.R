decomp <- function(X,year,detrend=FALSE,check=FALSE) {
  source<-X
  centered<-if(detrend)remove_trend(X,year)else sweep(X,2,colMeans(X))
  vr<-colSums(centered^2)/(nrow(X)-1L)
  sig<-sum(sqrt(vr))
  grand<-sum(colMeans(source))
  va<-var(rowSums(centered))
  phi<-if(is.finite(sig)&&sig>0)va/sig^2 else NA_real_
  stopifnot(is.na(phi)||(phi >=-1e-10&&phi<=1+1e-10))
  if(is.finite(phi))phi<-max(0,min(1,phi))
  M<-if(is.finite(phi)&&phi>0)1/sqrt(phi)else NA_real_
  scom<-if(is.finite(va)&&va>0)grand/sqrt(va)else NA_real_
  spop<-if(is.finite(sig)&&sig>0)grand/sig else NA_real_
  if(is.finite(M))stopifnot(abs(scom-spop*M)<1e-8*pmax(1,scom))
  cov_sum<-(va-sum(vr))/2
  if(check&&all(is.finite(centered))){
    V<-cov(centered)
    stopifnot(abs(sum(V[upper.tri(V)])-cov_sum)<1e-8*pmax(1,va,sum(vr)))
  }
  c(Scom=scom,Spop=spop,phi=phi,M=M,var_total=va,var_populations=sum(vr),
    sum_pairwise_covariance=cov_sum,covariance_fraction=if(is.finite(va)&&va>0)2*cov_sum/va else NA_real_)
}
quant_panel <- function(s,g,years=NULL,min_detected=1L) {
  a<-profiles[[s]][[g]]
  M<-a$abundance
  yy<-as.integer(colnames(M))
  ok<-colSums(is.finite(M))==nrow(M)
  if(!is.null(years))ok<-ok & yy%in%years
  X<-t(M[,ok,drop=FALSE])
  X<-X[,colSums(X>0)>=min_detected,drop=FALSE]
  list(X=X,y=yy[ok],support=a$support[match(yy[ok],year)])
}
mechanism_modes <- rbind(data.table(scenario=names(panels),sensitivity=names(panels),detrend=FALSE,min_occ=1L),
  data.table(scenario="primary",sensitivity=c("detrended","occupied_three"),detrend=c(TRUE,FALSE),min_occ=c(1L,3L)))
mech_levels<-list();mech_pairs<-list();intra_taxa<-list();null_inputs<-list()
shared_all<-function(s){
  Reduce(intersect,lapply(quant,function(g)quant_panel(s,g)$y))
}
log_parts<-function(x,y) {
  k<-c("Scom","Spop","M")
  z<-if(all(is.finite(x[k])&is.finite(y[k])&x[k]>0&y[k]>0))log(x[k]/y[k])else rep(NA_real_,3)
  if(all(is.finite(z)))stopifnot(abs(z[1]-z[2]-z[3])<1e-8)
  setNames(z,c("log_Scom_ratio","log_Spop_ratio","log_M_ratio"))
}
for(j in seq_len(nrow(mechanism_modes))) {
  option<-mechanism_modes[j];s<-option$scenario;m<-option$sensitivity
  detrend<-option$detrend
  min_occ<-option$min_occ
  common<-intersect(main_window,shared_all(s))
  for(w in c("full","matched_2000_2014"))for(g in quant){
    d<-quant_panel(s,g,if(w=="full")NULL else common,min_occ)
    if(length(d$y)<3L||!ncol(d$X))next
    d$group<-g; d$window<-w;d$mode<-m;d$detrend<-detrend
    k_id<-paste(m,w,g,sep="/")
    null_inputs[[k_id]]<-d
    point<-decomp(d$X,d$y,detrend,TRUE)
    a<-if(detrend)remove_trend(d$X,d$y)else d$X
    intra_taxa[[k_id]]<-data.table(taxon=colnames(d$X),mean=colMeans(d$X),
        sd=apply(a,2,sd),variance=apply(a,2,var),occupied_years=colSums(d$X>0))
    for(k in if(m=="primary")1:3 else 2L){
      q<-bootstrap(d$y,function(i)decomp(d$X[i,,drop=FALSE],d$y[i],detrend),k)
      mech_levels[[length(mech_levels)+1L]]<-q[,`:=`(group=g,sensitivity=m,window=w,block=k,
        observations=length(d$y),years=seqstr(d$y),events=sum(d$support$abundance_events),
        stations_min=min(d$support$abundance_stations), stations_max=max(d$support$abundance_stations),
        taxa=ncol(d$X))]
    }
  }
  for(gr in combn(quant,2,simplify=FALSE))for(w in c("matched_2000_2014","longest_shared")){
    xy<-intersect(quant_panel(s,gr[1])$y,quant_panel(s,gr[2])$y)
    yy<-sort(if(w=="matched_2000_2014")common else xy)
    if(length(yy)<3L)next
    x<-quant_panel(s,gr[1],yy,min_occ);y<-quant_panel(s,gr[2],yy,min_occ)
    stopifnot(identical(x$y,y$y))
    if(!ncol(x$X)||!ncol(y$X))next
    for(k in if(m=="primary")1:3 else 2L){
      value<-function(i){
        a<-decomp(x$X[i,,drop=FALSE],yy[i],detrend)
        b<-decomp(y$X[i,,drop=FALSE],yy[i],detrend)
        c((a-b)[c("Scom","Spop","phi","M","covariance_fraction")],log_parts(a,b))
      }
      q<-bootstrap(yy,value,k)
      mech_pairs[[length(mech_pairs)+1L]]<-q[,`:=`(group_x=gr[1],group_y=gr[2],
        sensitivity=m,window=w,block=k,observations=length(yy),years=seqstr(yy),
        events_x=sum(x$support$abundance_events),events_y=sum(y$support$abundance_events),
        stations_x_min=min(x$support$abundance_stations),stations_x_max=max(x$support$abundance_stations),
        stations_y_min=min(y$support$abundance_stations),stations_y_max=max(y$support$abundance_stations))]
    }
  }
}
mechanisms<-rbindlist(mech_levels)
mechanism_differences<-rbindlist(mech_pairs)
emit(mechanisms,"h2-mechanisms")
emit(mechanism_differences,"h2-mechanism-differences")
save_local(intra_taxa,"operational-taxon-population-statistics")
