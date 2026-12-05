packs <- read_local("decomposition-inputs")
synchrony <- function(X){
  sigma<-sum(sqrt(colSums(sweep(X,2L,colMeans(X))^2)/(nrow(X)-1L)))
  if(sigma<=0)return(NA_real_)
  x<-var(rowSums(X))/sigma^2
  stopifnot(x>=-1e-10,x<=1+1e-10)
  max(0,min(1,x))
}
null_summary<-list();null_draws<-list()
for(key in names(packs)){
  a<-packs[[key]]
  yrs<-a$info$year
  b<-blocks(yrs)
  eligible_runs<-Filter(function(j)length(j)>=10L,b)
  if(!length(eligible_runs)){
    null_summary[[length(null_summary)+1L]]<-data.table(series=key,panel=a$info$panel[1],site=a$info$site[1],
      years=length(yrs),longest_block=max(lengths(b)),status="no complete contiguous block of ten years")
    next
  }
  for(j in eligible_runs){
    X<-species_filter(a$matrix[j,,drop=FALSE],"all_detected")
    m<-nrow(X); n<-ncol(X)
    observed<-synchrony(X)
    draws<-unlist(parallel_map(seq_len(R),function(i){
      shifts<-sample.int(m,n,replace=TRUE)-1L
      idx<-outer(seq_len(m)-1L,shifts,"+")%%m+1L
      moved<-X[cbind(as.vector(idx),rep(seq_len(n),each=m))]
      synchrony(matrix(moved,nrow=m))
    },workers=workers))
    q<-ci(draws)
    ses<-if(is.finite(sd(draws))&&sd(draws)>1e-12)(observed-mean(draws))/sd(draws)else NA_real_
    null_summary[[length(null_summary)+1L]]<-data.table(series=key,panel=a$info$panel[1],site=a$info$site[1],years=m,
       start=min(yrs[j]),end=max(yrs[j]),longest_block=m,observed,null_mean=mn(draws),lower=q[1],upper=q[2],SES=ses,
       status=if(is.finite(ses))"estimated"else"zero/null variance")
    null_draws[[length(null_draws)+1L]]<-data.table(series=key,start=min(yrs[j]),end=max(yrs[j]),replicate=seq_along(draws),synchrony=draws)
  }
}
emit(rbindlist(null_summary,fill=TRUE),"synchrony-null-summary")
emit(rbindlist(null_draws,fill=TRUE),"synchrony-null-distributions")
