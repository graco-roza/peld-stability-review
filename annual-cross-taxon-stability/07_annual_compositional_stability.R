annual_composition <- function(M,y,kind,c_scale=NA_real_) {
  i<-which(diff(y)==1L); j<-i+1L
  if(!length(i))return(data.table())
  before<-M[i,,drop=FALSE];after<-M[j,,drop=FALSE]
  if(kind=="incidence"){
    a<-before>0; b<-after>0
    overlap<-rowSums(a&b); left<-rowSums(a)-overlap; right<-rowSums(b)-overlap
    alpha<-2*overlap+left+right
    both<-rowSums(a)>0 & rowSums(b)>0
    sor<-ifelse(alpha>0&(both | (rowSums(a)+rowSums(b)>0)),(left+right)/alpha,NA_real_)
    # Exactly one verified empty sample contributes zero replacement.
    small<-pmin(left,right)
    repl<-ifelse(is.na(sor),NA_real_,ifelse(overlap+small>0,small/(overlap+small),0))
    sr<-if(mean(rowSums(M>0))>0) (rowSums(b)-rowSums(a))/mean(rowSums(M>0))else rep(NA_real_,length(i))
    values<-list(sorensen=sor,replacement=repl,nestedness=sor-repl,
        signed_observed_richness_change=sr,absolute_observed_richness_change=abs(sr))
  } else{
    bray<-function(a,b)ifelse(rowSums(a+b)>0,rowSums(abs(a-b))/rowSums(a+b),NA_real_)
    rel<-function(a)a/ifelse(rowSums(a)>0,rowSums(a),NA_real_)
    x<-rel(before);z<-rel(after)
    agg<-log1p(rowSums(after)/c_scale)-log1p(rowSums(before)/c_scale)
    values<-list(bray_sqrt=bray(sqrt(before),sqrt(after)),bray_untransformed=bray(before,after),
        bray_relative=bray(x,z),hellinger_euclidean=sqrt(rowSums((sqrt(x)-sqrt(z))^2)),
        signed_abundance_change=agg,absolute_abundance_change=abs(agg))
  }
  rbindlist(lapply(names(values),function(n) data.table(first_year=y[i],year=y[j],interval=y[j]-y[i],metric=n,estimate=values[[n]])))
}
# Verify the decomposition on a known nonempty matrix.
test_mat <- rbind(c(1,1,0,1),c(0,1,1,1),c(0,0,1,0))
fixture <- annual_composition(test_mat,c(2001,2002,2003),"incidence")
b <- betapart::beta.pair(test_mat,index.family="sorensen")
ix <- c(1L,3L)
stopifnot(isTRUE(all.equal(fixture[metric=="sorensen",estimate],as.vector(b$beta.sor)[ix])),
          isTRUE(all.equal(fixture[metric=="replacement",estimate],as.vector(b$beta.sim)[ix])))
annual_turnover <- rbindlist(lapply(annual_profiles,function(p){
  d<-p$info
  if(!d$layer[1]%chin%c("incidence","abundance"))return(NULL)
  q<-annual_composition(p$matrix,d$year,d$layer[1],unname(scale_c[sub("_coast","",d$panel[1])]))
  if(nrow(q))cbind(d[1,.(panel,layer,rule,period,site)],q)
}),fill=TRUE)
balanced_turnover <- rbindlist(lapply(balanced,function(b){
  p<-b$diagnostic$panel; layer<-b$diagnostic$layer
  draws<-rbindlist(lapply(b$draws,function(q){
    annual_composition(if(layer=="incidence")q$incidence else q$abundance,b$years,layer,unname(scale_c[sub("_coast","",p)]))
  }))
  if(!nrow(draws))return(NULL)
  draws[,.(panel=p,layer=layer,estimator="balanced_events",estimate=mn(estimate),median=median(estimate,na.rm=TRUE),
           lower=ci(estimate)[1],upper=ci(estimate)[2],resampling_valid=sum(is.finite(estimate))),
        by=.(first_year,year,interval,metric)]
}))
stopifnot(all(annual_turnover$interval==1L),all(balanced_turnover$interval==1L))
# Also document every multi-year gap as an unestimated interval.
gaps <- rbindlist(lapply(annual_profiles,function(p){
  z<-p$info; a<-which(diff(z$year)>1L)
  if(length(a))cbind(z[1,.(panel,layer,rule,period,site)],
      data.table(first_year=z$year[a],year=z$year[a+1L],interval=z$year[a+1L]-z$year[a],status="not estimated"))
}),fill=TRUE)
emit(gaps,"nonconsecutive-year-gaps")
emit(annual_turnover,"annual-composition-and-change")
emit(balanced_turnover,"balanced-composition-and-change")
