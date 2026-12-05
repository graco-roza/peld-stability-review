annual_profiles <- read_local("annual-species-profiles")
decompose <- function(X,yr,detrend=FALSE,check_covariance=FALSE) {
  stopifnot(nrow(X)==length(yr),all(is.finite(X)),all(X>=0),!is.unsorted(yr))
  base <- X
  if(detrend){
    runs <- split(seq_along(yr),cumsum(c(TRUE,diff(yr)>1L)))
    good<-Filter(function(i)length(unique(yr[i]))>=3L,runs)
    if(!length(good))return(NULL)
    base<-X[unlist(good),,drop=FALSE]
    residuals<-do.call(rbind,lapply(good,function(i)qr.resid(qr(cbind(1,yr[i])),X[i,,drop=FALSE])))
    used_yr<-yr[unlist(good)]
  } else{residuals<-X;used_yr<-yr}
  if(nrow(residuals)<3L)return(NULL)
  mu<-colMeans(base)
  n<-nrow(residuals)
  C<-sweep(residuals,2L,colMeans(residuals))
  variances<-colSums(C*C)/(n-1L)
  si<-sqrt(variances)
  va<-var(rowSums(residuals))
  sigma<-sum(si)
  total<-sum(mu)
  phi<-if(sigma>0)va/sigma^2 else NA_real_
  stopifnot(is.na(phi)||(phi>=-1e-10&&phi<=1+1e-10))
  if(is.finite(phi))phi<-max(0,min(1,phi))
  community<-if(va>0&&total>0)total/sqrt(va)else NA_real_
  population<-if(sigma>0&&total>0)total/sigma else NA_real_
  if(is.finite(phi)&&phi>0&&is.finite(community))stopifnot(abs(community-population/sqrt(phi)) < 1e-8*pmax(community,1))
  pair_cov<-(va-sum(variances))/2
  if(check_covariance) {
    explicit<-sum(cov(residuals)[upper.tri(cov(residuals))])
    stopifnot(abs(explicit-pair_cov)<1e-8*pmax(1,abs(explicit),abs(va),sum(variances)))
  }
  stopifnot(abs(va-sum(variances)-2*pair_cov)<1e-8*pmax(1,va))
  out<-c(community_stability=community,community_cv=if(total>0)sqrt(va)/total else NA_real_,
    population_stability=population,synchrony=phi,asynchrony=1-phi,
    pop_variance=sum(variances),pairwise_covariance=pair_cov,aggregate_variance=va,
    covariance_fraction=if(va>0)2*pair_cov/va else NA_real_,
    mean_total=total, species=ncol(X), years=uniqueN(used_yr))
  attr(out,"status")<-if(total<=0)"zero aggregate mean"else if(sigma==0)"zero population variance"
                       else if(va==0)"zero aggregate variance"else"estimated"
  out
}
species_filter <- function(X,how) {
  occ<-colSums(X>0)
  need<-switch(how,all_detected=1L,two_years=2L,three_years=3L,twenty_percent=ceiling(.2*nrow(X)))
  X[,occ>=need,drop=FALSE]
}

packs <- Filter(function(p) {
  d<-p$info
  d$layer[1]=="abundance" && d$panel[1]!="shrimp" && d$rule[1]=="primary_9" && nrow(d)>=3L
}, annual_profiles)
regional_quant <- Filter(function(p)p$info$site[1]=="region",packs)
matching_support<-list()
names_region<-names(regional_quant)
if(length(names_region)>=2L)for(keys in combn(names_region,2L,simplify=FALSE)){
  a<-regional_quant[keys]
  shared<-Reduce(intersect,lapply(a,function(p)p$info$year))
  tag<-paste(vapply(a,function(p)p$info$panel[1],character(1)),collapse=" + ")
  matching_support[[length(matching_support)+1L]]<-data.table(comparison=tag,
    shared_years=length(shared),first=if(length(shared))min(shared)else NA_integer_,last=if(length(shared))max(shared)else NA_integer_,
    eligible=length(shared)>=10L)
  if(length(shared)>=10L)for(i in seq_along(a)){
    p<-a[[i]];ix<-match(shared,p$info$year)
    p$info<-p$info[ix];p$matrix<-p$matrix[ix,,drop=FALSE]
    packs[[paste("matched",tag,p$info$panel[1],sep="/")]]<-p
  }
}
three<-list()
if(length(names_region)>=3L)for(keys in combn(names_region,3L,simplify=FALSE)){
  a<-regional_quant[keys]
  y<-sort(Reduce(intersect,lapply(a,function(p)p$info$year)))
  m<-if(length(y))max(lengths(blocks(y)))else 0L
  three[[length(three)+1L]]<-list(a=a,y=y,len=m)
}
best<-if(length(three))three[[which.max(vapply(three,function(x)x$len,integer(1)))]]else NULL
if(!is.null(best)&&best$len>=10L){
  y<-best$y[blocks(best$y)[[which.max(lengths(blocks(best$y)))]]]
  for(p in best$a){
    j<-match(y,p$info$year);p$info<-p$info[j];p$matrix<-p$matrix[j,,drop=FALSE]
    packs[[paste("longest_contiguous_triple",p$info$panel[1],sep="/")]]<-p
  }
}
emit(rbindlist(c(matching_support,list(data.table(comparison="longest common three-quantitative-community block",
    shared_years=if(is.null(best))0L else best$len,first=NA_integer_,last=NA_integer_,
    eligible=!is.null(best)&&best$len>=10L)))), "matched-decomposition-support")
pop_stats<-list()
decomp_results<-list()
for(key in names(packs)){
  d<-packs[[key]]
  info<-d$info
  yy<-info$year
  X<-species_filter(d$matrix,"all_detected")
  if(!ncol(X))next
  raw_means<-colMeans(X); total<-rowSums(X)
  # Species-level summaries are local only. Public outputs contain aggregate components.
  pop_stats[[key]]<-data.table(species=colnames(X),mean=raw_means,
     sd=sqrt(colSums(sweep(X,2L,raw_means)^2)/(nrow(X)-1L)),variance=apply(X,2,var),
     occupied_years=colSums(X>0),mean_relative_contribution=colMeans(X[total>0,,drop=FALSE]/total[total>0]))
  scope<-if(startsWith(key,"matched")||startsWith(key,"longest_"))sub("/[^/]*$","",key)else"full eligible record"
  for(filter in c("all_detected","two_years","three_years","twenty_percent")){
    a<-species_filter(X,filter)
    if(!ncol(a))next
    for(trend in c("raw","detrended")) {
      v<-decompose(a,yy,trend=="detrended",TRUE)
      if(is.null(v)){
        decomp_results[[length(decomp_results)+1L]]<-data.table(panel=info$panel[1],site=info$site[1],scope,
           filter,trend,block=2L,metric="community_stability",estimate=NA_real_,lower=NA_real_,upper=NA_real_,
           years=0,events=NA_integer_,stations=info$stations[1],footprint=info$footprint[1],
           start=min(yy),end=max(yy),support="no contiguous run of three years for detrending")
        next
      }
      support<-if(v["years"]>=10)"eligible"else"exploratory"
      for(k in if(filter=="all_detected")c(1L,2L,3L)else 2L){
        # A given actual matched calendar receives identical draw streams for both groups.
        # Detrending on bootstrap replicates uses the original contiguous-run
        # structure rather than introducing an artificial trend across shuffled years.
        estimates<-matrix(NA_real_,nrow=length(v),ncol=0L)
        if(support=="eligible") {
          set.seed(2026L)
          sample_year<-bootstrap_year(yy,k)
          if(trend=="detrended") {
            keep<-unlist(Filter(function(i)length(i)>=3L,blocks(yy)),use.names=FALSE)
            rs<-matrix(NA_real_,nrow(a),ncol(a))
            for(i in Filter(function(i)length(i)>=3L,blocks(yy)))rs[i,]<-qr.resid(qr(cbind(1,yy[i])),a[i,,drop=FALSE])
            estimates<-vapply(sample_year,function(i){
              i<-i[i%in%keep]
              if(length(i)<3L)return(rep(NA_real_,length(v)))
              original_means<-colMeans(a[i,,drop=FALSE])
              residual_data<-rs[i,,drop=FALSE]
              # A common offset keeps inputs nonnegative; all variances and
              # covariances are invariant. Use original means, not offset means.
              positive<-residual_data+matrix(-apply(residual_data,2,min),nrow=length(i),ncol=ncol(a),byrow=TRUE)
              w<-decompose(positive,seq_along(i),FALSE)
              if(is.null(w))return(rep(NA_real_,length(v)))
              m<-sum(original_means)
              w["mean_total"]<-m
              w["community_stability"]<-if(w["aggregate_variance"]>0&&m>0)m/sqrt(w["aggregate_variance"])else NA_real_
              w["community_cv"]<-if(m>0)sqrt(w["aggregate_variance"])/m else NA_real_
              w["population_stability"]<-if(w["synchrony"]>0&&m>0)
                m*sqrt(w["synchrony"])/sqrt(w["aggregate_variance"])else
                if(sum(apply(residual_data,2,sd))>0)m/sum(apply(residual_data,2,sd))else NA_real_
              if(is.finite(w["community_stability"]))stopifnot(abs(w["community_stability"]-
                w["population_stability"]/sqrt(w["synchrony"]))<1e-8*pmax(1,w["community_stability"]))
              as.numeric(w)
            },numeric(length(v)))
          } else estimates<-vapply(sample_year,function(i)as.numeric(decompose(a[i,,drop=FALSE],seq_along(i),FALSE)),numeric(length(v)))
        }
        limits<-apply(estimates,1L,ci)
        decomp_results[[length(decomp_results)+1L]]<-data.table(panel=info$panel[1],site=info$site[1],
          scope,filter,trend,block=k,metric=names(v),estimate=as.numeric(v),lower=limits[1,],upper=limits[2,],
          years=unname(v["years"]),events=if(trend=="raw")sum(info$events)else sum(info$events[lengths(blocks(yy))[match(cumsum(c(TRUE,diff(yy)!=1L)),as.integer(names(blocks(yy))))]>=3L]),
          stations=info$stations[1],footprint=info$footprint[1],start=min(yy),end=max(yy),
          species_count=ncol(a),support,flag=attr(v,"status"))
      }
    }
  }
}
emit(rbindlist(decomp_results,fill=TRUE),"population-community-decomposition")
save_local(pop_stats,"species-population-statistics")
save_local(packs,"decomposition-inputs")

# Separately propagate the 999 balanced event draws. These intervals describe
# sampling sensitivity, with annual years held fixed.
resamp_decomp<-rbindlist(lapply(balanced,function(b){
  if(b$diagnostic$layer!="abundance"||b$diagnostic$panel=="shrimp"||length(b$years)<3L)return(NULL)
  values<-lapply(b$draws,function(z)decompose(species_filter(z$abundance,"all_detected"),b$years))
  M<-do.call(cbind,values)
  q<-apply(M,1L,ci)
  data.table(panel=b$diagnostic$panel,metric=rownames(M),median=apply(M,1L,median,na.rm=TRUE),
    lower=q[1,],upper=q[2,],years=length(b$years),iterations=ncol(M),uncertainty="sampling standardisation")
}))
emit(resamp_decomp,"balanced-stability-uncertainty")
