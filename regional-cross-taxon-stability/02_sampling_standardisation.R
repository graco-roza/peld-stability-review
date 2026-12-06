sorensen <- function(x,y) {
  x <- x>0; y <- y>0
  a<-sum(x&y); b<-sum(x&!y); c<-sum(!x&y)
  den<-2*a+b+c
  if(!den)return(c(sorensen=NA_real_,replacement=NA_real_,nestedness=NA_real_))
  sor<-(b+c)/den
  rep<-if(a+min(b,c)>0) min(b,c)/(a+min(b,c))else 0
  c(sorensen=sor,replacement=rep,nestedness=sor-rep)
}
fixture<-rbind(c(1,1,1,0),c(0,1,1,1))
bt<-betapart::beta.pair(fixture,index.family="sorensen")
stopifnot(isTRUE(all.equal(unname(sorensen(fixture[1,],fixture[2,])),
  c(as.numeric(bt$beta.sor),as.numeric(bt$beta.sim),as.numeric(bt$beta.sne)))))
bray <- function(x,y) if(sum(x+y)>0)sum(abs(x-y))/sum(x+y)else NA_real_
distance_metrics <- function(A,mode) {
  x <- A[,1]; y <- A[,2]
  if(mode=="incidence")return(sorensen(x,y))
  c(bray_sqrt=bray(sqrt(x),sqrt(y)),
    bray_relative=if(sum(x)>0&&sum(y)>0)bray(x/sum(x),y/sum(y))else NA_real_)
}
matched_draw <- function(p,yy,layer) {
  m<-copy(p$meta)
  m[,ix:=.I]
  m<-m[year%in%yy & (layer=="incidence"|quantity_ok)]
  if(!nrow(m))return(NULL)
  m[,stratum:=paste(station,month)]
  counts <- m[,.(n=.N),by=.(year,stratum)]
  shared <- counts[,.(years=.N,take=min(n)),by=stratum][years==2L]
  if(!nrow(shared))return(NULL)
  m<-m[stratum%chin%shared$stratum]
  bins<-m[,.(ix=list(ix)),by=.(year,stratum)]
  bins[,take:=shared$take[match(stratum,shared$stratum)]]
  reps<-if(all(lengths(bins$ix)==bins$take))1L else R
  mat<-p[[layer]]
  compare<-function(chosen) {
    mm <- p$meta[chosen]
    seqs <- split(seq_along(chosen),mm$year)
    stopifnot(length(seqs)==2L)
    values<-lapply(seqs,function(j){
      M<-mat[chosen[j],,drop=FALSE]
      if(layer=="incidence")colSums(M)else drop(crossprod(event_weights(mm[j]),M))
    })
    distance_metrics(do.call(cbind,values),layer)
  }
  set.seed(2026)
  M<-replicate(reps,{
    picked<-unlist(Map(function(i,n)if(length(i)==n)i else sample(i,n),bins$ix,bins$take),use.names=FALSE)
    compare(picked)
  })
  if(reps==1L)M<-M[,rep(1L,R),drop=FALSE]
  n<-sum(shared$take)
  stopifnot(length(yy)==2L,diff(yy)==1L,ncol(M)==R)
  list(draws=M,events_per_year=n,stations=uniqueN(m$station),months=uniqueN(m$month),
    periods=uniqueN(m$period),distinct_draws=if(reps==1L)1L else ncol(unique(M,MARGIN=2L)))
}
comp_draws <- list(); comp_rows <- list()
for(s in names(panels))for(g in names(panels[[s]])){
  p <- panels[[s]][[g]]
  yr <- sort(unique(p$meta$year))
  for(i in which(diff(yr)==1L))for(layer in c("incidence",if(g%chin%quant)"abundance")){
    yy<-yr[c(i,i+1L)]
    result<-matched_draw(p,yy,layer)
    if(is.null(result)){
      comp_rows[[length(comp_rows)+1L]]<-data.table(scenario=s,group=g,layer,first_year=yy[1],
       year=yy[2],events_per_year=0L,stations=0L,months=0L,periods=0L,replicates=0L,distinct_draw_values=0L,
       metric=if(layer=="incidence")"sorensen"else"bray_sqrt",value=NA_real_,
       sampling_lower=NA_real_,sampling_upper=NA_real_)
      next
    }
    M<-result$draws
    q<-t(apply(M,1,ci))
    comp_draws[[paste(s,g,layer,yy[2],sep="/")]]<-M
    comp_rows[[length(comp_rows)+1L]]<-data.table(scenario=s,group=g,layer,first_year=yy[1],year=yy[2],
      events_per_year=result$events_per_year,stations=result$stations,months=result$months,periods=result$periods,
      replicates=R,distinct_draw_values=result$distinct_draws,metric=rownames(M),
      value=ifelse(rowSums(is.finite(M))>0,rowMeans(M,na.rm=TRUE),NA_real_),
      sampling_lower=q[,1],sampling_upper=q[,2])
  }
}
composition <- rbindlist(comp_rows)
stopifnot(all(composition$year-composition$first_year==1L))
parts<-dcast(composition[is.finite(value)&layer=="incidence"],scenario+group+year~metric,value.var="value")
stopifnot(all(abs(parts$sorensen-parts$replacement-parts$nestedness)<1e-10))
save_local(comp_draws,"compositional-resampling-draws")
emit(composition,"annual-composition")
