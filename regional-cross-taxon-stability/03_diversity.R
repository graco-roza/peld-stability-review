hill_numbers <- function(x) {
  p<-x[x>0]/sum(x)
  if(!length(p))return(c(0,NA_real_,NA_real_))
  c(length(p),exp(-sum(p*log(p))),1/sum(p*p))
}
levels_all <- list(); cover_table <- list(); curves <- list()
for(s in names(profiles))for(g in names(profiles[[s]])){
  p <- panels[[s]][[g]]
  a <- profiles[[s]][[g]]
  S <- a$support
  I <- a$incidence
  yy <- as.integer(colnames(I))
  qty <- a$abundance
  f <- coverage_input(p)
  cov <- coverage_diversity(p)
  cov[, `:=`(scenario=s,group=g)]
  cover_table[[length(cover_table)+1L]]<-cov
  l <- list(data.table(group=g,scenario=s,year=yy,metric="richness",value=colSums(I>0),kind="incidence"),
        cov[,.(group,scenario,year,metric=paste0("incidence_q",q),value=diversity,kind="incidence")])
  if(g%chin%quant){
    aq <- which(colSums(is.finite(qty))==nrow(qty))
    A <- qty[,aq,drop=FALSE]
    Y <- as.integer(colnames(A))
    if(ncol(A)){
      H<-t(vapply(seq_len(ncol(A)),function(i)hill_numbers(A[,i]),numeric(3L)))
      l<-c(l,list(data.table(group=g,scenario=s,year=Y,metric="abundance",value=colSums(A),kind="abundance"),
       rbindlist(lapply(0:2,function(j)data.table(group=g,scenario=s,year=Y,
          metric=paste0("weighted_q",j),value=H[,j+1L],kind="abundance")))))
    }
  }
  levels_all[[length(levels_all)+1L]]<-merge(rbindlist(l),S,by=c("group","year"))
  if(s=="primary")for(y in names(f)) {
    v<-f[[y]]
    if(length(v)<2L||v[1L]<2L)next
    n<-sort(unique(c(v[1L],round(seq(1,2*v[1L],length.out=20L)))))
    o<-iNEXT::estimateD(v,q=c(0,1,2),datatype="incidence_freq",base="size",level=n,nboot=0L)
    curves[[length(curves)+1L]]<-data.table(group=g,year=as.integer(y),events=o$t,q=o$Order.q,
      coverage=o$SC,diversity=o$qD,method=o$Method)
  }
}
levels_long <- rbindlist(levels_all)
levels_long[, `:=`(events_used=ifelse(kind=="abundance",abundance_events,events),
                 stations_used=ifelse(kind=="abundance",abundance_stations,stations))]
levels_long[, anomaly:=standardize(value),by=.(scenario,group,metric)]
emit(levels_long,"annual-abundance-and-diversity")
emit(rbindlist(cover_table),"annual-incidence-coverage")
emit(rbindlist(curves),"diversity-rarefaction-curves")
