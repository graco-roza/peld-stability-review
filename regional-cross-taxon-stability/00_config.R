suppressPackageStartupMessages(library(data.table))
out <- file.path(base,"results")
local <- file.path(base,"_local")
fig <- file.path(base,"figures")
for (p in c(out,local,fig))dir.create(p,recursive=TRUE,showWarnings=FALSE)
recon <- file.path("annual-cross-taxon-stability","reconstruction-revision")
source(file.path(recon,"sampling.R"))
B <- 1999L
R <- 999L
set.seed(2026)
labels <- c(phyto="Phytoplankton",larvae="Ichthyoplankton larvae",benthos="Benthos",
  fish="Fish",crust="Crustaceans",eggs="Ichthyoplankton eggs")
colors <- c(phyto="#0072B2",larvae="#009E73",benthos="#7853A2",fish="#D55E00",crust="#56B4E9",eggs="#856733")
groups <- c("phyto","larvae","benthos","fish","crust")
quant <- c("phyto","benthos","fish")
main_window <- 2000:2014
comp_window <- 2000:2016
seqstr <- function(x) paste(sort(unique(x)),collapse=";")
save_local <- function(x,name)saveRDS(x,file.path(local,paste0(name,".rds")))
emit <- function(x,name)fwrite(x,file.path(out,paste0(name,".csv")),na="")
ci <- function(x) {
  x <- x[is.finite(x)]
  if(length(x)<30L)return(c(NA_real_,NA_real_))
  unname(quantile(x,c(.025,.975)))
}
runs <- function(y) {
  if(!length(y))return(list())
  stopifnot(!anyDuplicated(y),!is.unsorted(y))
  split(seq_along(y),cumsum(c(TRUE,diff(y)!=1L)))
}
draw_cache <- new.env(parent=emptyenv())
draw_years <- function(y,k=2L,n=B) {
  key<-paste(k,n,paste(y,collapse=","),sep="/")
  if(exists(key,draw_cache,inherits=FALSE))return(get(key,draw_cache,inherits=FALSE))
  candidates <- unlist(lapply(runs(y),function(i) {
    len <- min(k,length(i))
    lapply(seq_len(length(i)-len+1L),function(start)i[seq(from=start,length.out=len)])
  }),recursive=FALSE)
  set.seed(2026)
  draws <- replicate(n,{
    b<-sample.int(length(candidates),length(y),replace=TRUE)
    unlist(candidates[b],use.names=FALSE)[seq_along(y)]
  },simplify=FALSE)
  assign(key,draws,draw_cache)
  draws
}
bootstrap <- function(y,fun,k=2L,n=B) {
  val<-fun(seq_along(y))
  mat<-vapply(draw_years(y,k,n),fun,numeric(length(val)))
  limits<-apply(matrix(mat,nrow=length(val)),1,ci)
  data.table(metric=if(is.null(names(val)))seq_along(val)else names(val),
     estimate=as.numeric(val), lower=limits[1,],upper=limits[2,],
     boot_valid=rowSums(is.finite(matrix(mat,nrow=length(val)))))
}
safe_cor <- function(x,y,method="pearson") {
  if(length(x)<3 || any(!is.finite(x)|!is.finite(y)) || sd(x)<1e-12 || sd(y)<1e-12)
    return(NA_real_)
  cor(x,y,method=method)
}
standardize <- function(x) {
  ok<-is.finite(x)
  out<-rep(NA_real_,length(x))
  if(sum(ok)>1L&&sd(x[ok])>0)out[ok]<-(x[ok]-mean(x[ok]))/sd(x[ok])
  out
}
support_class <- function(n)if(n>=15)"15+ observations"else if(n>=10)"10–14 observations"else"Insufficient support"
pair_list <- combn(groups,2,simplify=FALSE)
group_name <- function(g)unname(labels[g])
subset_panel <- function(p,i)list(meta=p$meta[i],incidence=p$incidence[i,,drop=FALSE],
  abundance=p$abundance[i,,drop=FALSE])
remove_trend <- function(x,y) {
  stopifnot(nrow(x)==length(y))
  if(length(unique(y))<2L)return(matrix(NA_real_,nrow(x),ncol(x)))
  centered <- as.numeric(y)-mean(y)
  mat <- cbind(1,centered)
  qr.resid(qr(mat),x)
}
