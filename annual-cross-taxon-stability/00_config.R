suppressPackageStartupMessages(library(data.table))
out <- file.path(base,"results")
local <- file.path(base,"_local")
fig <- file.path(base,"figures")
for (p in c(out,local,fig)) dir.create(p, recursive=TRUE, showWarnings=FALSE)
num <- function(x) suppressWarnings(as.numeric(x))
anc <- "cross-taxon-stability"
RNGkind("L'Ecuyer-CMRG")
set.seed(2026)
B <- 1999L
R <- 999L
# Assign each task an independent, indexed stream before forking. No child
# changes the mapping between a result and its seed.
parallel_map <- function(indices, f, seed = 2026L, workers = 2L) {
  set.seed(seed)
  seeds <- vector("list", length(indices))
  if (!length(indices)) return(list())
  seeds[[1L]] <- .Random.seed
  if (length(indices) > 1L) for (i in 2:length(indices))
    seeds[[i]] <- parallel::nextRNGStream(seeds[[i-1L]])
  step <- function(i) {
    assign(".Random.seed", seeds[[i]], envir=.GlobalEnv)
    f(indices[[i]])
  }
  ans <- if (.Platform$OS.type != "windows" && workers > 1L)
    parallel::mclapply(seq_along(indices), step, mc.cores=workers, mc.set.seed=FALSE)
  else lapply(seq_along(indices), step)
  stopifnot(!any(vapply(ans, inherits, logical(1), "try-error")))
  ans
}
workers <- as.integer(Sys.getenv("PELD_ANNUAL_WORKERS","2"))
stopifnot(is.finite(workers),workers>=1L)
save_local <- function(x,f) saveRDS(x,file.path(local,paste0(f,".rds")))
read_local <- function(f) readRDS(file.path(local,paste0(f,".rds")))
emit <- function(x,f) fwrite(x,file.path(out,paste0(f,".csv")),na="")
read_result <- function(f) fread(file.path(out,paste0(f,".csv")),na.strings="")
groups <- c(phyto="Phytoplankton",zoo="Zooplankton",larvae="Ichthyoplankton larvae",benthos="Benthos",
            fish="Fish",crust="Crustaceans",birds="Birds",shrimp="Pink shrimp")
group_order <- names(groups)[1:7]
palette <- c(phyto="#0072B2", zoo="#E69F00", larvae="#009E73", benthos="#5C378A", fish="#D55E00",
             crust="#56B4E9", birds="#9A4E72", shrimp="#735534")
mn <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
ci <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)<30L) return(c(lower=NA_real_,upper=NA_real_))
  setNames(as.numeric(quantile(x,c(.025,.975))),c("lower","upper"))
}
safe_cor <- function(x,y,method="pearson") {
  stopifnot(length(x)==length(y))
  if(length(x)<3 || any(!is.finite(x)|!is.finite(y)) || diff(range(x))<1e-12 || diff(range(y))<1e-12) return(NA_real_)
  cor(x,y,method=method)
}
blocks <- function(y) split(seq_along(y),cumsum(c(TRUE,diff(y)!=1L)))
bootstrap_year <- function(y,k,n=B) {
  y<-as.integer(y); stopifnot(!anyDuplicated(y),!is.unsorted(y))
  runs<-blocks(y)
  # Preserve calendar gaps by drawing blocks wholly within one observed run.
  # Singleton years remain eligible singleton blocks if no contiguous neighbor.
  candidates<-unlist(lapply(runs,function(ix) {
    len<-min(k,length(ix))
    lapply(seq_len(length(ix)-len+1L), function(j) ix[seq.int(j,length.out=len)])
  }),recursive=FALSE)
  replicate(n,{
    draw<-sample.int(length(candidates),length(y),replace=TRUE)
    unlist(candidates[draw],use.names=FALSE)[seq_along(y)]
  },simplify=FALSE)
}
seas <- function(m) c("summer","summer","autumn","autumn","autumn","winter","winter","winter",
                      "spring","spring","spring","summer")[m]
scale_c <- c(phyto=1000,zoo=1,fish=1,shrimp=1)
