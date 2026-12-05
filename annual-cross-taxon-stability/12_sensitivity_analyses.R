alternative <- rbindlist(lapply(c("six","ten","complete_12"),function(rule)
   run_concordance(response_rows(rule),rule,2L)))
other_concordance <- rbindlist(list(alternative,
  run_concordance(response_rows(shared=TRUE),"shared_coverage",2L,metrics[c("richness","hill_q1","hill_q2")]),
  run_concordance(annual_responses,"alternative_quantitative_distance",2L,
     c(bray_untransformed="bray_untransformed",bray_relative="bray_relative",hellinger_euclidean="hellinger_euclidean"))))
emit(other_concordance,"concordance-sensitivity")
alternate_decomp <- rbindlist(lapply(annual_profiles,function(p){
  d<-p$info
  if(d$layer[1]!="abundance"||d$site[1]!="region"||d$rule[1]=="primary_9"||d$panel[1]=="shrimp")return(NULL)
  X<-species_filter(p$matrix,"all_detected")
  stat<-if(nrow(X)>=10L&&ncol(X))decompose(X,d$year)else NULL
  data.table(panel=d$panel[1],rule=d$rule[1],years=nrow(d),status=support_class(nrow(d)),stations=d$stations[1],
    first=min(d$year),last=max(d$year),events=sum(d$events),
    metric=if(is.null(stat))"community stability decomposition"else names(stat),
    estimate=if(is.null(stat))NA_real_ else as.numeric(stat))
}))
emit(alternate_decomp,"eligibility-decomposition-sensitivity")
station_predictions <- function(g,sites,scenario){
  d<-eligibility[panel==g&station%chin%sites&rule=="primary_9"&layer=="abundance"&season_panel=="combined"]
  if(!nrow(d))return(NULL)
  min_sites<-ceiling(.75*length(sites))
  elig<-d[pass==TRUE,.(eligible_sites=.N),by=year][eligible_sites>=min_sites,year]
  elig<-sort(elig)
  rows<-annual_profiles[paste(g,"abundance","primary_9","combined",sites,sep="/")]
  rows<-Filter(Negate(is.null),rows)
  info<-rbindlist(lapply(rows,"[[","info"))
  res<-data.table(panel=g,scenario,years=length(elig),stations=length(sites),
    events=if(nrow(info))sum(info[year%in%elig,events])else 0L,
    largest_ratio_to_observed_station_year=NA_real_,species_exceeding_observed_max=NA_integer_,
    metric="community stability decomposition",estimate=NA_real_,lower=NA_real_,upper=NA_real_,
    status="insufficient eligible years")
  if(length(elig)<10L||!nrow(info))return(res)
  values<-do.call(rbind,lapply(rows,"[[","matrix"))
  k<-which(info$year%in%elig)
  ann<-info[k,.(year=as.character(year),site=as.character(site))]
  target<-CJ(year=as.character(elig),site=sites)
  design_data<-rbind(ann,target)
  X<-model.matrix(~factor(year)+factor(site),design_data)
  A<-X[seq_len(nrow(ann)),,drop=FALSE]
  Z<-X[nrow(ann)+seq_len(nrow(target)),,drop=FALSE]
  if(qr(A)$rank!=ncol(A)){res[,status:="station and year effects not jointly identifiable"];return(res)}
  species<-values[k,,drop=FALSE]
  species<-species[,colSums(species)>0,drop=FALSE]
  G<-vapply(seq_len(ncol(species)),function(j){
    y<-species[,j]
    f<-glm.fit(A,y,family=quasipoisson(),control=glm.control(maxit=100))
    if(!f$converged||any(!is.finite(f$coefficients)))return(rep(NA_real_,length(elig)))
    est<-as.numeric(exp(Z%*%f$coefficients))
    as.numeric(tapply(est,target$year,mean))
  },numeric(length(elig)))
  if(!all(is.finite(G))){res[,status:="station model failed to converge for at least one species"];return(res)}
  G<-matrix(G,nrow=length(elig),ncol=ncol(species),dimnames=list(elig,colnames(species)))
  observed_max<-apply(species,2,max)
  predicted_max<-apply(G,2,max)
  res[, `:=`(largest_ratio_to_observed_station_year=max(predicted_max/observed_max),
    species_exceeding_observed_max=sum(predicted_max>observed_max*1.001))]
  stat<-decompose(G,elig,check_covariance=TRUE)
  set.seed(2026)
  bs<-vapply(bootstrap_year(elig,2L),function(i)as.numeric(decompose(G[i,,drop=FALSE],seq_along(i))),numeric(length(stat)))
  q<-apply(bs,1L,ci)
  save_local(list(matrix=G,years=elig,sites=sites),paste("station-predictions",g,scenario,sep="-"))
  rbindlist(lapply(seq_along(stat),function(i)copy(res)[,`:=`(metric=names(stat)[i],estimate=stat[i],
     lower=q[1,i],upper=q[2,i],status=if(res$largest_ratio_to_observed_station_year>2)
       "estimated; high extrapolation under expanded station effects"else "estimated; interval conditional on station effects")]))
}
station_sens <- rbindlist(c(lapply(setdiff(names(event_panels),"shrimp"),function(g)
    station_predictions(g,roster[[g]],"75pct_fixed_roster")),
  list(station_predictions("fish",sort(unique(event_panels$fish$meta$station)),"75pct_expanded_fish_roster"))),fill=TRUE)
emit(station_sens,"station-standardisation-sensitivity")
emit(data.table(response=c("regional species incidence and diversity","regional taxonomic turnover","optional trait analysis",
                           "bird community metrics","multispecies crustacean metrics","egg density"),
  status="unestimated",
  reason=c("75% roster station-effect predictions cannot recover detection at omitted stations",
           "75% roster station-effect predictions cannot recover compositional incidence at omitted stations",
           "Fewer than three informative comparable annual feeding-trait series; no new traits collected",
           "Visit-level completion and comparable census effort unresolved in both monitoring periods",
           "Completed sampling events and exhaustive recording could not be verified",
           "Counts versus standardised density and required denominators could not be verified")),"unsupported-sensitivity-analyses")

shrimp <- annual_index[panel=="shrimp"&site=="region"&layer=="abundance"&rule=="primary_9"]
emit(shrimp,"pink-shrimp-annual-cpue")
shrimp_stat<-function(x)c(mean=mean(x),sd=sd(x),stability=if(sd(x)>0)mean(x)/sd(x)else NA_real_,
    cv=if(mean(x)>0)sd(x)/mean(x)else NA_real_)
shrimp_result<-rbindlist(lapply(1:3,function(k){
  if(nrow(shrimp)<10L)return(NULL)
  p<-shrimp_stat(shrimp$community_total);set.seed(2026)
  q<-apply(vapply(bootstrap_year(shrimp$year,k),function(i)shrimp_stat(shrimp$community_total[i]),numeric(length(p))),1,ci)
  data.table(panel="shrimp",block=k,metric=names(p),estimate=as.numeric(p),lower=q[1,],upper=q[2,],
             years=nrow(shrimp),stations=shrimp$stations[1],events=sum(shrimp$events))
}))
emit(shrimp_result,"pink-shrimp-population-stability")
emit(annual_responses[panel%chin%c("zoo","zoo_coast")],"zooplankton-exploratory-annual")
monthly_map <- c(taxonomic_turnover="taxonomic",quantitative_turnover="quantitative",absolute_abundance_change="aggregate")
old_path <- file.path(anc,"_local","matching-cases.rds")
old_matching <- if(file.exists(old_path))readRDS(old_path)else list()
month_comparison <- rbindlist(lapply(pairs,function(gr)rbindlist(lapply(names(monthly_map),function(m){
  ax<-matched(annual_responses,gr[1],gr[2],metrics[[m]])
  rbindlist(lapply(c("regional_fixed","station_fixed"),function(scope){
    # This compares same-month annual-lag monthly changes with rebuilt annual
    # profiles, exactly aligning the start and end calendar years.
    key<-paste(gr[1],gr[2],scope,"species","12",sep="/")
    if(!key%in%names(old_matching))key<-paste(gr[2],gr[1],scope,"species","12",sep="/")
    old<-old_matching[[key]]
    z<-data.table()
    if(!is.null(old)){
      x<-monthly_map[[m]]
      z<-old$matched[is.finite(get(paste0(x,"_a")))&is.finite(get(paste0(x,"_b")))&year%in%ax$year,
        .(year,month,site_pair,x=get(paste0(x,"_a")),y=get(paste0(x,"_b")))]
    }
    month_years<-if(nrow(z))sort(unique(z$year))else integer()
    ax<-ax[year%in%month_years]
    est<-q1<-q2<-dq<-rep(NA_real_,2)
    if(length(month_years)>=10L&&nrow(z)>=30L){
      monstat<-function(w){
        cx<-w$x-ave(w$x,w$month);cy<-w$y-ave(w$y,w$month)
        safe_cor(cx,cy,"spearman")
      }
      est<-c(safe_cor(ax$x,ax$y,"spearman"),monstat(z))
      chunks<-split(z,z$year)
      set.seed(2026)
      bt<-vapply(bootstrap_year(month_years,2L),function(k)c(safe_cor(ax$x[k],ax$y[k],"spearman"),
          monstat(rbindlist(chunks[as.character(month_years[k])]))),numeric(2))
      q1<-ci(bt[1,]);q2<-ci(bt[2,]);dq<-ci(bt[1,]-bt[2,])
    }
    data.table(group_x=gr[1],group_y=gr[2],metric=m,monthly_scope=scope,annual_years=nrow(ax),
               monthly_comparisons=nrow(z),year_list=paste(month_years,collapse=";"),
               annual=est[1],annual_lower=q1[1],annual_upper=q1[2],
               monthly=est[2],monthly_lower=q2[1],monthly_upper=q2[2],
               annual_minus_monthly=est[1]-est[2],difference_lower=dq[1],difference_upper=dq[2],
               spatial_comparison=if(scope=="station_fixed")"local station pairs versus regional footprints"else
                 "both regional; event and station availability may differ",
               status=if(is.null(old))"matching monthly series unavailable"else support_class(length(month_years)))
  }))
}))))
emit(month_comparison,"annual-versus-monthly-concordance")

# Compare the aggregate stability ranking on the same calendar years, before
# and after weighting/filtering the events. No populations are inferred here.
unweighted_totals <- rbindlist(lapply(c("phyto","fish"),function(g){
  m<-event_panels[[g]]$meta
  keep<-m$station%chin%roster[[g]] & if(g=="phyto")m$all_bins_ok else m$abundance_ok
  m[keep,.(unweighted=mean(if(g=="phyto")aggregate_abundance else named_total),
           events_before=.N),by=.(panel,year)]
}))
annual_weights_comparison <- merge(annual_responses[response=="total"],unweighted_totals,by=c("panel","year"))
aggregate_stability_matched <- rbindlist(lapply(pairs,function(gr){
  x<-annual_weights_comparison[panel==gr[1]]
  y<-annual_weights_comparison[panel==gr[2]]
  d<-merge(x,y,by="year",suffixes=c("_x","_y"))
  if(nrow(d)<10L)return(NULL)
  calc<-function(X,Y){ a<-sd(X)/mean(X);b<-sd(Y)/mean(Y);c(a,b,a-b) }
  for_plot<-rbindlist(lapply(c("value","unweighted"),function(v){
    a<-d[[paste0(v,"_x")]];b<-d[[paste0(v,"_y")]]
    stat<-calc(a,b);set.seed(2026)
    res<-vapply(bootstrap_year(d$year,2L),function(k)calc(a[k],b[k]),numeric(3))
    q<-apply(res,1,ci)
    data.table(group_x=gr[1],group_y=gr[2],scenario=if(v=="value")"standardised"else"event_mean_before_annual_standardisation",
      metric=c("CV first group","CV second group","CV difference"),estimate=stat,lower=q[1,],upper=q[2,],
      years=nrow(d),year_list=paste(d$year,collapse=";"),events_x=sum(if(v=="value")d$events_x else d$events_before_x),
      events_y=sum(if(v=="value")d$events_y else d$events_before_y),stations_x=max(d$stations_x),stations_y=max(d$stations_y))
  }))
  for_plot
}))
emit(aggregate_stability_matched,"matched-aggregate-cv-before-and-after")

# Audit compatible local stations independently of the regional overlap.
# Previously reviewed habitat matches are the sole source of eligible pairs.
fixed_matches<-Filter(function(x)x$scope=="station_fixed"&&x$resolution=="species"&&x$lag==12L,old_matching)
station_overlap<-rbindlist(lapply(fixed_matches,function(p){
  stations<-unique(p$matched[,.(site_pair,station_a,station_b)])
  rbindlist(lapply(seq_len(nrow(stations)),function(i){
    u<-stations[i]
    rbindlist(lapply(c("incidence","abundance"),function(what){
      a<-annual_index[panel==p$g1&site==u$station_a&layer==what&rule=="primary_9"&period=="combined"]
      b<-annual_index[panel==p$g2&site==u$station_b&layer==what&rule=="primary_9"&period=="combined"]
      yy<-sort(intersect(a$year,b$year)); k<-which(diff(yy)==1L)
      data.table(group_x=p$g1,group_y=p$g2,site_pair=u$site_pair,layer=what,years=length(yy),
        consecutive_intervals=length(k),year_list=paste(yy,collapse=";"),
        events_x=sum(a[year%in%yy,events]),events_y=sum(b[year%in%yy,events]),
        status=support_class(length(yy)))
    }))
  }))
}))
if(nrow(station_overlap))emit(station_overlap,"annual-compatible-station-overlap")
