# Keep the prespecified analysis labels visible in compact side-by-side exports.
key_metrics<-c("Scom","Spop","phi","M","covariance_fraction")
emit(mechanisms[block==2L&window=="matched_2000_2014"&metric%chin%key_metrics],"sensitivity-matched-mechanisms")
emit(stability_differences[block==2L&window=="prespecified"&metric%chin%c("cv","stability","mean_instability")],
  "sensitivity-paired-stability")
emit(concordance[block==2L&window=="prespecified",.(scenario,response,group_x,group_y,estimate,lower,upper,
  observations,status,years)],"sensitivity-concordance")
emit(sampling[scenario%chin%c("primary","available_all","fixed"),.(incidence_years=.N,
  quantified_years=sum(abundance_events>0),incomplete_incidence_years=sum(incomplete),
  incomplete_quantitative_years=sum(incomplete_quantitative),events=sum(events),abundance_events=sum(abundance_events)),
  by=.(scenario,group)],"sampling-coverage-summary")
emit(data.table(group=c("larvae","eggs","crust","benthos","fish","phyto"),
  deferred=c("Abundance, population stability and Bray–Curtis",
    "Abundance and mechanism comparison", "Community stability and environmental models",
    "Quantities in 2015 and 2016","Primary analysis in 2020 and 2021","Independent microscope total cross-validation"),
  rationale=c("Volume varies and the exported scale cannot be distinguished from already-standardised density",
    "Separate supplementary stage; variable flow volume and unresolved export scale",
    "Month-level detections available, completed comparable surveys and non-detections unavailable",
    "Fractional abundance concentrated in these years under unchanged archive effort labels",
    "Two and three sampled months respectively; retained in available-data sensitivity",
    "No independently measured total cell count located in the published measurements or project availability")),
    "unestimated-analyses")
figure_matched <- rbindlist(lapply(c("abundance","sorensen"),function(m){
  organism<-if(m=="abundance")quant else c("phyto","larvae","benthos","fish")
  d<-period_subset(h1_series[scenario=="primary"&metric==m&group%chin%organism&is.finite(value)],window_for(m))
  y<-d[, .(groups=uniqueN(group)),by=year][groups==length(organism),year]
  rbindlist(lapply(organism,function(g){
    z<-d[group==g&year%in%y][order(year)]
    q<-bootstrap(z$year,function(i)descr(z$value[i],z$year[i],FALSE,is_comp(m)))
    q[metric==if(m=="abundance")"stability"else"composition_stability",`:=`(group=g,
      response=m,observations=nrow(z),years=seqstr(z$year),events=sum(z$events_used),
      stations_min=min(z$stations_used),stations_max=max(z$stations_used))][!is.na(group)]
  }))
}))
emit(figure_matched,"common-support-stability")
