annual_profiles <- list()
for(g in names(event_panels)){
  d<-event_panels[[g]]
  for(layer in c("incidence","abundance","all_bins","chlorophyll")){
    if((g=="shrimp"&&layer=="incidence")||(layer%chin%c("abundance","all_bins")&&!g%chin%c("phyto","zoo","zoo_coast","fish","shrimp"))||
       (layer=="chlorophyll"&&g!="phyto"))next
    for(w in if(g=="benthos")"primary_9" else rules$rule)for(period in if(g=="benthos")c("combined","March","August")else"combined"){
      subjects<-c("region",if(w=="primary_9"&&period=="combined")unique(d$meta$station))
      for(site in subjects){
        ix<-get_event_rows(g,layer,w,period,if(site=="region")NULL else site)
        if(!length(ix))next
        meta<-d$meta[ix]
        annual_set<-split(seq_len(nrow(meta)),meta$year)
        mat<-switch(layer,incidence=d$occurrence[ix,,drop=FALSE],abundance=d$abundance[ix,,drop=FALSE],
                    all_bins=cbind(all_bins=meta$aggregate_abundance),chlorophyll=cbind(chlorophyll=meta$chl))
        profile<-t(vapply(annual_set,function(idx){
          if(layer=="incidence")colSums(mat[idx,,drop=FALSE])
          else weighted_vector(meta[idx],mat[idx,,drop=FALSE])
        },numeric(ncol(mat))))
        if(ncol(mat)==1L) profile<-matrix(profile,ncol=1L)
        colnames(profile)<-colnames(mat); rownames(profile)<-names(annual_set)
        details<-rbindlist(lapply(names(annual_set),function(y){
          j<-annual_set[[y]]
          m<-meta[j]
          event_weight<-weights_for(m)
          estimate<-if(layer%chin%c("abundance","all_bins"))sum(profile[y,]) else NA_real_
          if(layer=="abundance") stopifnot(abs(estimate-sum(event_weight*m$named_total))<1e-7*max(1,estimate))
          chl<-if(g=="phyto" && all(is.finite(m$chl)))sum(event_weight*m$chl)else NA_real_
          # Broader all-bin total is retained for comparison with the identified-species estimand.
          total_reported<-if(layer=="abundance"&&all(is.finite(m$aggregate_abundance)))
            sum(event_weight*m$aggregate_abundance)else NA_real_
          data.table(panel=g,layer,rule=w,period,site,year=as.integer(y),events=nrow(m),
            stations=uniqueN(m$station),months=uniqueN(m$month),seasons=uniqueN(m$season),
            detected_species=if(layer%chin%c("incidence","abundance"))sum(profile[y,]>0)else NA_integer_,community_total=estimate,all_counted_bins_total=total_reported,chlorophyll=chl,
            footprint=paste(sort(unique(m$station)),collapse="; "))
        }))
        if(site=="region")stopifnot(all(details$stations==length(roster[[g]])),uniqueN(details$footprint)==1)
        annual_profiles[[paste(g,layer,w,period,site,sep="/")]]<-list(matrix=profile,info=details)
      }
    }
  }
}
save_local(annual_profiles,"annual-species-profiles")
annual_index<-rbindlist(lapply(annual_profiles,"[[","info"))
emit(annual_index,"annual-community-index")

save_local(lapply(Filter(function(p) p$info$layer[1]=="abundance",annual_profiles),function(p){
  total<-rowSums(p$matrix)
  p$matrix/ifelse(total>0,total,NA_real_)
}),"annual-relative-abundance")
