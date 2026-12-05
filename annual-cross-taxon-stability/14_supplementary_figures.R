curves <- read_result("rarefaction-and-completeness-curves")[q==0]
curve_plot<-function(x,y,title,xlab,ylab)
  ggplot(curves,aes(.data[[x]],.data[[y]],group=interaction(year,method),colour=panel,linetype=method))+
    geom_line(linewidth=.32,alpha=.65)+facet_wrap(~panel,scales="free",labeller=as_labeller(panel_labels))+
    tax_col+labs(title=title,x=xlab,y=ylab,linetype=NULL)+theme_peld+guides(colour="none")
pri <- read_result("coverage-standardised-diversity")[q==0&rule=="primary_9"&period=="combined"&setting=="common"]
rr <- merge(pri,coverage[,.(panel,year,observed_richness)],by=c("panel","year"))
compare_richness<-ggplot(rr[is.finite(estimate)],aes(observed_richness,estimate,colour=panel))+geom_abline(colour="grey70")+
  geom_point()+tax_col+labs(title="Observed and standardised richness",x="Observed species",y="Incidence Hill q = 0",colour=NULL)+theme_peld
export_plot(label_panels(
  curve_plot("effort","diversity","Incidence species accumulation","Sampling events","Hill q = 0"),
  curve_plot("effort","coverage","Sample completeness","Sampling events","Coverage"),
  curve_plot("coverage","diversity","Coverage-based rarefaction","Coverage","Hill q = 0"),compare_richness,
  "Each curve represents a separate annual community. Incidence uses independent, compatible sampling events."),"supplement-rarefaction")

nul<-read_result("synchrony-null-summary")
diag_plot<-ggplot(read_result("stratified-resampling-diagnostics"),aes(panel_labels[panel],balanced_events/original_events,colour=panel,shape=layer))+
  geom_point(size=2.2)+tax_col+coord_flip()+scale_y_continuous(limits=c(0,1.05))+
  labs(title="Events retained in balanced draws",x=NULL,y="Proportion of eligible events",shape=NULL)+theme_peld+guides(colour="none")
null_path<-file.path(out,"synchrony-null-distributions.csv")
if(file.exists(null_path)&&file.info(null_path)$size>5){
  null_dist<-read_result("synchrony-null-distributions")
  null_dist<-merge(null_dist,nul[,.(series,start,end,observed,panel,site)],by=c("series","start","end"))
  nullplot<-ggplot(null_dist,aes(synchrony,fill=panel))+geom_histogram(bins=25)+tax_fill+
    geom_vline(aes(xintercept=observed),colour="black",linetype=2)+
    facet_wrap(~paste(site,start,end,sep=" · "),scales="free_y")+guides(fill="none")+
    labs(title="Within-community synchrony null",x="Population synchrony",y="Realisations")+theme_peld
}else nullplot<-empty_panel("Within-community synchrony null","No complete ten-year block")
sp<-ggplot(shrimp,aes(year,community_total))+geom_point(colour=palette[["shrimp"]],size=2)+
  labs(title="Pink shrimp population",x="Calendar year",y="Individuals per haul")+theme_peld
fs<-read_result("population-community-decomposition")[site=="region"&panel=="fish"&block==2L&
         filter=="all_detected"&metric%chin%c("community_stability","population_stability")]
filter_plot<-ggplot(fs,aes(trend,estimate,colour=panel))+geom_point()+tax_col+facet_wrap(~metric,scales="free_y")+
  geom_errorbar(aes(ymin=lower,ymax=upper),width=.1)+guides(colour="none")+
  labs(title="Fish raw and detrended estimates",x=NULL,y="Stability")+theme_peld
export_plot(label_panels(diag_plot,nullplot,sp,filter_plot,
  "Nulls use independently shifted species on contiguous annual blocks. The dashed line marks observed synchrony. Pink shrimp represents a separate population series."),"supplement-resampling-and-stability")
