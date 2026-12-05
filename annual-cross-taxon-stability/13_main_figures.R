suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))
panel_labels <- c(groups,zoo_coast="Zooplankton (coast)")
panel_palette <- c(palette,zoo_coast=palette[["zoo"]])
panel_labels["zoo"]<-"Zooplankton (estuary)"
theme_peld <- theme_classic(base_size=10) +
  theme(panel.spacing=grid::unit(8,"pt"),plot.title=element_text(face="bold",size=11),
    plot.subtitle=element_text(size=9),legend.position="bottom",strip.background=element_rect(fill="#F2F1EE",colour=NA),
    axis.title=element_text(size=9),plot.tag=element_text(face="bold",size=13))
tax_col <- scale_colour_manual(values=panel_palette,labels=panel_labels)
tax_fill <- scale_fill_manual(values=panel_palette,labels=panel_labels)
export_plot <- function(plot,name,width=10,height=8){
  ggsave(file.path(fig,paste0(name,".pdf")),plot,width=width,height=height,device=cairo_pdf,bg="white")
  ggsave(file.path(fig,paste0(name,".png")),plot,width=width,height=height,device=ragg::agg_png,dpi=300,bg="white")
}
label_panels <- function(a,b,c,d,caption){
  ((a+b)/(c+d))+plot_annotation(tag_levels="A",caption=caption,
    theme=theme(plot.caption=element_text(hjust=0,size=8,colour="#454545"),plot.tag=element_text(face="bold")))
}
empty_panel <- function(title,reason) ggplot()+annotate("text",x=0,y=0,label=reason,colour="#545454",size=3.0)+
  xlim(-1,1)+ylim(-1,1)+labs(title=title)+theme_void()+theme(plot.title=element_text(size=11,face="bold"))

cal <- read_result("regional-year-eligibility")[rule=="primary_9"&season_panel=="combined" &
   ((panel=="phyto"&layer%chin%c("incidence","all_bins"))|
    (panel=="shrimp"&layer=="abundance")|(panel!="shrimp"&panel!="phyto"&layer=="incidence"))]
cal[,series:=ifelse(panel=="phyto",paste(panel_labels[panel],ifelse(layer=="all_bins","(total cells)","(species)")),
                   panel_labels[panel])]
cal<-rbind(cal,data.table(year=c(2007:2010,2018:2026),panel="birds",complete=FALSE,series=rep(c("Birds (early)","Birds (late)"),c(4,9))),fill=TRUE)
cal[,series:=factor(series,levels=rev(unique(series)))]
p1a <- ggplot(cal,aes(year,series))+geom_tile(fill="#E8E8E8",height=.6,width=.96)+
  geom_tile(data=cal[complete==TRUE],aes(fill=panel),height=.6,width=.96)+tax_fill+
  guides(fill="none")+labs(title="Monitoring and annual eligibility",x="Calendar year",y=NULL)+theme_peld
coverage <- read_result("annual-sample-coverage")[rule=="primary_9"&period=="combined"]
cvplot<-rbind(coverage[,.(panel,year,coverage,basis="Observed")],
  hill[rule=="primary_9"&period=="combined"&setting=="common"&q==0&is.finite(attained),
       .(panel,year,coverage=attained,basis="At common target")])
cvplot[,basis:=factor(basis,levels=c("Observed","At common target"))]
p1b <- ggplot(cvplot,aes(year,coverage,colour=panel,shape=basis))+geom_point(alpha=.8)+tax_col+
  scale_shape_manual(values=c(16,1),labels=c("Observed","At common target"))+scale_y_continuous(limits=c(.78,1.02))+
  labs(title="Incidence sample coverage",x="Calendar year",y="Coverage",colour=NULL,shape=NULL)+theme_peld+
  guides(colour="none")
p1c <- ggplot(annual_responses[response=="total"&is.finite(anomaly)],aes(year,anomaly,colour=panel))+geom_hline(yintercept=0,colour="grey75")+
  geom_point(size=1.6)+tax_col+labs(title="Annual abundance",x="Calendar year",y="Standardised anomaly",colour=NULL)+theme_peld+guides(colour=guide_legend(nrow=2,byrow=TRUE))
p1d <- ggplot(annual_responses[response=="q0"&is.finite(anomaly)],aes(year,anomaly,colour=panel))+geom_hline(yintercept=0,colour="grey75")+
  geom_point(size=1.6)+tax_col+labs(title="Coverage-standardised richness",x="Calendar year",y="Standardised anomaly",colour=NULL)+theme_peld+guides(colour=guide_legend(nrow=2,byrow=TRUE))
export_plot(label_panels(p1a,p1b,p1c,p1d,
  "Solid tiles meet the fixed-roster and seasonal rules. Grey tiles indicate ineligible years. Phytoplankton abundance uses the independently verified total cell-density series."),"figure-1-annual-coverage-and-dynamics")

dc<-read_result("population-community-decomposition")[site=="region"&filter=="all_detected"&trend=="raw"&block==2L&support=="eligible"]
if(any(dc$scope!="full eligible record"))dc<-dc[scope!="full eligible record"]
component_plot<-function(names,title,y){
  s<-dc[metric%chin%names]
  if(!nrow(s))return(empty_panel(title,"Insufficient annual support"))
  s[,component:=factor(metric,levels=names)]
  pd<-position_dodge(width=.46)
  ggplot(s,aes(panel_labels[panel],estimate,colour=panel,shape=component,group=component))+
    geom_point(size=2.3,position=pd)+geom_errorbar(aes(ymin=lower,ymax=upper),width=.14,position=pd)+tax_col+
    labs(title=title,x=NULL,y=y,shape=NULL)+theme_peld+guides(colour="none")
}
p2a<-component_plot("community_stability","Community stability","Mean / temporal SD")+guides(shape="none")
p2b<-component_plot("population_stability","Population stability","Sum of means / sum of SDs")+guides(shape="none")
p2c<-component_plot(c("synchrony","asynchrony"),"Population synchrony and asynchrony","Fraction")+coord_cartesian(ylim=c(0,1))
lc <- copy(dc[metric%chin%c("community_stability","population_stability","synchrony")])
lc[metric!="synchrony", `:=`(estimate=log(estimate),lower=log(lower),upper=log(upper))]
lc[metric=="synchrony", `:=`(estimate=-.5*log(estimate),lower=-.5*log(upper),upper=-.5*log(lower))]
lc[,label:=factor(metric,levels=c("population_stability","synchrony","community_stability"),
  labels=c("Population\nlog(S)","Asynchrony\n−½ log(φ)","Community\nlog(S)"))]
p2d <- if(nrow(lc))ggplot(lc,aes(label,estimate,colour=panel))+geom_hline(yintercept=0,colour="grey75")+
   geom_point(size=2.3)+geom_errorbar(aes(ymin=lower,ymax=upper),width=.16)+tax_col+
   labs(title="Stability decomposition",x=NULL,y="Log scale")+theme_peld+guides(colour="none")else
   empty_panel("Stability decomposition","Insufficient quantitative annual records")
export_plot(label_panels(p2a,p2b,p2c,p2d,
  "Intervals resample two-year temporal blocks. Panels show annual quantitative records with at least ten eligible years. No cross-group regression is fitted."),"figure-2-population-and-community-stability")

corr_panel<-function(name,title){
  x<-copy(concordance[block==2L&metric==name])
  rev<-x[,.(group_y=group_x,group_x=group_y,estimate,years,lower,upper)]
  xx<-rbind(x[,.(group_x,group_y,estimate,years,lower,upper)],rev)
  short <- c(phyto="Phyto",zoo="Zoo",larvae="Larvae",benthos="Benthos",fish="Fish",crust="Crustacea",birds="Birds")
  xx[,label:=ifelse(match(group_x,group_order)>match(group_y,group_order),
    ifelse(is.finite(estimate),sprintf("%.2f\n%d y",estimate,years),ifelse(years>0L,paste0(years," y"),"")),"")]
  details<-x[is.finite(estimate)]
  interval_note<-if(nrow(details))paste(sprintf("%s–%s 95%% CI [%.2f, %.2f]",
    short[details$group_x],short[details$group_y],details$lower,details$upper),collapse="; ")else
    "No pair reached ten annual comparisons"
  ggplot(xx,aes(factor(group_x,levels=group_order),factor(group_y,levels=rev(group_order)),fill=estimate))+
    geom_tile(colour="white")+geom_text(aes(label=label),size=2.25,lineheight=.94)+
    scale_x_discrete(labels=short)+scale_y_discrete(labels=short)+
    scale_fill_gradient2(low="#2478A0",mid="#F7F7F4",high="#C65B35",midpoint=0,limits=c(-1,1),na.value="#DADADA")+
    labs(title=title,subtitle=interval_note,x=NULL,y=NULL,fill="Correlation")+theme_peld+
    theme(aspect.ratio=.8,axis.text.x=element_text(angle=35,hjust=1),axis.ticks=element_blank(),axis.line=element_blank())
}
p3a<-corr_panel("abundance_pearson","Abundance synchrony")
p3b<-corr_panel("richness","Richness synchrony")
p3c<-corr_panel("taxonomic_turnover","Taxonomic turnover concordance")
pd<-paired_dimensions[block==2L&metric%chin%c("directional","absolute")&is.finite(estimate)]
pd[,metric:=factor(metric,levels=c("directional","absolute"),labels=c("Directional synchrony","Absolute change"))]
p3d<-if(nrow(pd)) ggplot(pd,aes(metric,estimate,group=paste(group_x,group_y)))+
  geom_hline(yintercept=0,colour="grey80")+geom_line()+geom_point()+
  geom_errorbar(aes(ymin=lower,ymax=upper),width=.12)+coord_cartesian(ylim=c(-1,1))+
  facet_wrap(~paste(panel_labels[group_x],panel_labels[group_y],sep=" / "))+
  labs(title="Direction and magnitude of change",x=NULL,y="Correlation")+theme_peld else
  empty_panel("Direction and magnitude of change","Fewer than ten common annual changes")
export_plot(label_panels(p3a,p3b,p3c,p3d,
  "Pearson correlations for directional abundance. Spearman correlations for richness, turnover and change magnitude. Grey cells lack support. Years refer to matched annual observations. Intervals use two-year blocks."),"figure-3-cross-taxon-concordance",11,9)

env_long <- melt(annual_environment,id.vars=c("panel","year"),measure.vars=c("salinity","temperature"),
                 variable.name="variable",value.name="reading")
env_long<-rbind(env_long[is.finite(reading)&year<=max(annual_responses$year)],annual_climate[is.finite(get(hydrology)),
  .(panel="basin",year,variable=hydrology,reading=get(hydrology))])
env_long[,variable:=fcase(variable=="salinity","Salinity",variable=="temperature","Water temperature (°C)",
   variable=="discharge","Basin discharge (m³/s)",default="Basin precipitation (mm)")]
p4a <- ggplot(env_long,aes(year,reading,colour=panel))+geom_point(size=1.0,alpha=.75)+scale_colour_manual(values=c(panel_palette,basin="#353535"))+
  facet_wrap(~variable,scales="free_y",ncol=1)+labs(title="Annual environmental exposures",x="Calendar year",y=NULL,colour=NULL)+theme_peld+
  guides(colour="none")
ea<-environmental_coefficients[is.finite(estimate)&response%chin%c("total","q0")]
p4b<-if(nrow(ea))ggplot(ea,aes(predictor,estimate,colour=panel))+
  geom_hline(yintercept=0,colour="grey75")+geom_point(position=position_dodge(.45))+
  geom_errorbar(aes(ymin=lower,ymax=upper),width=.1,position=position_dodge(.45))+tax_col+
  facet_wrap(~response,labeller=as_labeller(c(total="Abundance",q0="Incidence richness")))+coord_flip()+labs(title="Standardised associations",x=NULL,y="Slope",colour=NULL)+theme_peld else
  empty_panel("Standardised associations","Fewer than ten complete observations")
ec<-environment_pairs[is.finite(estimate)&metric!="observed minus residual"]
p4c<-if(nrow(ec))ggplot(ec,aes(metric,estimate,colour=model))+
  geom_hline(yintercept=0,colour="grey75")+geom_point(position=position_dodge(.5))+
  geom_errorbar(aes(ymin=lower,ymax=upper),width=.1,position=position_dodge(.5))+
  facet_wrap(~validation)+labs(title="Observed, predicted and residual",x=NULL,y="Correlation",colour="Model")+theme_peld else
  empty_panel("Observed, predicted and residual","Fewer than ten matched complete years")
mc<-month_comparison[is.finite(annual)&is.finite(monthly)]
p4d<-if(nrow(mc))ggplot(mc,aes(monthly,annual,shape=monthly_scope))+
  geom_abline(slope=1,intercept=0,colour="grey65")+geom_point()+coord_equal(xlim=c(-1,1),ylim=c(-1,1))+
  geom_errorbar(aes(ymin=annual_lower,ymax=annual_upper),width=.07)+
  geom_errorbar(aes(xmin=monthly_lower,xmax=monthly_upper),width=.07,orientation="y")+
  labs(title="Concordance at two temporal scales",x="Monthly profiles",y="Annual profiles",shape=NULL)+theme_peld else
  empty_panel("Concordance at two temporal scales","Insufficient same-year monthly and annual support")
env_main <- any(ec$validation=="out of sample"&ec$years>=15)
export_plot(label_panels(p4a,p4b,p4c,p4d,
  paste0("Environmental models are observational. Hydrology is represented by ",
         if(hydrology=="precipitation")"basin precipitation (proxy)."else"validated discharge.")),
   if(env_main)"figure-4-environmental-dependence"else"supplement-figure-4-environmental-dependence")
