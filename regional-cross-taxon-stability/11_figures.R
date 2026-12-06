suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))
short<-c(phyto="Phyto",larvae="Larvae",benthos="Benthos",fish="Fish",crust="Crustacea",eggs="Eggs")
bio_levels<-c("phyto","larvae","benthos","fish","crust")
theme_peld<-theme_classic(base_size=10)+theme(
  plot.title=element_text(face="bold",size=11),plot.subtitle=element_text(size=8.5,color="#444444"),
  legend.position="bottom", panel.spacing=grid::unit(7,"pt"),plot.tag=element_text(face="bold",size=12),
  strip.background=element_rect(fill="#F2F1EE",colour=NA),axis.title=element_text(size=9))
col_group<-scale_colour_manual(values=colors,labels=labels)
fill_group<-scale_fill_manual(values=colors,labels=labels)
export_plot<-function(x,name,w,h){
  ggsave(file.path(fig,paste0(name,".pdf")),x,width=w,height=h,device=cairo_pdf,bg="white")
  ggsave(file.path(fig,paste0(name,".png")),x,width=w,height=h,device=ragg::agg_png,dpi=300,bg="white")
}
annotate_figure<-function(p,caption){
  p+plot_annotation(tag_levels="A",caption=caption,
    theme=theme(plot.caption=element_text(size=8,hjust=0),plot.tag=element_text(face="bold")))
}

f1_data<-sampling[scenario=="available_all"&group%chin%bio_levels,.(group,year,incomplete)]
f1_data<-rbind(f1_data,crust_ledger[,.(incomplete=TRUE,group="crust"),by=year])
f1_data[,discarded:=group=="fish"&year%in%c(2020L,2021L)]
f1_data[,f:=factor(group,levels=rev(bio_levels))]
p1a <- ggplot(f1_data,aes(year,f))+geom_tile(aes(fill=group,alpha=incomplete),width=.95,height=.64)+
  geom_point(data=f1_data[discarded==TRUE],shape=4,size=2)+fill_group+
  scale_alpha_manual(values=c(`FALSE`=1,`TRUE`=.35))+
  scale_y_discrete(labels=labels)+guides(fill="none",alpha="none")+
  labs(title="Monitoring and annual coverage",subtitle="Pale tiles indicate incomplete coverage. Crosses mark fish sensitivity years.",
    x="Calendar year",y=NULL)+theme_peld
time_panel<-function(m,title){
  regs<-levels_long[scenario=="primary"&metric==m&is.finite(anomaly)&group%chin%bio_levels]
  setorder(regs,group,year)
  regs[,segment:=cumsum(c(TRUE,diff(year)!=1L)),by=group]
  ggplot(regs,aes(year,anomaly,colour=group,group=interaction(group,segment)))+
    geom_hline(yintercept=0,col="#BCBCBC",linewidth=.4)+geom_line(linewidth=.46)+geom_point(size=1.35)+
    col_group+labs(title=title,x="Calendar year",y="Standardised anomaly",colour=NULL)+theme_peld+
    guides(colour=guide_legend(nrow=2,byrow=TRUE))
}
f1_d<-copy(figure_matched)
f1_d[,measure:=factor(response,levels=c("abundance","sorensen"),
  labels=c("Abundance mean / SD","Composition 1 − Sørensen"))]
p1d<-ggplot(f1_d,aes(factor(group,levels=rev(bio_levels)),estimate,colour=group))+
  geom_point(size=2.2)+geom_errorbar(aes(ymin=lower,ymax=upper),width=.16)+
  facet_wrap(~measure,scales="free")+col_group+scale_x_discrete(labels=short)+coord_flip()+
  labs(title="Stability on shared years and intervals",x=NULL,y="Stability (panel-specific units)")+
  theme_peld+guides(colour="none")
fig1<-annotate_figure(wrap_plots(p1a,time_panel("abundance","Regional abundance"),time_panel("incidence_q0","Coverage-standardised richness"),p1d,ncol=2),
  "Separate monitoring footprints define each regional series. Crustacean tiles denote reported detections. Panel D uses 2000–2014 for abundance and shared intervals within 2000–2016 for composition.")
export_plot(fig1,"figure-1-regional-dynamics",11,8)

d2<-mechanisms[sensitivity=="primary"&window=="matched_2000_2014"&block==2L]
stat_panel<-function(key,title,y){
  ggplot(d2[metric==key],aes(factor(group,levels=rev(quant)),estimate,colour=group))+
    geom_point(size=2.6)+geom_errorbar(aes(ymin=lower,ymax=upper),width=.13)+coord_flip()+
    scale_x_discrete(labels=short)+col_group+guides(colour="none")+
    labs(title=title,x=NULL,y=y)+theme_peld
}
N<-fread(file.path(out,"h2-synchrony-null-draws.csv"))
nn<-null_summary[sensitivity=="primary"&window=="matched_2000_2014"]
n2<-N[sensitivity=="primary"&window=="matched_2000_2014"]
p2d<-ggplot(n2,aes(factor(group,levels=rev(quant)),phi,fill=group,colour=group))+
  geom_violin(alpha=.3,linewidth=.35,width=.82)+
  geom_point(data=nn,aes(y=observed),shape=21,fill="white",size=2.9)+coord_flip()+
  col_group+fill_group+scale_x_discrete(labels=short)+guides(fill="none",colour="none")+
  labs(title="Observed and shifted synchrony",subtitle="Points mark observed values. Shading shows 999 shifts.",x=NULL,y=expression(phi))+
  theme_peld
parts<-copy(mechanism_differences[window=="matched_2000_2014"&sensitivity=="primary"&block==2L&
  metric%chin%c("log_Scom_ratio","log_Spop_ratio","log_M_ratio")])
parts[,contrast:=paste(short[group_x],short[group_y],sep=" / ")]
parts[,component:=factor(metric,levels=c("log_Scom_ratio","log_Spop_ratio","log_M_ratio"),
  labels=c("Community stability","Population stability","Asynchrony multiplier"))]
pd<-position_dodge(width=.56)
p2e<-ggplot(parts,aes(contrast,estimate,colour=component,shape=component))+
  geom_hline(yintercept=0,color="grey70")+geom_errorbar(aes(ymin=lower,ymax=upper),width=.1,position=pd)+
  geom_point(position=pd,size=2.2)+scale_colour_manual(values=c("#262626","#4E7890","#B87542"))+
  guides(colour=guide_legend(ncol=1),shape=guide_legend(ncol=1))+
  coord_flip()+labs(title="Where stability differences arise",x=NULL,y="Log ratio",colour=NULL,shape=NULL)+theme_peld
fig2<-annotate_figure(wrap_plots(stat_panel("Scom","Community stability","Mean / SD"),
  stat_panel("Spop","Population stability","Sum of means / sum of SDs"),stat_panel("phi","Population synchrony",expression(phi)),
  p2d,p2e,design="ABC\nDDE\nDDE"),
  "All comparisons use 2000–2014. Point intervals are paired two-year block-bootstrap intervals. Population stability and the asynchrony multiplier add on the log scale.")
export_plot(fig2,"figure-2-population-mechanisms",11.5,8)

heat<-function(id,title){
  x<-concordance[scenario=="primary"&block==2L&window=="prespecified"&response==id]
  x<-copy(x)
  x[,display:=ifelse(is.finite(estimate),sprintf("%.2f\n%d y",estimate,observations),
    ifelse(observations>0,paste0(observations," y"),""))]
  mirror<-x[,.(group_x=group_y,group_y=group_x,estimate,display="")]
  x<-rbind(x[,.(group_x,group_y,estimate,display)],mirror)
  ggplot(x,aes(factor(group_x,levels=bio_levels),factor(group_y,levels=rev(bio_levels)),fill=estimate))+
    geom_tile(colour="white")+geom_text(aes(label=display),size=3,lineheight=.94)+
    scale_x_discrete(labels=short)+scale_y_discrete(labels=short)+
    scale_fill_gradient2(low="#2478A0",mid="#F7F7F4",high="#C65B35",midpoint=0,limits=c(-1,1),
      na.value="#DADADA",name="Correlation")+
    labs(title=title,x=NULL,y=NULL)+theme_peld+
    theme(axis.text.x=element_text(angle=30,hjust=1),axis.line=element_blank(),axis.ticks=element_blank())
}
scatter<-rbindlist(lapply(quant,function(g){
  d<-within_compare(all_series[scenario=="primary"&group==g&is.finite(value)],"absolute_abundance","sorensen")
  d[,group:=g]
}))
p3d<-ggplot(scatter,aes(x,y,colour=group))+geom_point(size=1.65,alpha=.87)+col_group+
  facet_wrap(~factor(group,levels=quant),labeller=as_labeller(labels),nrow=1)+
  labs(title="Aggregate change and taxonomic turnover",x="Absolute log abundance ratio",y="Sørensen",
       colour=NULL)+theme_peld+guides(colour="none")
ee<-env_coeff[scenario=="primary"&window=="full"&response=="abundance"&is.finite(estimate)]
p3e<-ggplot(ee,aes(variable,estimate,colour=group))+
  geom_hline(yintercept=0,colour="grey70")+geom_point(position=pd,size=2)+
  geom_errorbar(aes(ymin=lower,ymax=upper),position=pd,width=.15)+col_group+coord_flip()+
  labs(title="Environmental associations with abundance",x=NULL,y="Standardised slope",colour=NULL)+theme_peld
fig3<-annotate_figure(wrap_plots(heat("abundance","Abundance synchrony"),heat("incidence_q0","Richness synchrony"),
  heat("sorensen","Turnover concordance"),p3d,p3e,design="AABBCC\nDDDEEE"),
  "Heatmaps show estimates with ten or more shared years or intervals. Grey cells lack support. Environmental models use one predictor at a time; precipitation is a hydrological proxy.")
export_plot(fig3,"figure-3-concordance",12.5,8)

cur<-fread(file.path(out,"diversity-rarefaction-curves.csv"))[q==0]
curve<-function(var,x,y,title,xlab,ylab)
  ggplot(var,aes(.data[[x]],.data[[y]],group=interaction(year,method),colour=group,linetype=method))+
    geom_line(linewidth=.28,alpha=.55)+geom_point(data=var[method=="Observed"],size=.55,alpha=.45)+facet_wrap(~group,scales="free",labeller=as_labeller(labels))+
    col_group+guides(colour="none")+labs(title=title,x=xlab,y=ylab,linetype=NULL)+theme_peld
export_plot(annotate_figure(curve(cur,"coverage","diversity","Incidence coverage and rarefied richness","Coverage","Hill q = 0") /
  curve(cur,"events","coverage","Incidence sample completeness","Independent events","Coverage"),
  "Each line is one annual community. Curves label extrapolation explicitly. Primary diversity estimates use only interpolation."),
  "supplement-rarefaction",11,9)
sc<-copy(mechanisms[block==2L&window=="matched_2000_2014"&metric%chin%c("Scom","phi","Spop")])
pS1<-ggplot(sc,aes(sensitivity,estimate,colour=group,group=group))+
  geom_point(position=pd)+geom_errorbar(aes(ymin=lower,ymax=upper),position=pd,width=.12)+col_group+
  facet_wrap(~metric,scales="free",labeller=as_labeller(c(Scom="Community stability",Spop="Population stability",phi="Synchrony")))+
  scale_x_discrete(labels=c(primary="Primary",occupied_three="Detected in ≥3 years",genus="Genus",
    fixed="Fixed footprint",detrended="Detrended",available_all="All fish years"))+
  coord_flip()+labs(title="Sensitivity of the stability decomposition",x=NULL,y="Estimate",colour=NULL)+theme_peld
pS2<-ggplot(sampling[scenario=="available_all"],aes(year,events,colour=group))+
  geom_point(size=1.5)+col_group+facet_wrap(~group,scales="free_y",labeller=as_labeller(labels))+
  labs(title="Independent sampled events by year",x="Calendar year",y="Events")+theme_peld+guides(colour="none")
export_plot(annotate_figure(pS1 / pS2,"Fixed sampling footprints require every roster station to cover each nominal season. The fish roster excludes Marambaia."),"supplement-sampling-and-sensitivity",10.5,8)
