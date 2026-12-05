event_panels <- read_local("event-panels")
roster0 <- fread(file.path(anc,"results","regional-fixed-roster.csv"))
roster <- split(roster0$station,roster0$group)
roster$zoo_coast <- "Cassino beach"
roster$shrimp <- roster$fish
rules <- data.table(rule=c("primary_9", "six", "ten", "complete_12"),
                    min_months=c(9L,6L,10L,12L), min_each=c(2L,1L,1L,3L))
emit(rbindlist(lapply(names(roster),function(g) data.table(panel=g,station=roster[[g]],roster="fixed"))),"station-rosters")
eligible <- list()
retained_event_sets <- list()
for(g in names(event_panels)){
  p <- event_panels[[g]]
  meta <- p$meta
  yrs <- seq.int(min(meta$year),max(meta$year))
  for(layer in c("incidence","abundance","all_bins","chlorophyll")) {
    if(layer=="incidence" && g=="shrimp") next
    if(layer%chin%c("abundance","all_bins") && !g%chin%c("phyto","fish","zoo","zoo_coast","shrimp")) next
    if(layer=="chlorophyll" && g!="phyto") next
    for(season_panel in if(g=="benthos") c("combined","March","August") else "combined"){
      filter_month <- if(season_panel=="March") 3L else if(season_panel=="August") 8L else 1:12
      good <- meta[get(paste0(layer,"_ok"))==TRUE & month%in%filter_month]
      counts <- good[,.(n_events=.N,months=uniqueN(month),seasons=uniqueN(season),
             summer=uniqueN(month[season=="summer"]),autumn=uniqueN(month[season=="autumn"]),
             winter=uniqueN(month[season=="winter"]),spring=uniqueN(month[season=="spring"]),
             march=any(month==3L),august=any(month==8L)),by=.(station,year)]
      # All station-years stay explicit, including complete gaps.
      balance <- merge(CJ(station=unique(meta$station),year=yrs),counts,by=c("station","year"),all.x=TRUE)
      numbers <- c("n_events","months","seasons","summer","autumn","winter","spring")
      for(v in numbers) set(balance,which(is.na(balance[[v]])),v,0L)
      balance[is.na(march),`:=`(march=FALSE,august=FALSE)]
      for(i in seq_len(nrow(rules))){
        r <- rules[i]
        if(g=="benthos" && i>1L) next
        z <- copy(balance)
        z[, `:=`(panel=g,layer=layer,season_panel=season_panel,rule=r$rule, roster_member=station%chin%roster[[g]])]
        if(g=="benthos") {
          phase <- season_panel

          z[, pass:=if(phase=="March") march else if(phase=="August") august else march&august]
        } else {
          z[,pass:=months>=r$min_months & pmin(summer,autumn,winter,spring)>=r$min_each]
        }
        z[, decision:=fcase(pass,"eligible",n_events==0L,"no eligible documented event",
                           default="insufficient seasonal or monthly support")]
        eligible[[length(eligible)+1L]] <- z
      }
    }
  }
}
eligibility <- rbindlist(eligible)
save_local(eligibility,"eligibility")
emit(eligibility,"station-year-eligibility")
regional_support <- eligibility[roster_member==TRUE, .(fixed_stations=.N,
  eligible_stations=sum(pass),events_at_eligible_stations=sum(n_events[pass])),by=.(panel,layer,season_panel,rule,year)]
regional_support[, `:=`(complete=eligible_stations==fixed_stations,
                        at_least_75=eligible_stations>=ceiling(.75*fixed_stations))]
emit(regional_support,"regional-year-eligibility")
retention <- regional_support[,.(calendar_years=.N, years_all_stations=sum(complete),
   years_at_least_75=sum(at_least_75), years_lost=sum(!complete)),by=.(panel,layer,season_panel,rule)]
emit(retention,"annual-retention")
save_local(roster,"rosters")
