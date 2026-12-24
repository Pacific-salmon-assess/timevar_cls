#install samsim
#remotes::install_github("Pacific-salmon-assess/samEst", force=TRUE)
#remotes::install_github("Pacific-salmon-assess/samSim", ref="sbccnk-hatch", force=TRUE)
#data.table


library(samEst)

library(samSim)
library(ggplot2)
library(dplyr)
library(cowplot)
library(data.table)
library(stringi)

source("R/util_funcs.R")

statusCols <- c("#9A3F3F","#DFD98D","#8EB687","gray75","gray25")

#guidelines scenarios - load data####
#simPars_um <- read.csv("data/guidelines/SimPars2.0.csv") #simpars for ER tracking umsy, no EG
cuPar <- read.csv("data/cls/CUPars.csv") #cu pars
simPars <- read.csv("data/cls/SimPars.csv") #simpars for ER tracking umsy, assessed EG, stepped HCR

hcrDatalist<-list()
srData<-list()
presencelist<-list()
getwd()
setwd("./all_scn/SamSimOutputs/simData/")
for(a in seq_len(nrow(simPars))){
  
  
  hcrDatalist[[a]] <- tryCatch(readRDS(paste0(
                                       simPars$nameOM[a],"/", 
                                       simPars$scenario[a],"/",
                                       paste(simPars$nameOM[a],"_", simPars$nameMP[a], "_", "CU_HCR_PM.RData",sep="")))$hcrDatout
                                       ,
  
                                
              error = function(e) {
                  message( e$message)
                  -99
              }
  )
  
  presencelist[[a]]<-hcrDatalist[[a]]
  if(!identical(hcrDatalist[[a]],-99)){
    hcrDatalist[[a]]$scenario<-simPars$scenario[a]
    hcrDatalist[[a]]$nameOM<-simPars$nameOM[a]
    hcrDatalist[[a]]$nameMP<-simPars$nameMP[a]
  }
  
  srData[[a]] <- tryCatch(readRDS(paste0(
                                  simPars$nameOM[a],"/",
                                  simPars$scenario[a],"/",
                                  paste(simPars$nameOM[a],"_", simPars$nameMP[a], "_", "CUsrDat.RData",sep="")))$srDatout
  ,
  
                                
              error = function(e) {
                  message( e$message)
                  -99
              }
  )
   
  if(!identical(srData[[a]],-99)){
    srData[[a]]$scenario<-simPars$scenario[a]
    srData[[a]]$nameOM<-simPars$nameOM[a]
    srData[[a]]$nameMP<-simPars$nameMP[a]
  } 
  
  
}

setwd("../../..")
getwd()
###
(absent<-(1:nrow(simPars))[sapply(presencelist, function(x) identical(x, -99))])


if(length(absent)>0){
  source("R/func_sim.R")
  for(u in seq_along(absent)){
      genericRecoverySim(simPar=simPars[u,], 
                      cuPar=cuPar, 
                      catchDat=NULL, 
                      srDat=NULL,
                      variableCU=FALSE, 
                      ricPars=NULL, 
                      larkPars=NULL, 
                      cuCustomCorrMat= NULL,
                      outDir="all_scn", 
                      nTrials=1000, 
                      makeSubDirs=TRUE, 
                      random=FALSE, 
                      uniqueProd=TRUE,
                      uniqueSurv=FALSE)

    samsim_tv(outpath="all_scn",simPars,cuPar,absent[a], n=1000)
  }

}




keep <- !sapply(hcrDatalist, function(x) identical(x[[1]], -99))
hcrDatalistkeep <- hcrDatalist[keep]



keepsr <- !sapply(srData, function(x) identical(x[[1]], -99))
srDatakeep <- srData[keepsr]


sort(sapply(ls(), function(x) object.size(get(x))), decreasing = TRUE)[1:10] / 1e6 
rm(srData,hcrDatalist)
gc()


hcrdat <- data.table::rbindlist(hcrDatalistkeep)#do.call(rbind,hcrDatalist)
srdat<-data.table::rbindlist(srDatakeep)#srdat<- do.call(rbind,srData)
#saveRDS(hcrdat, "data/cls/hcrdat_large_scn_inc.rds")
#saveRDS(srdat, "data/cls/srdat_large_scn_inc.rds")

sort(sapply(ls(), function(x) object.size(get(x))), decreasing = TRUE)[1:10] / 1e6 
rm(srDatakeep,hcrDatalistkeep)#,presencelist)
gc()


setDT(hcrdat); setDT(srdat)

hcrdat <- hcrdat[year > 60]
srdat  <- srdat[year > 60]

hcrdat <- add_status_format(hcrdat)


#regex to split MP into its parts
pat <- "^([^_]+)_((?:both(?:_tv_u_smsy)?|autocorr|rwa))_(HCR[1-4])_(retro|forecast)$"

splitMP <- stri_match_first_regex(srdat$nameMP, pat)


srdat$freq_assess     = splitMP[,2]
srdat$rp_type         = splitMP[,3]
srdat$hcr             = splitMP[,4]
srdat$management_type = splitMP[,5]
 
splitMPhcrdat <- stri_match_first_regex(hcrdat$nameMP, pat)


hcrdat$freq_assess     = splitMPhcrdat[,2]
hcrdat$rp_type         = splitMPhcrdat[,3]
hcrdat$hcr             = splitMPhcrdat[,4]
hcrdat$management_type = splitMPhcrdat[,5]
 

#saveRDS(hcrdat, "data/cls/hcrdat_large_scn_inc.rds")
#saveRDS(srdat, "data/cls/srdat_large_scn_inc.rds") 
#need to add one column for each
#HCR
#asses_freq
#rp_type
#management_type forecast/retrospective




#add 
#compute AAV
head(aavdf)
#aavdf <- hcrdat %>%
#  group_by(scenario, iteration, nameOM, nameMP,  hcr, rp_type, freq_assess, management_type) %>%
#  summarise(
#    aav = sum(abs(diff(totalCatch))) / sum(totalCatch),
#    .groups = "drop"
#  )
#

hcrdat$freq_assess<-factor(hcrdat$freq_assess,levels=c("1yr","5yr","10yr"))
srdat$freq_assess<-factor(srdat$freq_assess,levels=c("1yr","5yr","10yr"))
aavdf$freq_assess<-factor(aavdf$freq_assess,levels=c("1yr","5yr","10yr"))

hcrdat$wsp.status<-factor(hcrdat$wsp.status,levels=c("red","amber","green"))


#saveRDS(aavdf, "data/cls/aavdf_large_scn_inc.rds")
#aavdf<-readRDS("data/cls/aavdf_large_scn_inc.rds")
#hcrdat<-readRDS("data/cls/hcrdat_large_scn_inc.rds")
#srdat<-readRDS("data/cls/srdat_large_scn_inc.rds")

unique(hcrdat$nameOM)
#"stationary0.4AR1"                  "stationary0.8AR1"                 
# [3] "decLinearcap0.25x"                 "decLinearProd0.25x"               
# [5] "incLinearProd1.5x"                 "incLinearcap2x"                   
# [7] "regProd0.5x"                       "regProd0.25x"                     
# [9] "regCap0.25x"                       "decLinearProd0.25xShiftCap1.5x"   
#[11] "decLinearProd0.5xdecLinearCap0.5x"


hcrdat$paramvary<-"alpha"
hcrdat$paramvary[hcrdat$nameOM%in%c("stationary0.4AR1","stationary0.8AR1")]<-"none"
hcrdat$paramvary[hcrdat$nameOM%in%c("decLinearcap0.25x" ,"incLinearcap2x","regCap0.25x")]<-"beta"
hcrdat$paramvary[hcrdat$nameOM%in%c("decLinearProd0.25xShiftCap1.5x", "decLinearProd0.5xdecLinearCap0.5x")]<-"both"

srdat$paramvary<-"alpha"
srdat$paramvary[srdat$nameOM%in%c("stationary0.4AR1","stationary0.8AR1")]<-"none"
srdat$paramvary[srdat$nameOM%in%c("decLinearcap0.25x" ,"incLinearcap2x","regCap0.25x")]<-"beta"
srdat$paramvary[srdat$nameOM%in%c("decLinearProd0.25xShiftCap1.5x", "decLinearProd0.5xdecLinearCap0.5x")]<-"both"

aavdf$paramvary<-"alpha"
aavdf$paramvary[aavdf$nameOM%in%c("stationary0.4AR1","stationary0.8AR1")]<-"none"
aavdf$paramvary[aavdf$nameOM%in%c("decLinearcap0.25x" ,"incLinearcap2x","regCap0.25x")]<-"beta"
aavdf$paramvary[aavdf$nameOM%in%c("decLinearProd0.25xShiftCap1.5x", "decLinearProd0.5xdecLinearCap0.5x")]<-"both"

hcrdat$paramdirection<-"decrease"
hcrdat$paramdirection[hcrdat$nameOM%in%c("stationary0.4AR1","stationary0.8AR1")]<-"none"
hcrdat$paramdirection[hcrdat$nameOM%in%c("incLinearcap2x","incLinearProd1.5x" )]<-"increase"
hcrdat$paramdirection[hcrdat$nameOM%in%c("decLinearProd0.25xShiftCap1.5x")]<-"both"



srdat$paramdirection<-"decrease"
srdat$paramdirection[srdat$nameOM%in%c("stationary0.4AR1","stationary0.8AR1")]<-"none"
srdat$paramdirection[srdat$nameOM%in%c("incLinearcap2x","incLinearProd1.5x")]<-"increase"
srdat$paramdirection[srdat$nameOM%in%c("decLinearProd0.25xShiftCap1.5x")]<-"both"

aavdf$paramdirection<-"decrease"
aavdf$paramdirection[aavdf$nameOM%in%c("stationary0.4AR1","stationary0.8AR1")]<-"none"
aavdf$paramdirection[aavdf$nameOM%in%c("incLinearcap2x","incLinearProd1.5x")]<-"increase"
aavdf$paramdirection[aavdf$nameOM%in%c("decLinearProd0.25xShiftCap1.5x")]<-"both"

hcrdat$changetype<-"linear"
hcrdat$changetype[hcrdat$nameOM%in%c("stationary0.4AR1","stationary0.8AR1")]<-"stable"
hcrdat$changetype[hcrdat$nameOM%in%c("regProd0.5x","regProd0.25x","regCap0.25x")]<-"regime"
hcrdat$changetype[hcrdat$nameOM%in%c("decLinearProd0.25xShiftCap1.5x")]<-"both"

srdat$changetype<-"linear"
srdat$changetype[srdat$nameOM%in%c("stationary0.4AR1","stationary0.8AR1")]<-"stable"
srdat$changetype[srdat$nameOM%in%c("regProd0.5x","regProd0.25x","regCap0.25x")]<-"regime"
srdat$changetype[srdat$nameOM%in%c("decLinearProd0.25xShiftCap1.5x")]<-"both"


aavdf$changetype<-"linear"
aavdf$changetype[aavdf$nameOM%in%c("stationary0.4AR1","stationary0.8AR1")]<-"stable"
aavdf$changetype[aavdf$nameOM%in%c("regProd0.5x","regProd0.25x","regCap0.25x")]<-"regime"
aavdf$changetype[aavdf$nameOM%in%c("decLinearProd0.25xShiftCap1.5x")]<-"both"



om_labels <- c(
  "stationary0.4AR1"                  = "Stationary\nAR1 = 0.4",
  "stationary0.8AR1"                  = "Stationary\nAR1 = 0.8",
  "decLinearcap0.25x"                 = "Declining cap 0.25x",
  "decLinearProd0.25x"                = "Declining prod 0.25x",
  "incLinearProd1.5x"                 = "Increasing prod 1.5x",
  "incLinearcap2x"                    = "Increasing cap 2x",
  "regProd0.5x"                       = "Regime prod 0.5x",
  "regProd0.25x"                      = "Regime prod 0.25x",
  "regCap0.25x"                       = "Regime cap\n0.25x",
  "decLinearProd0.25xShiftCap1.5x"    = "Dec. prod 0.25x\nShift cap 1.5x",
  "decLinearProd0.5xdecLinearCap0.5x" = "Dec. prod 0.5x\nDec. cap 0.5x"
)


srdat$nameOM <- factor(
  srdat$nameOM,
  levels = names(om_labels),     # row order = order listed above
  labels = unname(om_labels)
)


hcrdat$nameOM <- factor(
  hcrdat$nameOM,
  levels = names(om_labels),     # row order = order listed above
  labels = unname(om_labels)
)



unique(hcrdat$rp_type)
rp_labels <- c(
           "autocorr"=  "Stationary",
          "both"=   "Stationary~S[gen]~S[MSY]",
           "both_tv_u_smsy"=  "Stationary~S[gen]",
           "rwa"=  "`Time-varying`"
)

head(aavdf)


srdat$rp_type <- factor(
  srdat$rp_type,
  levels = names(rp_labels),     # row order = order listed above
  labels = unname(rp_labels)
)


hcrdat$rp_type <- factor(
  hcrdat$rp_type,
  levels = names(rp_labels),     # row order = order listed above
  labels = unname(rp_labels)
)





aavdf <- hcrdat[, .(inv.aav = 1/(sum(abs(diff(totalCatch))) / sum(totalCatch))),
                          by = .(scenario, iteration, nameOM, nameMP,  hcr, rp_type, freq_assess, management_type,
                            changetype,paramdirection,paramvary)]

head(aavdf)
#save efforts half way
saveRDS(aavdf, "data/cls/aavdf_large_scn.rds")
saveRDS(hcrdat, "data/cls/hcrdat_large_scn.rds")
saveRDS(srdat, "data/cls/srdat_large_scn.rds")
#last run on 23/Dez/2026


#=================================================
#If above code has been run
#aavdf<-readRDS("data/cls/aavdf_large_scn.rds")
#hcrdat<-readRDS("data/cls/hcrdat_large_scn.rds")
#srdat<-readRDS("data/cls/srdat_large_scn.rds")



scn<-unique(hcrdat$nameOM)
#scn<-c("regProd2to0.5",
#"regCap0.25",
#"decLinearProd2to0.5",
#"decLinearcap0.25",
#"stationarylAR1")

#comparisons to do: compare each one of the managemet procedurs
#hcrdat$freq_assess     
#hcrdat$rp_type         
#hcrdat$hcr             
#hcrdat$management_type 



#For 4 scenarios

#in terms of status, spawner abundance, catch aav  


#compare assessment frequency
#which assess_freq is better? A: it doesn't matter much

rps<-unique(srdat$rp_type)


for(sc in seq_along(scn)){
  #sc<-4
  spawn_plotlist_freq_assess<-list()
  catch_plotlist_freq_assess<-list()
  aav_plotlist_freq_assess<-list()
  status_plotlist_freq_assess<-list()
  smsy_plotlist_freq_assess<-list()
  umsy_plotlist_freq_assess<-list()
  sgen_plotlist_freq_assess<-list()



  for(rp in seq_along(rps)){
    #rp=2
    srdat_plot_freq_assess<-srdat[srdat$nameOM%in%scn[sc]&
                  srdat$rp_type==rps[rp],]

    hcrdat_plot_freq_assess<-hcrdat[hcrdat$nameOM%in%scn[sc]&
                  hcrdat$rp_type==rps[rp],]

    aav_plot_freq_assess<-aavdf[aavdf$nameOM==scn[sc]&
                  aavdf$rp_type==rps[rp],]

    
  summspwdat <- srdat_plot_freq_assess|>
  group_by(year, freq_assess, management_type, hcr) |>
  summarise(
    q10 = quantile(spawners, 0.10),
    q50 = quantile(spawners, 0.50),
    q90 = quantile(spawners, 0.90),
    sMSY= unique(sMSY),
    .groups = "drop"
  )
    #summspwdat
  ylimlow<-min(summspwdat$q10)
  ylimhigh<-max(summspwdat$q90)

  spawn_plotlist_freq_assess[[rp]]<-ggplot(summspwdat, aes(x=year, q50,
    colour=freq_assess, fill = freq_assess,
    group = freq_assess)) +
  geom_ribbon(aes(ymin = q10, ymax = q90), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1)+
  geom_line(aes(x=year, sMSY),colour="black")+
  facet_grid(management_type~hcr)+
  theme_minimal(base_size=16)+
  coord_cartesian(ylim = c(ylimlow, ylimhigh))+
  scale_colour_viridis_d(end=.8) +
  scale_fill_viridis_d(end=.8) +
  labs(x = "Year", y = "Spawners", 
    title = paste("Spawner Abundance for scenario",scn[sc],"and ref pts from",rps[rp], "model"))


  #catch data
  
  summcatdat <- hcrdat_plot_freq_assess|>
  group_by(year, freq_assess, management_type, hcr) |>
  summarise(
    q10 = quantile(totalCatch, 0.10),
    q50 = quantile(totalCatch, 0.50),
    q90 = quantile(totalCatch, 0.90),
    .groups = "drop"
  )
  ylimlow<-min(summcatdat$q10)
  ylimhigh<-max(summcatdat$q90)
  catch_plotlist_freq_assess[[rp]]<-ggplot(summcatdat, aes(x=year, y=q50,
    colour=freq_assess, fill = freq_assess,
    group = freq_assess)) +
    geom_ribbon(aes(ymin = q10, ymax = q90), alpha = 0.2, colour = NA) +
    geom_line(linewidth = 1)+
    facet_grid(management_type~hcr)+
    theme_minimal(base_size=16)+
    coord_cartesian(ylim = c(ylimlow, ylimhigh))+
    scale_colour_viridis_d(end=.8) +
    scale_fill_viridis_d(end=.8) +
    labs(x = "Year", y = "Spawners", 
    title = paste("Total catch for scenario",scn[sc],"and ref pts from",rps[rp], "model"))

  
   
  aav_plotlist_freq_assess[[rp]]<-ggplot(aav_plot_freq_assess)+
  geom_boxplot(aes(x = interaction(freq_assess, management_type),y=value,colour=freq_assess,fill=management_type), alpha=.6, outliers=FALSE)+
  facet_grid(~hcr)+
  theme_minimal(base_size=16)+
  scale_colour_viridis_d(end=.8)+
  scale_fill_viridis_d(end=.8)+
   labs(x = "Year", y = "AAV",
    title = paste("AAV for scenario",scn[sc],"and ref pts from",rps[rp], "model"))+
       theme(axis.text.x = element_text(angle = 45, hjust = 1))



  status_plotlist_freq_assess[[rp]]<-ggplot(hcrdat_plot_freq_assess)+
  geom_bar(aes(x=year-50, fill=wsp.status),position = "fill")+
  scale_fill_manual(values = statusCols)+
  facet_grid(management_type+freq_assess~hcr)+
  ylab('Proportion of simulations')+
  xlab('Years of simulation')+
  ggtitle( paste("status for",scn[sc],"and ref pts from",rps[rp], "model"))+
  theme_bw(12)+
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),legend.position = "bottom")



  
  summsmsydat <- hcrdat_plot_freq_assess|>
  group_by(year, freq_assess, management_type, hcr) |>
  summarise(
    sMSYq10 = quantile(upperObsBM/.8, 0.10),
    sMSYq50 = quantile(upperObsBM/.8, 0.50),
    sMSYq90 = quantile(upperObsBM/.8, 0.90),
    .groups = "drop"
  )
    

  smsy_plotlist_freq_assess[[rp]]<-ggplot(hcrdat_plot_freq_assess, aes(x=year, y=upperObsBM/.8,
    colour=freq_assess, fill = freq_assess,
    group = freq_assess)) +
  stat_summary(
    fun.data = function(x) {      qs <- quantile(x, c(0.10, 0.5, 0.90))
      data.frame(ymin = qs[1],ymax = qs[3])
    },
    geom = "ribbon",alpha = 0.2,colour = NA)+
  stat_summary(
    fun = median, geom = "line", linewidth = 1) +
  geom_line(data=srdat_plot_freq_assess, aes(year,sMSY), color="black", linewidth=1.2)+
  facet_grid(management_type~hcr)+
  theme_minimal(base_size=16)+
  coord_cartesian(ylim = c(min(hcrdat_plot_freq_assess$upperObsBM/.8), max(hcrdat_plot_freq_assess$upperObsBM/.8)))+
  scale_colour_viridis_d(end=.8) +
  scale_fill_viridis_d(end=.8) +
  labs(x = "Year", y =  expression(paste(S[MSY])), 
    title = paste( "Smsy estimates for scenario",scn[sc],"and ref pts from",rps[rp], "model"))


  umsy_plotlist_freq_assess[[rp]]<-ggplot(hcrdat_plot_freq_assess, aes(x=year, y=UmsyBM,
    colour=freq_assess, fill = freq_assess,
    group = freq_assess)) +
  stat_summary(
    fun.data = function(x) { qs <- quantile(x, c(0.10, 0.5, 0.90))
      data.frame(ymin = qs[1],ymax = qs[3])
    },
    geom = "ribbon",alpha = 0.2,colour = NA)+
  stat_summary(
    fun = median, geom = "line", linewidth = 1) +
  geom_line(data=srdat_plot_freq_assess, aes(year,uMSY), color="black", linewidth=1.2)+
  facet_grid(management_type~hcr)+
  theme_minimal(base_size=16)+
  coord_cartesian(ylim = c(0, 1))+
  scale_colour_viridis_d(end=.8) +
  scale_fill_viridis_d(end=.8) +
  labs(x = "Year", y = expression(paste(U[MSY])), 
    title = paste("Umsy estimates for scenario",scn[sc],"and ref pts from",rps[rp], "model"))


  sgen_plotlist_freq_assess[[rp]]<-ggplot(hcrdat_plot_freq_assess, aes(x=year, y=lowerObsBM,
    colour=freq_assess, fill = freq_assess,
    group = freq_assess)) +
  stat_summary(
    fun.data = function(x) {      qs <- quantile(x, c(0.10, 0.5, 0.90))
      data.frame(ymin = qs[1],ymax = qs[3])
    },
    geom = "ribbon",alpha = 0.2,colour = NA)+
  stat_summary(
    fun = median, geom = "line", linewidth = 1) +
  geom_line(data=srdat_plot_freq_assess, aes(year,sGen), color="black", linewidth=1.2)+
  facet_grid(management_type~hcr)+
  theme_minimal(base_size=16)+
  coord_cartesian(ylim = c(min(hcrdat_plot_freq_assess$lowerObsBM), max(hcrdat_plot_freq_assess$lowerObsBM)))+
  scale_colour_viridis_d(end=.8) +
  scale_fill_viridis_d(end=.8) +
  labs(x = "Year", y = expression(paste(S[gen])), 
    title = paste("Sgen estimates for scenario",scn[sc],"and ref pts from",rps[rp], "model"))

  }

all_plots <- c(spawn_plotlist_freq_assess, catch_plotlist_freq_assess, aav_plotlist_freq_assess, 
   status_plotlist_freq_assess,smsy_plotlist_freq_assess, umsy_plotlist_freq_assess,sgen_plotlist_freq_assess)
pdf(paste0("figs_brainstorm/assess_freq_comparison/",scn[sc],"_and_",rps[rp],"_freqassess_plots.pdf"), width = 16, height = 12)
invisible(lapply(all_plots, print))
dev.off()
  

 
}
   
#what is the best set of reference points? 
fqs<-unique(srdat$freq_assess)
scen<-unique(simPars$nameOM)
for(sc in seq_along(scn)){
  #sc<-4
  spawn_plotlist_refpoint<-list()
  catch_plotlist_refpoint<-list()
  aav_plotlist_refpoint<-list()
  status_plotlist_refpoint<-list()
  smsy_plotlist_refpoint<-list()
  umsy_plotlist_refpoint<-list()
  sgen_plotlist_refpoint<-list()

  #spawn_plotlist_hcr<-list()
  #catch_plotlist_hcr<-list()
  #aav_plotlist_hcr<-list()
  #status_plotlist_hcr<-list()
  #smsy_plotlist_hcr<-list()
  #umsy_plotlist_hcr<-list()
  #sgen_plotlist_hcr<-list()

  for(fa in seq_along(fqs)){
    #fa=2
    srdat_plot_refpoint<-srdat[srdat$nameOM%in%scn[sc]&
                  srdat$freq_assess==fqs[fa],]

    hcrdat_plot_refpoint<-hcrdat[hcrdat$nameOM%in%scn[sc]&
                  hcrdat$freq_assess==fqs[fa],]

    aav_plot_refpoint<-aavdf[aavdf$nameOM==scn[sc]&
                  aavdf$freq_assess==fqs[fa],]

 
  
    
  summspwdat <- srdat_plot_refpoint|>
  group_by(year, rp_type, management_type, hcr) |>
  summarise(
    q10 = quantile(spawners, 0.10),
    q50 = quantile(spawners, 0.50),
    q90 = quantile(spawners, 0.90),
    sMSY= unique(sMSY),
    .groups = "drop"
  )
  ylimlow<-min(summspwdat$q10)
  ylimhigh<-max(summspwdat$q90)
   
  #summspwdat
  spawn_plotlist_refpoint[[fa]]<-ggplot(summspwdat, aes(x=year, q50,
    colour=rp_type, fill = rp_type,
    group = rp_type)) +
  geom_ribbon(aes(ymin = q10, ymax = q90), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1)+
  geom_line(aes(x=year, sMSY),colour="black")+
  facet_grid(management_type~hcr)+
  theme_minimal(base_size=16)+
  coord_cartesian(ylim = c(ylimlow, ylimhigh))+
  scale_colour_viridis_d(end=.8) +
  scale_fill_viridis_d(end=.8) +
  labs(x = "Year", y = "Spawners", 
    title = paste("Spawner Abundance for scenario",scn[sc],"and assessment every",fqs[fa]))


  #catch data
  
  summcatdat <- hcrdat_plot_refpoint|>
  group_by(year, rp_type, management_type, hcr) |>
  summarise(
    q10 = quantile(totalCatch, 0.10),
    q50 = quantile(totalCatch, 0.50),
    q90 = quantile(totalCatch, 0.90),
    .groups = "drop"
  )

  ylimlow<-min(summcatdat$q10)
  ylimhigh<-max(summcatdat$q90)
  catch_plotlist_refpoint[[fa]]<-ggplot(summcatdat, aes(x=year, y=q50,
    colour=rp_type, fill = rp_type,
    group = rp_type)) +
    geom_ribbon(aes(ymin = q10, ymax = q90), alpha = 0.2, colour = NA) +
    geom_line(linewidth = 1)+
    facet_grid(management_type~hcr)+
    theme_minimal(base_size=16)+
    coord_cartesian(ylim = c(ylimlow, ylimhigh))+
    scale_colour_viridis_d(end=.8) +
    scale_fill_viridis_d(end=.8) +
    labs(x = "Year", y = "Spawners", 
    title = paste("Total catch for scenario",scn[sc],"and assessment every",fqs[fa]))

   
  aav_plotlist_refpoint[[fa]]<-ggplot(aav_plot_refpoint)+
     geom_boxplot(aes(x = interaction(rp_type, management_type),y=inv.aav,colour=rp_type, fill= management_type),alpha=.6, outliers=FALSE)+
     facet_grid(~hcr)+
     theme_minimal(base_size=16)+
     scale_colour_viridis_d(end=.8)+
     scale_fill_viridis_d(end=.8)+
      labs(x = "Year", y = "AAV",
       title = paste("AAV for scenario",scn[sc],"and assessment every",fqs[fa]))+
       theme(axis.text.x = element_text(angle = 45, hjust = 1))

  


  status_plotlist_refpoint[[fa]]<-ggplot(hcrdat_plot_refpoint)+
  geom_bar(aes(x=year-50, fill=wsp.status),position = "fill")+
  scale_fill_manual(values = statusCols)+
  facet_grid(management_type+rp_type~hcr)+
  ylab('Proportion of simulations')+
  xlab('Years of simulation')+
  ggtitle( paste("status for",scn[sc],"and assessment every",fqs[fa]))+
  theme_bw(12)+
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),legend.position = "bottom")



  
  summsmsydat <- hcrdat_plot_refpoint|>
  group_by(year, rp_type, management_type, hcr) |>
  summarise(
    sMSYq10 = quantile(upperObsBM/.8, 0.10),
    sMSYq50 = quantile(upperObsBM/.8, 0.50),
    sMSYq90 = quantile(upperObsBM/.8, 0.90),
    .groups = "drop"
  )
    

  smsy_plotlist_refpoint[[fa]]<-ggplot(hcrdat_plot_refpoint, aes(x=year, y=upperObsBM/.8,
    colour=rp_type, fill = rp_type,
    group = rp_type)) +
  stat_summary(
    fun.data = function(x) {      qs <- quantile(x, c(0.10, 0.5, 0.90))
      data.frame(ymin = qs[1],ymax = qs[3])
    },
    geom = "ribbon",alpha = 0.2,colour = NA)+
  stat_summary(
    fun = median, geom = "line", linewidth = 1) +
  geom_line(data=srdat_plot_refpoint, aes(year,sMSY), color="black", linewidth=1.2)+
  facet_grid(management_type~hcr)+
  theme_minimal(base_size=16)+
  coord_cartesian(ylim = c(min(hcrdat_plot_refpoint$upperObsBM/.8), max(hcrdat_plot_refpoint$upperObsBM/.8)))+
  scale_colour_viridis_d(end=.8) +
  scale_fill_viridis_d(end=.8) +
  labs(x = "Year", y =  expression(paste(S[MSY])), 
    title = paste( "Smsy estimates for scenario","and assessment every",fqs[fa]))


  umsy_plotlist_refpoint[[fa]]<-ggplot(hcrdat_plot_refpoint, aes(x=year, y=UmsyBM,
    colour=rp_type, fill = rp_type,
    group = rp_type)) +
  stat_summary(
    fun.data = function(x) { qs <- quantile(x, c(0.10, 0.5, 0.90))
      data.frame(ymin = qs[1],ymax = qs[3])
    },
    geom = "ribbon",alpha = 0.2,colour = NA)+
  stat_summary(
    fun = median, geom = "line", linewidth = 1) +
  geom_line(data=srdat_plot_refpoint, aes(year,uMSY), color="black", linewidth=1.2)+
  facet_grid(management_type~hcr)+
  theme_minimal(base_size=16)+
  coord_cartesian(ylim = c(0, 1))+
  scale_colour_viridis_d(end=.8) +
  scale_fill_viridis_d(end=.8) +
  labs(x = "Year", y = expression(paste(U[MSY])), 
    title = paste("Umsy estimates for scenario",scn[sc],"and assessment every",fqs[fa]))


  sgen_plotlist_refpoint[[fa]]<-ggplot(hcrdat_plot_refpoint, aes(x=year, y=lowerObsBM,
    colour=rp_type, fill = rp_type,
    group = rp_type)) +
  stat_summary(
    fun.data = function(x) {      qs <- quantile(x, c(0.10, 0.5, 0.90))
      data.frame(ymin = qs[1],ymax = qs[3])
    },
    geom = "ribbon",alpha = 0.2,colour = NA)+
  stat_summary(
    fun = median, geom = "line", linewidth = 1) +
  geom_line(data=srdat_plot_refpoint, aes(year,sGen), color="black", linewidth=1.2)+
  facet_grid(management_type~hcr)+
  theme_minimal(base_size=16)+
  coord_cartesian(ylim = c(0, 50000))+
  scale_colour_viridis_d(end=.8) +
  scale_fill_viridis_d(end=.8) +
  labs(x = "Year", y = expression(paste(S[gen])), 
    title = paste("Sgen estimates for scenario",scn[sc],"and assessment every",fqs[fa]))

  }

all_plots <- c(spawn_plotlist_refpoint, catch_plotlist_refpoint, aav_plotlist_refpoint, 
   status_plotlist_refpoint,smsy_plotlist_refpoint, umsy_plotlist_refpoint,sgen_plotlist_refpoint)
pdf(paste0("figs_brainstorm/ref_point_comparison/",scen[sc],"_",fqs[fa],"_refpoint_plots.pdf"), width = 16, height = 12)
invisible(lapply(all_plots, print))
dev.off()
  


 
}



#################################################

#plots by scenario group
scn_type<-unique(aavdf$paramvary)
fqs<-unique(srdat$freq_assess)

for(n in seq_along(scn_type)){
  #sc<-4
  spawn_plotlist_rp_scngrp<-list()
  catch_plotlist_rp_scngrp<-list()
  aav_plotlist_rp_scngrp<-list()
  status_plotlist_rp_scngrp<-list()
  smsy_plotlist_rp_scngrp<-list()
  umsy_plotlist_rp_scngrp<-list()
  sgen_plotlist_rp_scngrp<-list()

  #spawn_plotlist_hcr<-list()
  #catch_plotlist_hcr<-list()
  #aav_plotlist_hcr<-list()
  #status_plotlist_hcr<-list()
  #smsy_plotlist_hcr<-list()
  #umsy_plotlist_hcr<-list()
  #sgen_plotlist_hcr<-list()

  for(fa in seq_along(fqs)){
    #fa=2
    srdat_plot_refpoint<-srdat[srdat$paramvary== scn_type[n]&
                  srdat$freq_assess==fqs[fa],]

    hcrdat_plot_refpoint<-hcrdat[hcrdat$paramvary== scn_type[n]&
                  hcrdat$freq_assess==fqs[fa],]

    aav_plot_refpoint<-aavdf[aavdf$paramvary== scn_type[n]&
                  aavdf$freq_assess==fqs[fa],]

 
  
    
  summspwdat <- srdat_plot_refpoint|>
  group_by(year, rp_type, management_type, hcr,nameOM) |>
  summarise(
    q10 = quantile(spawners, 0.10),
    q50 = quantile(spawners, 0.50),
    q90 = quantile(spawners, 0.90),
    sMSY= unique(sMSY),
    .groups = "drop"
  )
  ylimlow<-min(summspwdat$q10)
  ylimhigh<-max(summspwdat$q90)
   
  #summspwdat
  spawn_plotlist_refpoint[[fa]]<-ggplot(summspwdat, aes(x=year, q50,
    colour=rp_type, fill = rp_type,
    group = rp_type)) +
  geom_ribbon(aes(ymin = q10, ymax = q90), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1)+
  geom_line(aes(x=year, sMSY),colour="black")+
  facet_grid(management_type+hcr~nameOM)+
  theme_minimal(base_size=16)+
  coord_cartesian(ylim = c(ylimlow, ylimhigh))+
  scale_colour_viridis_d(end=.8) +
  scale_fill_viridis_d(end=.8) +
  labs(x = "Year", y = "Spawners", 
    title = paste("Spawner Abundance for scenario",scn[sc],"and assessment every",fqs[fa]))


  


  #catch data
  
  summcatdat <- hcrdat_plot_refpoint|>
  group_by(year, rp_type, management_type, hcr) |>
  summarise(
    q10 = quantile(totalCatch, 0.10),
    q50 = quantile(totalCatch, 0.50),
    q90 = quantile(totalCatch, 0.90),
    .groups = "drop"
  )

  ylimlow<-min(summcatdat$q10)
  ylimhigh<-max(summcatdat$q90)
  catch_plotlist_refpoint[[fa]]<-ggplot(summcatdat, aes(x=year, y=q50,
    colour=rp_type, fill = rp_type,
    group = rp_type)) +
    geom_ribbon(aes(ymin = q10, ymax = q90), alpha = 0.2, colour = NA) +
    geom_line(linewidth = 1)+
    facet_grid(management_type~hcr)+
    theme_minimal(base_size=16)+
    coord_cartesian(ylim = c(ylimlow, ylimhigh))+
    scale_colour_viridis_d(end=.8) +
    scale_fill_viridis_d(end=.8) +
    labs(x = "Year", y = "Spawners", 
    title = paste("Total catch for scenario",scn[sc],"and assessment every",fqs[fa]))

   
  aav_plotlist_refpoint[[fa]]<-ggplot(aav_plot_refpoint)+
     geom_boxplot(aes(x = interaction(rp_type, management_type),y=inv.aav,colour=rp_type, fill= management_type),alpha=.6, outliers=FALSE)+
     facet_grid(~hcr)+
     theme_minimal(base_size=16)+
     scale_colour_viridis_d(end=.8)+
     scale_fill_viridis_d(end=.8)+
      labs(x = "Year", y = "AAV",
       title = paste("1/AAV for scenario",scn[sc],"and assessment every",fqs[fa]))+
       theme(axis.text.x = element_text(angle = 45, hjust = 1))

  


  status_plotlist_refpoint[[fa]]<-ggplot(hcrdat_plot_refpoint)+
  geom_bar(aes(x=year-50, fill=wsp.status),position = "fill")+
  scale_fill_manual(values = statusCols)+
  facet_grid(management_type+rp_type~hcr)+
  ylab('Proportion of simulations')+
  xlab('Years of simulation')+
  ggtitle( paste("status for",scn[sc],"and assessment every",fqs[fa]))+
  theme_bw(12)+
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),legend.position = "bottom")



  
  summsmsydat <- hcrdat_plot_refpoint|>
  group_by(year, rp_type, management_type, hcr) |>
  summarise(
    sMSYq10 = quantile(upperObsBM/.8, 0.10),
    sMSYq50 = quantile(upperObsBM/.8, 0.50),
    sMSYq90 = quantile(upperObsBM/.8, 0.90),
    .groups = "drop"
  )
    

  smsy_plotlist_refpoint[[fa]]<-ggplot(hcrdat_plot_refpoint, aes(x=year, y=upperObsBM/.8,
    colour=rp_type, fill = rp_type,
    group = rp_type)) +
  stat_summary(
    fun.data = function(x) {      qs <- quantile(x, c(0.10, 0.5, 0.90))
      data.frame(ymin = qs[1],ymax = qs[3])
    },
    geom = "ribbon",alpha = 0.2,colour = NA)+
  stat_summary(
    fun = median, geom = "line", linewidth = 1) +
  geom_line(data=srdat_plot_refpoint, aes(year,sMSY), color="black", linewidth=1.2)+
  facet_grid(management_type~hcr)+
  theme_minimal(base_size=16)+
  coord_cartesian(ylim = c(min(hcrdat_plot_refpoint$upperObsBM/.8), max(hcrdat_plot_refpoint$upperObsBM/.8)))+
  scale_colour_viridis_d(end=.8) +
  scale_fill_viridis_d(end=.8) +
  labs(x = "Year", y =  expression(paste(S[MSY])), 
    title = paste( "Smsy estimates for scenario","and assessment every",fqs[fa]))


  umsy_plotlist_refpoint[[fa]]<-ggplot(hcrdat_plot_refpoint, aes(x=year, y=UmsyBM,
    colour=rp_type, fill = rp_type,
    group = rp_type)) +
  stat_summary(
    fun.data = function(x) { qs <- quantile(x, c(0.10, 0.5, 0.90))
      data.frame(ymin = qs[1],ymax = qs[3])
    },
    geom = "ribbon",alpha = 0.2,colour = NA)+
  stat_summary(
    fun = median, geom = "line", linewidth = 1) +
  geom_line(data=srdat_plot_refpoint, aes(year,uMSY), color="black", linewidth=1.2)+
  facet_grid(management_type~hcr)+
  theme_minimal(base_size=16)+
  coord_cartesian(ylim = c(0, 1))+
  scale_colour_viridis_d(end=.8) +
  scale_fill_viridis_d(end=.8) +
  labs(x = "Year", y = expression(paste(U[MSY])), 
    title = paste("Umsy estimates for scenario",scn[sc],"and assessment every",fqs[fa]))


  sgen_plotlist_refpoint[[fa]]<-ggplot(hcrdat_plot_refpoint, aes(x=year, y=lowerObsBM,
    colour=rp_type, fill = rp_type,
    group = rp_type)) +
  stat_summary(
    fun.data = function(x) {      qs <- quantile(x, c(0.10, 0.5, 0.90))
      data.frame(ymin = qs[1],ymax = qs[3])
    },
    geom = "ribbon",alpha = 0.2,colour = NA)+
  stat_summary(
    fun = median, geom = "line", linewidth = 1) +
  geom_line(data=srdat_plot_refpoint, aes(year,sGen), color="black", linewidth=1.2)+
  facet_grid(management_type~hcr)+
  theme_minimal(base_size=16)+
  coord_cartesian(ylim = c(0, 50000))+
  scale_colour_viridis_d(end=.8) +
  scale_fill_viridis_d(end=.8) +
  labs(x = "Year", y = expression(paste(S[gen])), 
    title = paste("Sgen estimates for scenario",scn[sc],"and assessment every",fqs[fa]))

  }

all_plots <- c(spawn_plotlist_refpoint, catch_plotlist_refpoint, aav_plotlist_refpoint, 
   status_plotlist_refpoint,smsy_plotlist_refpoint, umsy_plotlist_refpoint,sgen_plotlist_refpoint)
pdf(paste0("figs_brainstorm/ref_point_comparison/",scen[sc],"_",fqs[fa],"_refpoint_plots.pdf"), width = 16, height = 12)
invisible(lapply(all_plots, print))
dev.off()
  


 
}
