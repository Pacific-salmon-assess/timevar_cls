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


#=================================================
#If above code has been run
aavdf<-readRDS("data/cls/aavdf_large_scn.rds")
hcrdat<-readRDS("data/cls/hcrdat_large_scn.rds")
srdat<-readRDS("data/cls/srdat_large_scn.rds")

#check values of alpha and beta in Srdat

scn<-unique(hcrdat$nameOM)
scen<-unique(simPars$nameOM)

#For 4 scenarios

head(srdat)

summary(srdat[srdat$nameOM=="Stationary\nAR1 = 0.4",])

unique(srdat$scenario[srdat$nameOM=="Stationary\nAR1 = 0.4"& srdat$alpha==2.0])
unique(srdat$scenario[srdat$nameOM=="Stationary\nAR1 = 0.8"& srdat$alpha==2.0])
unique(srdat$scenario[srdat$nameOM=="Declining cap 0.25x"& srdat$alpha==2.0])
unique(srdat$scenario[srdat$nameOM=="Declining prod 0.25x"& srdat$alpha==2.0&srdat$year==61])
unique(srdat$scenario[srdat$nameOM=="Declining prod 0.25x"& srdat$alpha==2.0&srdat$year==61])



range(srdat$alpha[srdat$nameOM=="Declining prod 0.25x"&srdat$year==61])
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
