# if you have new sims results, those need be compiled and processed with plot_sim_cluster_large_scn first


library(samEst)

library(samSim)
library(ggplot2)
library(dplyr)
library(cowplot)
library(data.table)
library(stringi)

aavdf<-readRDS("data/cls/aavdf_large_scn.rds")
hcrdat<-readRDS("data/cls/hcrdat_large_scn.rds")
srdat<-readRDS("data/cls/srdat_large_scn.rds")



head(hcrdat)

#trade off plots

setDT(hcrdat)

iter_catch_df <- hcrdat[, .(median = median(totalCatch),
                      q10    = quantile(totalCatch, 0.1),
                      q90    = quantile(totalCatch, 0.9),
                      mean   = mean(totalCatch)),
                  by = .(nameOM, nameMP, freq_assess, rp_type, hcr,
                         management_type, paramvary, paramdirection, changetype, iteration)]


mediancatchdf<- iter_catch_df[, .(median = median(median),
                             q10    = median(q10),
                             q90    = median(q90),
                             mean   = median(mean)),
                  by = .(nameOM, nameMP, freq_assess, rp_type, hcr,
                         management_type, paramvary, paramdirection, changetype)]

 mediancatchdf[, `:=`(median_norm = median / max(median),
              q10_norm = q10 /  max(q10),
              q90_norm = q90 /  max(q90),
              mean_norm = mean / max(mean)),
       by = nameOM]  

mediancatchdf$variable<-"catch"
setDT(srdat)
head(mediancatchdf)
unique(mediancatchdf$nameOM)
summary(mediancatchdf$mean_norm[mediancatchdf$nameOM=="Regime prod 0.25x"])

iter_spawn_df <- srdat[, .(median = median(spawners),
                      q10= quantile(spawners, 0.1),
                      q90 = quantile(spawners, 0.9),
                      mean = mean(spawners)),
                  by = .(nameOM, nameMP, freq_assess, rp_type, hcr,
                         management_type, paramvary, paramdirection, changetype, iteration)]

medianspawndf<- iter_spawn_df[, .(median = median(median),
                             q10    = median(q10),
                             q90    = median(q90),
                             mean   = median(mean)),
                  by = .(nameOM, nameMP, freq_assess, rp_type, hcr,
                         management_type, paramvary, paramdirection, changetype)]

 medianspawndf[, `:=`(median_norm = median / max(median),
              q10_norm = q10 /  max(median),
              q90_norm = q90 /  max(median),
              mean_norm = mean / max(mean)),
       by = nameOM]  


medianspawndf$variable<-"spawners"


dim(mediancatchdf)
dim( medianspawndf)



setDT(aavdf)
medianaavdf<- aavdf[, .(median = median(1/aav),
                      q10= quantile(1/aav, 0.1),
                      q90 = quantile(1/aav, 0.9),
                      mean = median(1/aav)),
                  by = .(nameOM, nameMP, freq_assess, rp_type, hcr,
                         management_type, paramvary, paramdirection, changetype)]

 medianaavdf[, `:=`(median_norm = median / max(median),
              q10_norm = q10 /  max(median),
              q90_norm = q90 /  max(median),
              mean_norm = mean / max(mean)),
       by = nameOM]  

medianaavdf$variable<-"1/AAV"
dim(medianaavdf)

pct_above_upper <- hcrdat[, .(pct_above_upper = 100 * mean(aboveUpperBM)),
                          by = .(nameOM, nameMP, freq_assess, rp_type, hcr,
                         management_type, paramvary, paramdirection, changetype, iteration)]

aboveubmdf<- pct_above_upper[, .(median = median(pct_above_upper),
                                           q10 = quantile(pct_above_upper, 0.1),
                                           q90 = quantile(pct_above_upper, 0.9),
                                           mean = mean(pct_above_upper)),
                                       by = .(nameOM, nameMP, freq_assess, rp_type, hcr,
                         management_type, paramvary, paramdirection, changetype)]

aboveubmdf[, `:=`(median_norm = median / max(median),
              q10_norm = q10 /  max(median),
              q90_norm = q90 /  max(median),
              mean_norm = mean / max(mean)),
       by = nameOM]  
aboveubmdf$variable<-"% above upper bm"

dim(aboveubmdf)
unique(all_comp_d$rp_type)

all_comp_d<- rbind(medianspawndf,mediancatchdf,medianaavdf,aboveubmdf)
#all_comp_d$rp_type_label<-"stationary"
#all_comp_d$rp_type_label[all_comp_d$rp_type=="both_tv_u_smsy"]<-"stationary_Sgen"
#all_comp_d$rp_type_label[all_comp_d$rp_type=="both"]<-"stationary_Sgen_Smsy"
#all_comp_d$rp_type_label[all_comp_d$rp_type=="rwa"]<-"time-varying"


all_comp_d5<-all_comp_d[all_comp_d$freq_assess=="5yr",]

#we'll probably want to make e.g. histograms of like delta_performance, for each major category like (forecast across scenarios vs. retro)
#add green status as performance metric


 
 scn_type<-unique(all_comp_d5$paramvary)

 all_comp_d5$rp_type_label<- factor(all_comp_d5$rp_type_label,
                  levels = c("stationary", "stationary_Sgen_Smsy",
                             "stationary_Sgen", "time-varying"))
tradeoff_by_scenario<-list()
all_comp_d5_rp<-all_comp_d5#[all_comp_d5$rp_type_label%in%c("stationary", "stationary_Sgen_Smsy", "time-varying"),]

#om_labels <- c(
#  "stationary0.4AR1"                  = "Stationary\nAR1 = 0.4",
#  "stationary0.8AR1"                  = "Stationary\nAR1 = 0.8",
#  "decLinearcap0.25x"                 = "Declining cap 0.25x",
#  "decLinearProd0.25x"                = "Declining prod 0.25x",
#  "incLinearProd1.5x"                 = "Increasing prod 1.5x",
#  "incLinearcap2x"                    = "Increasing cap 2x",
#  "regProd0.5x"                       = "Regime prod 0.5x",
#  "regProd0.25x"                      = "Regime prod 0.25x",
#  "regCap0.25x"                       = "Regime cap\n0.25x",
#  "decLinearProd0.25xShiftCap1.5x"    = "Dec. prod 0.25x\nShift cap 1.5x",
#  "decLinearProd0.5xdecLinearCap0.5x" = "Dec. prod 0.5x\nDec. cap 0.5x"
#)
n=1
for(n in seq_along( scn_type)){

all_comp_d5_paramvary<-all_comp_d5_rp[all_comp_d5_rp$paramvary== scn_type[n],]


# apply to the data frame used in the plot (and all_comp_d5 if you use it elsewhere)
#all_comp_d5_paramvary$nameOM <- factor(
#  all_comp_d5_paramvary$nameOM,
#  levels = names(om_labels),     # row order = order listed above
#  labels = unname(om_labels)
#)


all_comp_d5_paramvary$variable <- factor(
  all_comp_d5_paramvary$variable,
  levels = c("% above upper bm","spawners", "1/AAV" , "catch" )
)

tradeoffplot<-ggplot(all_comp_d5_paramvary)+
    geom_line(aes(y=median_norm, x=variable, colour=rp_type,group=rp_type),size=2) +
    geom_point(aes(y=median_norm, x=variable, colour=rp_type,group=rp_type),size=3) + 
    theme_bw(14) +
    scale_colour_viridis_d(option="C",end=.8,labels = parse_format()) +
    #scale_colour_discrete()+
    facet_grid(nameOM~hcr+management_type, scales="free")+
    guides(color=guide_legend(title="Reference point"))+
    theme(legend.position='bottom',
       axis.text   = element_text(size = 16),
       axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

nscn<-length(unique(all_comp_d5_paramvary$nameOM))

  ggsave(paste0("figs_brainstorm/trade_off/",scn_type[n],"_tradeoff_plots_4pm.png"), plot=tradeoffplot,
   width = 14, height = nscn*2.+1, units="in", dpi = 600)

head(all_comp_d5_paramvary)
tradeoffplot_mean<-ggplot(all_comp_d5_paramvary)+
    geom_line(aes(y=mean_norm, x=variable, colour=rp_type_label,group=rp_type_label),size=2) +
    geom_point(aes(y=mean_norm, x=variable, colour=rp_type_label,group=rp_type_label),size=3) + 
    theme_bw(14) +
    scale_colour_viridis_d(option="D",end=.8) +
    facet_grid(nameOM~hcr+management_type, scales="free")+
    guides(color=guide_legend(title="Reference point"))+
    theme(legend.position='bottom',
       axis.text   = element_text(size = 16),
       axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))




 
 ggsave(paste0("figs_brainstorm/trade_off/",scn_type[n],"_tradeoff_plots_mean_4pm.png"), plot=tradeoffplot_mean,
   width = 14, height = nscn*2.+1, units="in", dpi = 600)



}












