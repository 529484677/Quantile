

  
library(readxl)
library(survival)
library(here)


load("RData.RData")  # load data
KM.fit = survfit(Surv(RData$Time, RData$Delta)  ~  1, conf.type="log")  # Kaplan-Meier survival curve 
plot(KM.fit 
     , xlab='Survival time (in months)', ylab = 'Survival probability'
     , ylim=c(0.6,1)
     , conf.int = T)
 

fig_folder = here("Figure 1")
png(
  file = here(fig_folder, "Figure 1.png"),  # folder
  width = 5.5,    
  height = 4.5,    
  units = "in",
  res = 300      
)
plot(KM.fit 
     , xlab='Survival time (in months)', ylab = 'Survival probability'
     , ylim=c(0.6,1)
     , conf.int = T)
dev.off()


  






 
 

