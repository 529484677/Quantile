

remove(list = ls())
library(readxl)
Datasummry = function(){

  n = nrow(RData)
  censor.rate = sum(RData$Delta==0) / n
  RData.failure = RData[RData$Delta==1,]
  RData.censor = RData[RData$Delta==0,]
  
  n.failure = nrow(RData.failure)
  n.censor = nrow(RData.censor)
  
  age.mean.failure = mean(RData.failure$Age)
  size.mean.failure = mean(RData.failure$Size)
  age.mean.censor = mean(RData.censor$Age)
  size.mean.censor = mean(RData.censor$Size)
  
  age.SD.failure = sd(RData.failure$Age)
  size.SD.failure = sd(RData.failure$Size)
  age.SD.censor = sd(RData.censor$Age)
  size.SD.censor = sd(RData.censor$Size)
  
  surgery.yes.failure = sum(RData.failure$Surgery==1)
  surgery.yes.failure.prop = sum(RData.failure$Surgery==1) / n.failure
  surgery.no.failure = sum(RData.failure$Surgery==0)
  surgery.no.failure.prop = sum(RData.failure$Surgery==0) / n.failure
  
  surgery.yes.censor = sum(RData.censor$Surgery==1)
  surgery.yes.censor.prop = sum(RData.censor$Surgery==1) / n.censor
  surgery.no.censor = sum(RData.censor$Surgery==0)
  surgery.no.censor.prop = sum(RData.censor$Surgery==0) / n.censor
  
  ER.postv.failure = sum(RData.failure$ER==1)
  ER.postv.failure.prop = sum(RData.failure$ER==1) / n.failure
  ER.negtv.failure = sum(RData.failure$ER==0)
  ER.nebtb.failure.prop = sum(RData.failure$ER==0) / n.failure
  
  ER.postv.censor = sum(RData.censor$ER==1)
  ER.postv.censor.prop = sum(RData.censor$ER==1) / n.censor
  ER.negtv.censor = sum(RData.censor$ER==0)
  ER.nebtb.censor.prop = sum(RData.censor$ER==0) / n.censor
  
  ER.postv.failure = sum(RData.failure$ER==1)
  ER.postv.failure.prop = sum(RData.failure$ER==1) / n.failure
  ER.negtv.failure = sum(RData.failure$ER==0)
  ER.nebtb.failure.prop = sum(RData.failure$ER==0) / n.failure
  
  PR.postv.failure = sum(RData.failure$PR==1)
  PR.postv.failure.prop = sum(RData.failure$PR==1) / n.failure
  PR.negtv.failure = sum(RData.failure$PR==0)
  PR.nebtb.failure.prop = sum(RData.failure$PR==0) / n.failure
  
  PR.postv.censor = sum(RData.censor$PR==1)
  PR.postv.censor.prop = sum(RData.censor$PR==1) / n.censor
  PR.negtv.censor = sum(RData.censor$PR==0)
  PR.nebtb.censor.prop = sum(RData.censor$PR==0) / n.censor
  
  
  cat('-------------Breast cancer survivors---------------','\n'
      , "n = ", n.censor, '\n'
      , "Age at diagnose", round(age.mean.censor,1), "( ", round(age.SD.censor,1), ") ",'\n'
      , "Tumor size     ", round(size.mean.censor,1), "( ", round(size.SD.censor,1), " )",'\n'
      , 'Surgery','\n'
      ,'  Yes ', surgery.yes.censor, ' ', sprintf("%.1f%%", surgery.yes.censor.prop * 100),  '\n'
      ,'  No  ', ' ', surgery.no.censor, ' ', sprintf("%.1f%%", surgery.no.censor.prop * 100), '\n'
      , 'ER status', '\n'
      , '  ER+  ', ER.postv.censor, ' ', sprintf("%.1f%%", ER.postv.censor.prop * 100), '\n'
      , '  ER-  ', ER.negtv.censor, ' ', sprintf("%.1f%%", ER.nebtb.censor.prop * 100), '\n'
      , 'PR status', '\n'
      , '  PR+  ', PR.postv.censor, ' ', sprintf("%.1f%%", PR.postv.censor.prop * 100), '\n'
      , '  PR-  ', PR.negtv.censor, ' ', sprintf("%.1f%%", PR.nebtb.censor.prop * 100), '\n'
      )
  
  
  cat('-------------Breast cancer mortality---------------','\n'
      , "n = ", n.failure, '\n'
      , "Age at diagnose", round(age.mean.failure,1), "( ", round(age.SD.failure,1), ") ",'\n'
      , "Tumor size     ", round(size.mean.failure,1), "( ", round(size.SD.failure,1), " )",'\n'
      , 'Surgery','\n'
      ,'  Yes ', surgery.yes.failure, ' ', sprintf("%.1f%%", surgery.yes.failure.prop * 100),  '\n'
      ,'  No  ', ' ', surgery.no.failure, ' ', sprintf("%.1f%%", surgery.no.failure.prop * 100), '\n'
      , 'ER status', '\n'
      , '  ER+  ', ER.postv.failure, ' ', sprintf("%.1f%%", ER.postv.failure.prop * 100), '\n'
      , '  ER-  ', ER.negtv.failure, ' ', sprintf("%.1f%%", ER.nebtb.failure.prop * 100), '\n'
      , 'PR status', '\n'
      , '  PR+  ', PR.postv.failure, ' ', sprintf("%.1f%%", PR.postv.failure.prop * 100), '\n'
      , '  PR-  ', PR.negtv.failure, ' ', sprintf("%.1f%%", PR.nebtb.failure.prop * 100), '\n'
  )
  
}
load("RData.RData")  # load data
Datasummry()  # describe data




 




  






 
 

