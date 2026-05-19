
rm(list=ls(all=T))
library("nleqslv") 
library("quantreg")

library(here)
source(here("Shared Functions", "GetEst.R"))
Method = 'MI method'

#=========================================================#
####                parameter setting                  ####
#=========================================================#
set.seed(1)

nsim=500   # simulation times
n=400      # sample size
B=200      # bootstrap times
K=5		   # imputation times

u1 = -1
u2 = 1  # for high cure rate


c0=0  # the parameter to adjust the censoring rate
L=20  # the parameter to adjust the censoring rate


# true value of the parameters
bet0=c(1,1,-1)
gam0=c(1,-1,1) 

p1=length(bet0)
p2=length(gam0)

colZ=(3+1):(3+p1)
colZ=3+(1:p1)
colW=3+p1+(1:p2)
Large=1e4

tau=0.25   # the considered quantile level



#=========================================================#
####                the  sub functions                 ####
#=========================================================#
# the logistic transformation
logitf<-function(u){
  exp(u)/(1+exp(u))
}

# the kernel function
KK<-function(x,hn){
  ans=15/16*(1-(x/hn)^2)^2*(abs(x/hn)<=1)
  return(ans)
}

# the function to generate dataset
gData<-function(n,bet,gam,tau){
  gdata<-function(n,bet,gam,tau){
    z1=runif(n,u1,u2)
    z2 = rbinom(n,1,0.5)
    Z=cbind(1,z1,z2)
    W=Z
    
    gamW=apply(matrix(rep(gam,n),nrow=n,byrow=T)*W,1,sum)  # dim is n*1, 
    peta=logitf(gamW)
    eta = as.numeric(runif(n)<=peta)
    
    # get T
    error=rnorm(n,0,1)
    etau=error-qnorm(tau,0,1)
    TT=apply(matrix(rep(bet,n),nrow=n,byrow=T)*Z,1,sum)+(1+Z[,2])*etau
    Y=(1-eta)*Large+eta*TT
    
    # get C
    Cstar=runif(n, 0, 2*L)*(Z[,2]<0.5) + (runif(n,0,2*L)+1)*(Z[,2]>=0.5)
    C=pmin(Cstar,L)
    
    # get the observation X, delta
    X=pmin(Y,C)
    delta=as.numeric(Y<=C)
    dat=cbind(X,delta,eta,Z)
    colnames(dat)=c("OBS","Dlt","CRID",rep("CovZ",p1))
    
    
    return(dat)
  }
  
  dat = vector('list', nsim)
  for(i in 1:nsim){
    dat[[i]] = gdata(n,bet0,gam0,tau)
  }
  return(dat)
}


#=========================================================#
####                    the main function              ####
#=========================================================#
cen_rate=cure_rate=rep(0,nsim)
hgam=sd_gam=c()
hbet_imp=sd_bet_imp=c()
hbet_ide=sd_bet_ide=c()


ti=Sys.time()
Data = gData(n,bet0,gam0,tau) 


## first compute the band
# source('GetBand.R')
# hn = opthn(10, 5)  # 5-fold cross validation, compute the band of 2 simulated sample using the cross-validatiin
# hn = c(1, hn)  # add the band 1 of Z0
hn = c(1.0000000, 0.9993622, 0.9989602)  # tau=0.25

## then compute beta.est, gamma.est
# source('GetEst.R')
for(i in 1:nsim){
  # dat=gdata(n,bet0,gam0,tau)
  dat = Data[[i]] 
  data=dat[order(dat[,1]),]
  cen_rate[i]=1-sum(dat[,2])/n
  cure_rate[i]=1-sum(dat[,3])/n
  
  # bootstrap method to estimate the parameter and its variance
  hhgam=hhbet_imp=hhbet_ide=c()
  for(b in 1:B){
    # the multiplier -- lam
    lam=rexp(n,1)
    
    Tau=max(data[,1]*data[,2])
    B_nk=NWweight(data[,colZ],hn,lam) 
    
    # initial iterative value of gam & bet
    gam_b=as.vector(glm(data[,2]~data[,5:(3+p1)],binomial)$coef)
    
    ####### esitmation of gam
    resG=ITERgam(Tau,data,B_nk,gam_b,lam)
    
    if(resG$flag==1){
      gam=as.vector(resG$gam)
      hhgam=rbind(hhgam,gam)
      
      ####### estimation of bet
      S=diag(resG$STstar)
      resBet=estBet(Tau,data,B_nk,gam,S,K,lam)
      
      hhbet_imp=rbind(hhbet_imp,resBet$hbet_imp)
      hhbet_ide=rbind(hhbet_ide,resBet$hbet_ide)
    } 
    
    #cat("i=",i," ","b=", b,"\n")
    
  }
  
  if(!is.null(hhgam)){
    hgam=rbind(hgam,apply(hhgam,2,mean))
    sd_gam=rbind(sd_gam,apply(hhgam,2,sd))
    
    hbet_imp=rbind(hbet_imp,apply(hhbet_imp,2,mean))
    sd_bet_imp=rbind(sd_bet_imp,apply(hhbet_imp,2,sd))
    
    hbet_ide=rbind(hbet_ide,apply(hhbet_ide,2,mean))
    sd_bet_ide=rbind(sd_bet_ide,apply(hhbet_ide,2,sd))
  }
  
  if(floor(i/50)==i/50){save.image(file="tmp.RData")}
  
  cat("i=",i,"\n")
}
time.used=Sys.time()-ti


###### result analysis  #####
hatgam=apply(hgam,2,mean)
hatbet_imp=apply(hbet_imp,2,mean)
hatbet_ide=apply(hbet_ide,2,mean)

bias_gam=hatgam-gam0
bias_bet_imp=hatbet_imp-bet0
bias_bet_ide=hatbet_ide-bet0

se_gam=apply(hgam,2,sd)
se_bet_imp=apply(hbet_imp,2,sd)
se_bet_ide=apply(hbet_ide,2,sd)

ESE_gam=apply(sd_gam,2,mean)
ESE_bet_imp=apply(sd_bet_imp,2,mean)
ESE_bet_ide=apply(sd_bet_ide,2,mean)

nsim = nrow(hgam)
Gam0=matrix(rep(gam0,nsim),ncol=p2,nrow=nrow(hgam),byrow=T)
Bet0_imp=matrix(rep(bet0,nsim),ncol=p1,nrow=nrow(hbet_imp),byrow=T)
Bet0_ide=matrix(rep(bet0,nsim),ncol=p1,nrow=nrow(hbet_ide),byrow=T)
MSE_gam=apply((hgam-Gam0)^2,2,mean)
MSE_bet_imp=apply((hbet_imp-Bet0_imp)^2,2,mean)
MSE_bet_ide=apply((hbet_ide-Bet0_ide)^2,2,mean)

CP_gam=apply((hgam+1.96*sd_gam>=Gam0)*(hgam-1.96*sd_gam<=Gam0),2,mean)
CP_bet_imp=apply((hbet_imp+1.96*sd_bet_imp>=Bet0_imp)*(hbet_imp-1.96*sd_bet_imp<=Bet0_imp),2,mean)
CP_bet_ide=apply((hbet_ide+1.96*sd_bet_ide>=Bet0_ide)*(hbet_ide-1.96*sd_bet_ide<=Bet0_ide),2,mean)

cen_ratio=mean(cen_rate)
cure_ratio=mean(cure_rate)

Res=matrix(c(
             bias_gam,bias_bet_imp,
             se_gam,se_bet_imp,
             ESE_gam,ESE_bet_imp,
             CP_gam,CP_bet_imp,
             MSE_gam,MSE_bet_imp),
           ncol=2*p1,byrow=T)
colnames(Res)=c(paste("gamma",0:(p2-1),sep = ""),
                paste("beta",0:(p1-1),sep = ""))
rownames(Res)=c("Bias","SD","SE","CP","MSE")  
Res = t(Res)
cat('---------------------------------------------------------', '\n',
    Method, '\n',
    'Run Time               :', time.used, 'minus or hours', '\n',
    'Sample size            :', n,   '\n',
    'tau                    :', tau,  '\n',
    '---------------------------------------------------------', '\n'
)
print(Res)

##########################
filename = paste(Method,' at tau ',tau, '.csv',sep = '')  # file name of the result
subfolder <- here("Table S20")  #  create a subfolder to save the result
file_path <- here(subfolder, filename)  # file path
write.csv(Res, file = file_path)  # save the result



