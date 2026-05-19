## the main functions yto compute gamma.est, beta.est
#
# these functions are different from those of computing bandwidth, although functions have a same name






# calculate the Nadaraya-Watson weights
NWweight<-function(Z,hn,lam){
  MZ=array(apply(Z,2,function(x) rep(x,n)),dim=c(n,n,p1))
  tMZ=aperm(MZ,c(2,1,3))
  dMZ=MZ-tMZ
  
  Kp=array(NA,dim=c(n,n,p1))
  for(i in 1:p1){
    Kp[,,i]=KK(dMZ[,,i],hn[i])
  }
  
  Lam=matrix(lam,nrow=n,ncol=n,byrow=T)
  prodKp=apply(Kp,c(1,2),prod)
  lamKp=prodKp*Lam
  B_nk=lamKp/matrix(apply(lamKp,1,sum),nrow=n,ncol=n,byrow=F)
  return(B_nk)  
}

# calculate the local Nelson-Aalen estimator and return the survival function
LocalKM<-function(Tau,dat,B_nk,omega){
  MX=matrix(dat[,1],ncol=n,nrow=n,byrow=F)
  DelI=matrix(dat[,2],ncol=n,nrow=n,byrow=F)*(MX<=t(MX))
  N=B_nk%*%DelI
  dN=N-cbind(0,N[,1:(n-1)])
  
  tmp1=omega*B_nk
  R=tmp1%*%(MX>=t(MX))   
  tmp2=1-dN/R
  tmp2[is.nan(tmp2)]<-1
  
  S=matrix(apply(tmp2,1,cumprod),ncol=n,nrow=n,byrow=T)    
  S[,dat[,1]>=Tau]=0
  return(S)
}

# calculate the local Nelson-Aalen estimator when imputation method is used
LocalKM2<-function(Tau,dat,B_nk,eta){
  MX=matrix(dat[,1],ncol=n,nrow=n,byrow=F)
  DelI=matrix(dat[,2],ncol=n,nrow=n,byrow=F)*(MX<=t(MX))
  
  tmp=matrix(eta,ncol=n,nrow=n,byrow=T)*B_nk
  N=tmp%*%DelI
  dN=N-cbind(0,N[,1:(n-1)])
  
  R=tmp%*%(MX>=t(MX))   
  tmp2=1-dN/R
  tmp2[is.nan(tmp2)]<-1
  
  S=matrix(apply(tmp2,1,cumprod),ncol=n,nrow=n,byrow=T)    
  S[,dat[,1]>=Tau]=0
  return(S)
}

Omega<-function(dat,gam,STstar){
  gamW=apply(matrix(rep(gam,n),nrow=n,byrow=T)*dat[,colZ],1,sum)
  pigamW=logitf(gamW)
  
  Mdel=matrix(dat[,2],ncol=n,nrow=n,byrow=T)
  Mpi=matrix(pigamW,nrow=n,ncol=n,byrow=T)
  
  tmp1=Mpi*STstar
  ans=Mdel+(1-Mdel)*tmp1/(1-Mpi+tmp1)
  return(ans)
}

# the iteration procedure to estimate gamma
ITERgam<-function(Tau,dat,B_nk,gam_b,lam){   
  omega=matrix(1,ncol=n,nrow=n)
  STstar0=LocalKM(Tau,dat,B_nk,omega)
  eps=1
  while(eps>1e-2){
    omega0=Omega(dat,gam_b,STstar0)
    STstar0=LocalKM(Tau,dat,B_nk,omega=omega0)
    
    EEgam<-function(gam){
      # DFTstar is the digonal elements of FTstar
      gamW=apply(matrix(rep(gam,n),nrow=n,byrow=T)*dat[,colZ],1,sum)
      pigamW=logitf(gamW)
      tmp1=pigamW*(1-diag(STstar0))
      Lam=matrix(lam,nrow=n,ncol=p2,byrow=F)
      tmp2=Lam*dat[,colZ]*(1-pigamW)*(dat[,2]-tmp1)/(1-tmp1)
      
      ans=apply(tmp2,2,sum)
      return(ans)
    }
    
    resGam=nleqslv(gam_b,EEgam,control=list(btol=0.01))
    flag=1
    if(resGam$termcd!=1){
      return(list(flag=0,gam=NULL));break
    }
    gam=resGam$x
    eps=max(abs(gam_b-gam))
    gam_b=gam
  }
  omega=Omega(dat,gam,STstar0)
  STstar=LocalKM(Tau,dat,B_nk,omega)
  return(list(gam=gam,flag=flag,STstar=STstar))
}

# the imputation method to estimate beta
imputation<-function(Tau,dat,B_nk,eta,lam){
  newS=diag(LocalKM2(Tau,dat,B_nk,eta))
  
  # the weight
  omeF=rep(1,n)
  for(j in 1:n){
    if(dat[j,2]==0 && 1-newS[j]<tau){
      omeF[j]=(tau-1+newS[j])/(newS[j])
    }
  }
  
  dat1=cbind(dat[,1:3],eta,omeF,dat[,colZ],lam)
  # find the objects with hateta=1 from dat1
  tmp1=dat1[dat1[,4]==1,]  # subjects of eta.hat=1
  
  # find the censored objects from tmp1
  rows=sum(tmp1[,2]==0)  # the number of delta=0 for those eta.hat=1 (namely the number of cesored subjects in  subjects of eta.hat=1)
  tmp2=matrix(NA,nrow=rows,ncol=ncol(tmp1))
  tmp2[,1]=Large
  tmp2[,2:4]=tmp1[tmp1[,2]==0,2:4]
  tmp2[,5]=tmp1[tmp1[,2]==0,6+p1]*(1-tmp1[tmp1[,2]==0,5])  # disturbe valus * weight(F.T)
  tmp2[,6:(5+p1)]=tmp1[tmp1[,2]==0,6:(5+p1)]
  
  tmp1[,5]=tmp1[,6+p1]*tmp1[,5]  # disturbe valus * weight(F.T)
  ndat=rbind(tmp1,tmp2)  # combing the censored data and  the original data with eta.hat=1
  
  hatbet=rq(ndat[,1]~ndat[,7:(5+p1)],tau=tau,weights = ndat[,5])$coef  # estimata beta !!!
  return(hatbet)
}

# the beta estimation procedure
estBet<-function(Tau,dat,B_nk,gam,S,K,lam){
  gamW=apply(matrix(rep(gam,n),nrow=n,byrow=T)*dat[,colZ],1,sum)
  pigamW=logitf(gamW)
  tmp=pigamW*S
  hatp=dat[,2]+(1-dat[,2])*tmp/(1-pigamW+tmp)
  hatp=ifelse(hatp>=0,hatp,1e-6)
  
  hbet=matrix(NA,ncol=p1,nrow=K)
  for(i in 1:K){
    hateta=rbinom(n,1,hatp)
    hbet[i,]=imputation(Tau, dat, B_nk, hateta, lam)
  }
  hbet_imp=apply(hbet,2,mean)
  
  hbet_ide=imputation(Tau, dat, B_nk, dat[,3],lam)
  
  return(list(hbet_imp=hbet_imp,hbet_ide=hbet_ide))
}