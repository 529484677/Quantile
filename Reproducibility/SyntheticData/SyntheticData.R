

remove(list = ls())
timestart <- Sys.time()

library(quantreg)
library(maxLik)  # read data for many cancer
library(np)
library(nleqslv)
library(bootstrap)
library(foreach)  # solve MLE
library(doParallel)  
library(readxl)
library(survival)
library(here)
source(here("Shared Functions", "SIR.R"))
closeAllConnections()
set.seed(1)


#==================================================#
####               Sub functions                 ####
#==================================================#
GetSummary = function(){
  n.beta = ncol(Data) - 2  # dim of beta, adding the intercept
  n.gamma =  n.beta
  beta.est = MyRsult$beta.est
  gamma.est =  MyRsult$gamma.est
  beta.StdErr =  MyRsult$beta.StdErr
  gamma.StdErr =  MyRsult$gamma.StdErr
  q.est = MyRsult$q.est
  cens.rate = censor.rate
  cure.rate = NULL
  p.value.beta = rep(0, n.beta)
  for(i in 1:n.beta) {p.value.beta[i] =  2*pnorm(abs(beta.est[i]/beta.StdErr[i]), 0, 1, lower.tail = FALSE) }
  p.value.gamma = rep(0, n.gamma)
  for(i in 1:n.beta) {p.value.gamma[i] =  2*pnorm(abs(gamma.est[i]/gamma.StdErr[i]), 0, 1, lower.tail = FALSE) }

  
  options(digits=4)  # decimal point
  summry.beta <- rbind(beta.est, beta.StdErr, p.value.beta)
  summry.gamma <- rbind(gamma.est, gamma.StdErr, p.value.gamma)
  col.name = paste('Z', 0:(n.beta-1),sep = '')
  colnames(summry.beta) = col.name
  colnames(summry.gamma) = col.name
  
  timeend<-Sys.time()
  runningtime<-timeend-timestart
  Time = runningtime
  cat('-------------------------------------------------------------------------------', '\n',
      'Run Time               :', runningtime, 'minutes', '\n',
      'Sample size            :', n,   '\n',
      'tau                    :', tau,   '\n',
      'Right-censoring rate   :', cens.rate, '\n',
      'estimated K  by chi-square test:', q.est, '\n',
      '------------------------------------------------------------------------------', '\n'
      )
  # print(summry.gamma)
  # print(summry.beta)
  gammabeta = rbind(summry.gamma, summry.beta)
  print(gammabeta)
}
Transform = function(x) {
  ## change a array to a list
  r.num = nrow(x)  
  y = list()
  for(r in 1:r.num){
    y[[r]] = x[r,]
  }
  return(y)
}
SIR = function(data){
  ## effective dimension reduction by the slice inverse regression (SIR) method,
  #  compute the major information x = alpha * Z from the covariates Z
  #
  # output: (alpha.1*Z,....,alpha.q*Z), dim is n*q, the i row is the i person, the j col is the alpha.j*Z
  
  x = as.matrix(data[,4:(2+p1)])  # all covariates Z: Z.1,...,Z.p
  # estimates of jonint e.d.r. directions using the double slice
  ds = double.slice(data$Y, data$delta, x, n.slice1 = 5, n.slice0 = 5)  
  joint.edrs  = edr.n(ds, p1-1)  # the first two joint e.d.r. directions
  # estimates of e.d.r. lifetime directions using formulas (5.1), (5.2), (3.7)-(3.10) of Li, Wang and Chen 1999
  sir = cen.sir(data$Y, data$delta, x, n.slice=10, joint.edrs, h=0.2, c=0.05)  
  
  # chi-suqre to select the estimate of q
  chi.square = sir.test(sir)  # chi-suqre, see Theorem 5.1 of Li 1991
  # if all p-values of lambda_(p-K) > 0.05, then set q = 2
  if(sum(chi.square$p.value<0.05)==0){ q.est = 2 } else {q.est = max(which(chi.square$p.value<0.05)) }
  
  # the e.d.r. lifetime reductions, namely the first q column eigenvectors: alpha.1,...,alpha.q
  evec = sir$evec[,1:q.est]  
  # the primary information x = alpha * Z
  DIR = x%*%evec  
  return(list(DIR = DIR, q.est = q.est))
}
logitf = function(u){
  exp(u)/(1+exp(u))
}
KK = function(x,hn){
  # kernel function
  f = 1/sqrt(2*pi)*exp(-(x/hn)^2/2)  # Gaussian kernel
  return(f)
}
KK2 = function(x,hn){
  # the indicator function for a binary covariate 
  f = hn^( ifelse(x!=0, 1,0) )
  return(f)
}
bandwidth = function(data){
  ## compute bandwidth of x.1,...,x.q  
  ## bandwith is needed to compute the NWwight B.nk(x)
  #
  # data: Y, delta, X.1,...,X.q
  # output: bandiwidth hn, dim is q*1
  
  q = dim(data)[2] - 2  # delete Y and delta
  hn = NULL  # the bandwidth of X.1,...,X.q
  for (i in 1:q) {
    temp = 2 + i  # the index of X.i
    h.0 = npcdistbw(formula=data[data$delta==0,]$Y ~ data[data$delta==0,][,temp],cxkertype="epanechnikov")$xbw  # for delta=0, compute bandwidth of Y and x.i
    h.1 = npcdistbw(formula=data[data$delta==1,]$Y ~ data[data$delta==1,][,temp],cxkertype="epanechnikov")$xbw  # for delta=1, compute bandwidth of Y and x.i  
    hn[i] = max(min(mean(c(h.0,h.1)),cmax*n^{-2/7}),cmin*n^{-2/7})  # mean bandwidth of H0 and H1, and truncated in [n^-2/7,5*n^-2/7],  takes the min if the mean<min, takes the max if the mean>max 
    hn[i] = mean(c(h.0,h.1))
  }
  return(hn)
}
weight = function(xx1=data$Z.Z0, xx2=data$Z.Z1, h1=hn[1], h2=hn[2]){
  ##  wreigt()=NWweight(), but this weight() code from Ingrid
  ## compute the Nadaraya-Watson weight B.nk(Z), the j row is the j person, the k col is the B.nk(Z)
  # since x=(x1,x2), frist, for x1, compute k(u.k) = 3/4*(1-u^2)*I(|u.k|<=1) and u=(x.k-x)/hn
  n = length(xx1)
  xx1 = matrix(xx1,n,n,byrow=TRUE)  # dim is n*k,k=1,...,n : the k column denotes X.k - n persons's X, the j row denotes the j person,j=1,...n
  z1 = (xx1-t(xx1))/h1  # x.k - x, the j row is the j person, the k col is the x.k - x
  z1 = replace(z1,abs(z1)>1,-1)  # to create I(|u|>1)=0
  w1 = 3/4*(1-z1^2)  # k(u.k)=3/4*(1-u.k^2), u.k=(x.k-x)/hn
  # since x(x1,x2), sencond, for x2, compute k(u.k) = 3/4*(1-u.k^2)*I(|u.k|<=1) and u=(x.k-x)/hn
  xx2 = matrix(xx2,n,n,byrow=TRUE)
  z2 = (xx2-t(xx2))/h2
  z2 = replace(z2,abs(z2)>1,-1)
  w2 = 3/4*(1-z2^2)
  w = w1*w2  # the x1's k(u) * the x2's k(u)
  sumw = apply(w,1,sum)  #  sum_i k(u) and  u=(x.i-x)/hn, for i,i=1,...n, dim is n*1
  w = w/matrix(sumw,n,n,byrow=FALSE)  # B.nk(Z)=k(u.k)/sum_i k(u.i), dim is n*i, i=1,...,n, the j row is the j person, the k row is the B.nk(Z)
  return(w)  
}
NWweight = function(Z,hn,lam=rep(1,n)){
  ## # calculate the Nadaraya-Watson weights
  #
  # hn: bandwitdth of Z.0 and Z.1, dim is 2*1, Z.0 is intercept and its bandwith=1
  # lam: the disturb value from bootstrap (to compute standar err), if do not computer SE, set lam = rep(1,n)
  # dim of Z is n*p1
  # out put: n*k,k=1,...,n,  namely n*n
  
  Z = as.data.frame(Z)
  p1 = dim(Z)[2]
  MZ=array(apply(Z,2,function(x) rep(x,n)),dim=c(n,n,p1))  # each fixed p1(Z is two dims, p1=2), dim is n*n in which each column denotes a person
  
  tMZ=aperm(MZ,c(2,1,3))   # each fixed p1(Z is two dims, p1=2), dim is n*n in which each row denotes a person
  dMZ=MZ-tMZ # each fixed p1(Z is two dims, p1=2), dim is n*n, the i row is the i person, the k column detnotes a person's Z minus the k person's Z, namely Z-Z.k 
  
  Kp=array(NA,dim=c(n,n,p1))
  for(i in 1:p1){
    ## Kp[,,i] denotes for fixed Z.i, in the the n*n matrix, the k column denotes a person's Z minus the k person's Z
    # Kp[,,i]=KK(dMZ[,,i],hn[i])  # here, i deonts Z.i, i=1,2,...,p1'dim
    if(sum(dMZ[,,i]==1|dMZ[,,i]==-1|dMZ[,,i]==0)==(n*n) & any(dMZ[,,i]!=0)){
      Kp[,,i]=KK2(dMZ[,,i],hn[i]) # if Z is a binay covariate, use the Indicator function
    }
    else{
      Kp[,,i]=KK(dMZ[,,i],hn[i]) # if Z is a continous covariate, use a kernel function
    }
    
  }
  
  Lam=matrix(lam,nrow=n,ncol=n,byrow=T)  
  prodKp=apply(Kp,c(1,2),prod)  # K(x) = K(x1) * K(X2), since Z is two dims. K(x) is n*n dim.
  lamKp=prodKp*Lam  # each Z.k, times a disturbe value !!!
  B_nk=lamKp/matrix(apply(lamKp,1,sum),nrow=n,ncol=n,byrow=F)  # dim is n*n, the i row is the i person, the k column denbote Z-Z.k, namley a person's Z minus the k person's Z 
  return(B_nk)  
}
P.T = function(data, w){
  ## compute P(T=inifint|x.j) = product_i {1 - b.ni(x)/sum_k B.nk(x)I(Y.k>=t)}^{I(delta.i=1)}, at t=infinit=Y.n, x=x.j, j=1,...,n
  ## namely S.T(t|x) at t>=Y.(n)
  #
  # data:
  # w: NWeight = B.nk(x), dim is n*k, k =1,...,n
  # output: P(T=inifint|x.j), dim is j*1 , j=1,...,n
  
  m = nrow(w)  # m rows
  n = ncol(w)  # n cols
  k = cbind(rep(0,m), w[,1:(n-1)])  # add 0 at first col and delete the last col of B.nk(x)
  cumsum.k = t(apply(k, 1, cumsum))  # sum_i B.ni(x)*I(Y.(i)<=t), the 1 col is t=Y.(0)=0, the 2 col is t=Y.(1), ...., the n col is t=Y.(n-1) 
  cum.w = 1 - cumsum.k  # denominator: H([t,infinit)|x]) = sum_i B.ni(x)*I(Y.(i)>=t), the  1 col is t=Y.(1), the 2 col is t=Y.(2), ...., the n col is t=Y.(n) 
  # numerator: w = B.ni(x)
  w = replace(w, cum.w==0, 0)  # if the denominator is 0, then the numerator is 0
  cum.w = replace(cum.w, cum.w==0, 1)  # if the denominator is 0, then the denominator is 1
  q = 1 - w/cum.w  # 1 - B.ni(x)/ sum_k B.nk(x)*I(Y.(k)>=t), the j row is the j person, the 1 col is t=Y.(1), the i col is t=Y.(i), ...., the n col is t=Y.(n), dim is n*i 
  delta = matrix(data$delta, nrow = m, ncol = n, byrow = TRUE)
  q = replace(q, delta==0, 1)   # if delta=0, then q = 1 - B.ni(x)/ sum_k B.nk(x)*I(Y.(k)>=t) is q=1
  q = t(apply(q, 1, prod))  # P(T=infinit|x.j) = S(Y.(n)|x.j) = product_i {1 - B.ni(x)/ sum_k B.nk(x)*I(Y.(k)>=t)} at x=x.j, dim is n*1, the j row is the j person at S(Y.(n)|x.j)
  
  
  return(as.numeric(q))
}
F.C = function(data, w){
  ## compute F.C([t,inifint|x) = product_i {1 - b.ni(x)/sum_k B.nk(x)I(Y.k>=Y.i)}^{I(Y.i<=t and delta.i=0)}, at t=Y.i x=x.j, i=1,...,n, j = 1,...,n
  #
  # data:
  # w: NWeight = B.nk(x), dim is n*k, k =1,...,n
  # output:  F.C([Y.i,inifint|x.j), dim is n*n, the j row is the j person, the i col is F.C([Y.i,inifint|x.j)
  
  m = nrow(w)  # m rows
  n = ncol(w)  # n cols
  k = cbind(rep(0,m), w[,1:(n-1)])  # add 0 at first col and delete the last col of B.nk(x)
  cumsum.k = t(apply(k, 1, cumsum))  # sum_i B.ni(x)*I(Y.(i)<=t), the 1 col is t=Y.(0)=0, the 2 col is t=Y.(1), ...., the n col is t=Y.(n-1) 
  cum.w = 1 - cumsum.k  # denominator: H([t,infinit)|x]) = sum_i B.ni(x)*I(Y.(i)>=t), the  1 col is t=Y.(1), the 2 col is t=Y.(2), ...., the n col is t=Y.(n) 
  # numerator: w = B.ni(x)
  w = replace(w, cum.w==0, 0)  # if the denominator is 0, then the numerator is 0
  cum.w  = replace(cum.w, cum.w==0, 1)  # if the denominator is 0, then the denominator is 1
  q = 1 - w/cum.w   # 1 - B.ni(x)/ sum_k B.nk(x)*I(Y.(k)>=t), the j row is the j person, the 1 col is t=Y.(1), the i col is t=Y.(i), ...., the n col is t=Y.(n), dim is n*i
  delta = matrix(data$delta, nrow = m, ncol = n, byrow = TRUE)
  q = replace(q, delta==1, 1)  # if delta=1, then q = 1 - B.ni(x)/ sum_k B.nk(x)*I(Y.(k)>=t) is q=1
  q = t(apply(q, 1, cumprod))  # F.c([t,infinit)|x) = product_i {1 - B.ni(x)/ sum_k B.nk(x)*I(Y.(k)>=t)}^{I(Y.i<=t and delta.i=0)}, dim is n*i, the j row is the j person, the i col is F.c([t,infinit)|x) at t=Y.(i)   
  
  
  return(q)
}
F.T0 = function(data, w, PP.T, FF.C){
  ## compute F.T0((t,infinit)|x) = S.T0(t|x) = product_i {1 - H1(ds|x)/(H([Y.i,infinit)|x)-P(T=infinit|x)*F.C([Yi,infinit)|x}^I(Y.i<=t,delta=1) 
  ## and compute f.T0(t|x) = F.T0(dt|x) = S.T0(Y.(i-1)|x.i) - S.T0(Y.i|x.i), at dt=Y.i and x=x.i
  #
  # w: NWeight = B.nk(x), dim is n*k, k =1,...,n
  # PP.T: P(T=infinit|x) = P(T=Y.n|x.j), j=1,...,n, dim is n*1
  # F.C: F.C([t,infinit)|x) = F.C([Y.i,inifinit)|x.j), i=1,...,n, j=1,...,n, dim is j*i
  #
  # output: 
  # F.T0((t,infinit)|x) = S.T0(Y.i|x.i), i=1,...,n , dim is i*1
  # f.T0(t|x) = F.T0(dt|x) at dt=Y.i, x=x.i, d=1,...,n, dim is i*1
  #
  # Note: we can compute F.T0((t,infinit)|x) = S.T0(Y.i|x.j), the j row is the j person, the i col is F.T0((Y.i,inifint|x.j), dim is j*i
  # ..... but we only output S.T0(Y.i|x.i)
  
  # S.T0(Y.i|x.j)  dim is j*i, j=1,...,n, i=1,...,n
  m = nrow(w)
  n = ncol(w)
  k = cbind(rep(0,m), w[,1:(n-1)])  # add 0 at first col and delete the last col of B.nk(x)
  cumsum.k = t(apply(k, 1, cumsum))  # sum_i B.ni(x)*I(Y.(i)<=t), the 1 col is t=Y.(0)=0, the 2 col is t=Y.(1), ...., the n col is t=Y.(n-1) 
  cum.w = (1 - cumsum.k) - PP.T*FF.C  # H([t,infinit)|x)-P(T=infinit|x)*F.C([t,infinit)|x), the j roe is the j person, the k col is this value H-P()*F.c at t=Y.(k)   
  cum.w = cum.w*(cum.w>w+0.00001) + (w+0.0001)*(cum.w<=w+0.00001)  # ??? if the dinominator<numerator, then dinominator<numerato, then 1 - dinominator/nummerator = 0, then S.T0(t|x)=0
  q = 1 - w/cum.w  # q = 1 - H1(dt|x)/(H([t,infinit)|x)-P(T=infinit|x)*F.C([t,infinit)|x)), the j row is the j person, the i col is this value at t=Y.i 
  delta = matrix(data$delta, nrow = m, ncol = n, byrow = TRUE)
  q = replace(q, delta==0, 1)  # if delta=0, then q=1
  q = t(apply(q, 1, cumprod))  # F.T0((t,infinit)|x) = S.T0(Y.i|x.j) = product_i {1 - H1(dt|x)/(H([t,infinit)|x)-P(T=infinit|x)*F.C([t,infinit)|x))}, the j row is the j person, the i col is  F.T0((t,infinit)|x) at t=Y.(i)  
  
  # S.T0(Y.i|x.i)  dim is i*1, i=1,...,n
  S.T0 = diag(q) # F.T0((t,infinit)|x) = S.T0(Y.i|x.i)
  
  # f.T0(Y.i|x.i) dim is i*1, i=1,...,n
  qq = cbind(rep(1,n),q)  ## F.T0((t,infinit)|x), and add the value S(0|x)=1, each row denotes each person, each column denotes S(Y.(i)|x)
  qqq = c(t(qq))  # all n persons to be a vector
  r = apply(cbind(rep(n,n),rank(data[,1])),1,min)  # 1,2,...n
  s = seq(0,n-1,1)  
  S.Yi1 = qqq[(n+1)*s+r]  # S.T0(Y.(i-1)|x.(i))
  S.Yi = qqq[(n+1)*s+r+1]  # S.T0(Y.(i)|x.(i))
  f.T0 = S.Yi1 - S.Yi  # f.T0(Y.i|x.i) = S.T0(Y.(i-1)|x.i) - S.T0(Y.i|x.i), i=1,...,n, dim is i*1
  
  
  return(list(S.T0=S.T0, f.T0=f.T0))
}
Get.gamma = function(data, FF.T0, ff.T0, lam=rep(1,n)){
  ## compute the MLE of gamma
  #
  # FF.T0: F.T0((t,infinit)|x) = S.T0(Y.i|x.i), i=1,...,n, dim is i*1, 
  # ff.T0: f.T0(t|x) = F.T0(dt|x) at dt=Y.i, x=x.i, d=1,...,n, dim is i*1
  
  liklhd = function(param){
    gamma = as.matrix(param)
    W = as.matrix(data[,3:(2+p2)])  # the covariates
    phi = as.numeric( exp(W%*%gamma) / (1 + exp(W%*%gamma)) )
    f = data$delta * log(phi) + (1-data$delta) * log(1-phi + phi*FF.T0)
    f = f * lam  # times the perturbed value of bootstrap method
    f = sum(f)
    return(f)
  }
  initial = glm(data$delta ~ data$Z.Z1 + data$Z.Z2 +data$Z.Z3 +data$Z.Z4 + data$Z.Z5, family = quasibinomial)$coefficients   # initail value of beta computed by losgistic regression   
  result = maxLik(logLik = liklhd, start = initial, method = 'BFGS')
  gamma.est = result$estimate
  
  return(gamma.est)
}
Get.eta = function(data, gamma, FF.T0){
  ## compute eta
  #
  # gamma: the estimator of gamma, dim is p2*1
  # FF.T0: F.T0((t,infinit)|x) = S.T0(Y.i|x.i), i=1,...,0, dim is i*1
  # output: the estimator of eta, dim is n*1
  n = nrow(data)
  Tau = max(data[data$delta==1,1])  # the maximum of failure times
  W = as.matrix(data[,3:(2+p2)])  # the covariates
  gamma = as.matrix(gamma)
  phi = as.numeric( exp(W%*%gamma) / (1 + exp(W%*%gamma)) )  # dim is n*1
  
  eta = rep(1,n)
  for (i in 1:n) {
    if(data$delta[i]==0 && data$Y[i]<=Tau){
      eta[i] = phi[i]*FF.T0[i] / (1-phi[i] + phi[i]*FF.T0[i])
    }
    if(data$Y[i]>Tau){
      eta[i] = 0
    }
  }
  
  return(eta)
}
Get.beta = function(data, S.T0, eta, lambda=rep(1,n)){
  ## calculeta the beta by Qn(beta,eta,F.T0)
  #
  # S.T0: S.T0(Y.i|z.i), i=1,...,n, dim is n*1
  # eta: dim is n*1
  # lambda, the bootstrap diturbed value, dim is n*1
  
  F.T0 = 1 - S.T0  # F(Y.i|z.i) = 1 - S.T0(Y.i|z.i), where S.T0(Y.i|z.i)=F.T0((Y.i,infinit)|z.i)
  
  n = nrow(data)
  # weight w.i(F.T0)
  wght = rep(1,n)
  for (j in 1:n) {
    if(data$delta[j]==0 && F.T0[j]<tau) { wght[j] = (tau-F.T0[j])/(1-F.T0[j]) }
  }
  data$wght = wght  # add wght to the first n data 
  eta1 = eta  # the eta value for the first n data
  lambda1 = lambda
  
  
  # find censored data
  data.censor = data[data$delta==0,]
  data.censor$Y = Large
  data.censor$wght = 1 - wght[which(data$delta==0)]
  eta2 = eta[which(data$delta==0)]  # the eta values for censored data
  lambda2 = lambda[which(data$delta==0)]  # the distuerbed values for censored data
  
  
  data = rbind(data, data.censor)
  eta = c(eta1, eta2)
  lambda = c(lambda1, lambda2)
  data$wght = data$wght * eta * lambda
  beta.est = rq(data$Y~data[,4]+data[,5]+data[,6]+data[,7]+data[,8], tau = tau, weights = data$wght)$coef
  
  return(beta.est)
}
Transform2 = function(x) {
  y = vector('list', repetition)
  for (i in 1:repetition) {
    y[[i]] = x[,i]
  }
  return(y)
}
unparallel = function(){
  Transform2 = function(x) {
    y = vector('list', repetition)
    for (i in 1:repetition) {
      y[[i]] = x[,i]
    }
    return(y)
  }
  MyRsult <<- sapply(1:repetition, Repeat)
  MyRsult <<-Transform2(MyRsult)
  MySummary = GetSummary()
}
Data.Form = function(dat){
  dat$Time = log(dat$Time)
  n = nrow(dat)
  Y = dat[,1]
  delta = dat[,2]
  Z0 = 1
  covar = dat[,-(1:2)]
  Z = cbind(Z0,covar)
  colnames(Z) = c('Z0', 'Z1','Z2','Z3','Z4','Z5')
  W = Z
  
  data = data.frame(Y=Y, delta=delta, Z=Z)
  data = data[order(data[,1]),]  # order by Y
  censor.rate = sum(delta==0)/n
  
  return(list(data=data, censor.rate=censor.rate))
}
Datasummry = function(){
  RData = as.data.frame(read_excel('Breast3.xls'))  # county 205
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
  
  
  
  
  cat("censor.rate", censor.rate, '\n'
      , "n.failure", n.failure, '\n'
      , "n.censor", n.censor, '\n'
      ,'age.mean.failure: ', age.mean.failure, '\n'
      , 'size.mean.failure: ', size.mean.failure, '\n'
      , "age.mean.censor", age.mean.censor, '\n'
      , "size.mean.censor", size.mean.censor, '\n'
      , "age.SD.failure", age.SD.failure, '\n'
      , "size.SD.failure", size.SD.failure, '\n'
      , "age.SD.censor", age.SD.censor, '\n'
      , "size.SD.censor", size.SD.censor, '\n'
      , "surgery.yes.failure", surgery.yes.failure, '\n'
      , "surgery.yes.failure.prop", surgery.yes.failure.prop, '\n'
      , "surgery.no.failure", surgery.no.failure, '\n'
      , "surgery.no.failure.prop", surgery.no.failure.prop, '\n'
      , "surgery.yes.censor", surgery.yes.censor, "\n"
      , "surgery.yes.censor.prop", surgery.yes.censor.prop, '\n'
      , "surgery.no.censor", surgery.no.censor, '\n'
      , "surgery.no.censor.prop", surgery.no.censor.prop, '\n'
      , "ER.postv.failure", ER.postv.failure, '\n'
      , "ER.postv.failure.prop", ER.postv.failure.prop, '\n'
      , "ER.negtv.failure", ER.negtv.failure, '\n'
      , "ER.nebtb.failure.prop", ER.nebtb.failure.prop, '\n'
      , "ER.postv.censor", ER.postv.censor, '\n'
      , "ER.postv.censor.prop", ER.postv.censor.prop, '\n'
      , "ER.negtv.censor", ER.negtv.censor, '\n'
      , 'ER.nebtb.censor.prop', ER.nebtb.censor.prop, '\n'
      , 'PR.postv.failure', PR.postv.failure, '\n'
      , 'PR.postv.failure.prop', PR.postv.failure.prop, '\n'
      , 'PR.negtv.failure', PR.negtv.failure, '\n'
      , 'PR.nebtb.failure.prop', PR.nebtb.failure.prop, '\n'
      , 'PR.postv.censor', PR.postv.censor, '\n'
      , 'PR.postv.censor.prop', PR.postv.censor.prop, '\n'
      , 'PR.negtv.censor', PR.negtv.censor, '\n'
      , 'PR.nebtb.censor.prop', PR.nebtb.censor.prop, '\n')
  
}

#==================================================#
####             Import data and plot KM        ####
#==================================================#


## Kaplan-Meier estimate
set.seed(2)
load("RData.RData")  # load data
# get synthetic_data by adding noise for private protection
original_data = RData
noise_level = 1 #
synthetic_data =original_data
numeric_cols = c(1,3,4)
synthetic_data[numeric_cols] <- original_data[numeric_cols] + (noise_level * rnorm(nrow(original_data)))
save(synthetic_data, file = "SyntheticData.RData")



load("SyntheticData.RData")
RData = synthetic_data

KM.fit = survfit(Surv(RData$Time, RData$Delta)  ~  1, conf.type="log")  # ???????溯????KM estimate
plot(KM.fit 
     , xlab='Survival time (in months)', ylab = 'Survival probability'
     , ylim=c(0.6,1)
     , conf.int = T)


#==================================================#
####             Parameter settings             ####
#==================================================#


Data = Data.Form(RData)$data
censor.rate = Data.Form(RData)$censor.rate
  

n = nrow(Data)  # sample size
B = 200  # bootstrap times
repetition = 1  # repetition times


cmin = 1  # the coeff of bandwidth
cmax = 5  # the coeff of bandwidth
Large = 1e4
p1 = ncol(Data) - 2  # dim of beta, adding the intercept
p2 = ncol(Data) - 2  # dim of gamma, adding the intercept


#==================================================#
####               main programs                  ####
#==================================================#



G.set = matrix(data = rexp(B*n, 1), nrow = B, ncol = n)  # perturbed value
data = Data
SIR.rslt = SIR(data)  #  effective dimension redution by SIR method
X = SIR.rslt$DIR  # X = (alpha.1*Z....,alpha.1*Z), effective dimension redution by SIR method
q.est = SIR.rslt$q.est  # the estimated q, using chi-square test
data.edr = data.frame(Y = data$Y, delta = data$delta, X = X)  # data after effective dimension redution
hn = bandwidth(data.edr)  # bandwidth of X.1,...,X.q
Repeat = function(){
  
  ## Get beta.est, gamma.est, beta.SE, gamma.SE
  set.seed(1)
  wght = NWweight(data.edr[,3:(2+q.est)], hn)  # the NWwight=B.nk(x), dim is j*k, j=1,...n (persons), k=1,...,n 
  P.T_inf = P.T(data.edr, wght)  # P(T=infinit|x.j), j=1,...,n
  F.C_YiZj = F.C(data.edr, wght)  # F.C([t,inifint|x) at t=Y.i x=x.j
  S.T0 = F.T0(data.edr, wght, P.T_inf, F.C_YiZj)$S.T0  # F.T0([t,infinit)|x)=S.T0(t|x) at t=Y.i, x=x.i, i=1,...,n
  f.T0 = F.T0(data.edr, wght, P.T_inf, F.C_YiZj)$f.T0  # f.T0(t|x) = F.T0(dt|x) = S.T0(Y.(i-1)|x.i) - S.T0(Y.i|x.i), at dt=Y.i and x=x.i
  gamma.est = Get.gamma(data, S.T0, f.T0)
  eta.est = Get.eta(data, gamma.est, S.T0)
  beta.est = Get.beta(data, S.T0, eta.est)
  
  data.original = data
  hn.original = hn
  SE.bootstrap = function(b){
    index = sample(1:n, n, replace = TRUE)
    data = data.original[index,]
    data = data[!duplicated(data), ]  # Duplicating observations in a bootstrap sample can lead to singularity
    data = data[order(data[,1]),]  # order by Y

  
    SIR.rslt = SIR(data)  #  effective dimension reduction by SIR method
    X = SIR.rslt$DIR  # X = (alpha.1*Z....,alpha.1*Z), effective dimension reduction by SIR method
    q.est = SIR.rslt$q.est  # the estimated q, using chi-square test
    data.edr = data.frame(Y = data$Y, delta = data$delta, X = X)  # bootstrap data after effective dimension redution
    if(q.est==length(hn.original)){hn = hn.original}
    if(q.est>length(hn.original)){hn=rep(hn.original[1],q.est)}
    if(q.est<length(hn.original)){hn=hn.original[1:q.est] }
    
    wght = NWweight(data.edr[,3:(2+q.est)], hn) # the wght computed by the bootstrap sample
    P.T_inf = P.T(data.edr, wght)  # P(T=infinit|z.j), j=1,...,n
    F.C_YiZj = F.C(data.edr, wght)  # F.C([t,inifint|z) at t=Y.i z=z.j
    S.T0 = F.T0(data.edr, wght, P.T_inf, F.C_YiZj)$S.T0  # F.T0([t,infinit)|z)=S.T0(t|Z) at t=Y.i, z=z.i, i=1,...,n
    f.T0 = F.T0(data.edr, wght, P.T_inf, F.C_YiZj)$f.T0  # f.T0(t|z) = F.T0(dt|z) = S.T0(Y.(i-1)|z.i) - S.T0(Y.i|z.i), at dt=Y.i and z=z.i
    gamma.est = Get.gamma(data, S.T0, f.T0)  
    eta.est = Get.eta(data, gamma.est, S.T0)  
    beta.est = Get.beta(data = data, S.T0 = S.T0, eta = eta.est)  
    gammabeta.est = c(gamma.est, beta.est)
    return(gammabeta.est)
  }

  bootstrap.est = NULL
  b = 0
  bb = 0
  while (bb<B){
    gammabeta.est = NULL
    est.max = NULL
    fit = NULL
    b = b + 1
    fit = try( {gammabeta.est = SE.bootstrap(b); est.max =  max(gammabeta.est)}, silent=TRUE
    )  # error: Duplicating observations (for a single x value, multiple responses) increases chances of singularity.
    if (inherits(fit, "try-error") || is.null(gammabeta.est) || abs(est.max) > 100) {
      next  # if error, next, we will use a new bootstrap data
    }
    bootstrap.est = rbind(gammabeta.est, bootstrap.est)
    bb = nrow(bootstrap.est)
  }
  
  
  gamma.StdErr = apply(bootstrap.est[,1:p1], 2, sd)
  beta.StdErr = apply(bootstrap.est[,(p1+1):(p1+p2)], 2, sd)
  return(list(beta.est=beta.est, gamma.est=gamma.est,
              gamma.StdErr = gamma.StdErr, beta.StdErr = beta.StdErr,
              q.est = q.est)
         )
}


tau = 0.25  # quantile level
MyRsult = Repeat()
MySummary.tau_0.25 = GetSummary()


tau = 0.5  # quantile level
MyRsult = Repeat()
MySummary.tau_0.5 = GetSummary()


tau = 0.75  # quantile level
MyRsult = Repeat()
MySummary.tau_0.75 = GetSummary()
#======================  end =========================


sink("SyntheticDataResult.txt",append=FALSE,split = FALSE) 
print('-------------------------tau = 0.25-----------------------------')
print(MySummary.tau_0.25)
cat('\n','\n')
print('-------------------------tau = 0.5------------------------------')
print(MySummary.tau_0.5)
cat('\n','\n')
print('-------------------------tau = 0.75-----------------------------')
print(MySummary.tau_0.75)
sink() 

myfit = rbind(MySummary.tau_0.25, MySummary.tau_0.5, MySummary.tau_0.75)
rownames(myfit) = c(c('tau_0.25-gamma.est','tau_0.25-gamma.se','tau_0.25-p-Value', 'tau_0.25-beta.est', 'tau_0.25-beta.se', 'tau_0.25-p-Value'),
                        c('tau_0.5-gamma.est','tau_0.5-gamma.se','tau_0.5-p-Value', 'tau_0.5-beta.est', 'tau_0.5-beta.se', 'tau_0.5-p-Value'),
                        c('tau_0.75-gamma.est','tau_0.75-gamma.se','tau_0.75-p-Value', 'tau_0.75-beta.est', 'tau_0.75-beta.se', 'tau_0.75-p-Value'))
colnames(myfit) = paste('Z', 0:(p1-1), sep = '')
write.csv(myfit,'SyntheticDataResult.csv')

{
  cat('----------------------------tau = 0.25-------------------------------','\n')
  print(MySummary.tau_0.25)
  cat('----------------------------tau = 0.5--------------------------------','\n')
  print(MySummary.tau_0.5)
  cat('----------------------------tau = 0.75-------------------------------','\n')
  print(MySummary.tau_0.75)
}


