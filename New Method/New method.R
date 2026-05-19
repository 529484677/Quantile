

remove(list = ls())
timestart = Sys.time()
library(quantreg)
library(maxLik)
library(np)
library(nleqslv)
library(bootstrap)
library(foreach)
library(doParallel)
library(here)
closeAllConnections()
Method = 'New Method'

#==================================================#
####             Parameter settings             ####
#==================================================#
set.seed(1)
repetition = 500  # repetition times
n = 400  # sample size
B = 200  # bootstrap times
tau = 0.25  # quantile level
u1 = -1  # adjust the cure rate and censoring rate
u2 = 1  # adjust the cure rate  and censoring rate
c0 = -3  # adjust the censoring rate
L = 10 # adjust the censoring rate
cmin = 1  # the min value in bandwidth
cmax = 5  # the max value in bandwidth
beta0 = c(1,1,1,1,1)  # true value of beta
gamma0 = c(-0.2,1,1,1,1)  # true value of gamma
p1 = length(beta0)  # dim of beta
p2 = length(gamma0)  # dim of gamma
Large = 1e4  # Large value

#==================================================#
####               Sub functions                 ####
#==================================================#
GetSummary = function(){
  beta.True <- as.numeric(beta0)  # the true value of beta
  gamma.True <- as.numeric(gamma0)   # the true value of beta
  n.gamma = length(gamma.True)  # dimension of beta
  n.beta = length(beta.True)  # # dimension of gamma
  beta.est = matrix(0, nrow = repetition, ncol = p1)  # the estimator of beta
  gamma.est = matrix(0, nrow = repetition, ncol = p2)  # the estimator of beta
  beta.StdErr = matrix(0, nrow = repetition, ncol = p1)  # SE of beta estimator  
  gamma.StdErr = matrix(0, nrow = repetition, ncol = p2)  # SE of gamma estimator
  cens.rate = NULL  # censoring rate
  cure.rate = NULL  # cure rate
  for(i in 1:repetition){
    beta.est[i,] = MyRsult[[i]]$beta.est  # beta estimate at each repetition
    gamma.est[i,] = MyRsult[[i]]$gamma.est  # gamma estimate at each repetition
    beta.StdErr[i,] = MyRsult[[i]]$beta.StdErr   # SE of beta estimator at each repetition
    gamma.StdErr[i,] = MyRsult[[i]]$gamma.StdErr  # SE of gamma estimator at each repetition
    cens.rate[i] = MyRsult[[i]]$cens.rate  # censoring rate at each repetition
    cure.rate[i] = MyRsult[[i]]$cure.rate  # cure rate at each repetition
  }
  beta.est.avrge = apply(beta.est, 2, mean)  # the average value of beta estimates under B repetitions
  gamma.est.avrge <<- apply(gamma.est, 2, mean)  # the average value of gamma estimates under B repetitions
  beta.StdErr.avrge = apply(beta.StdErr, 2, mean)  # the average value of SE under B repetitions for beta
  gamma.StdErr.avrge = apply(gamma.StdErr, 2, mean)  # the average value of SE under B repetitions for gamma
  beta.SD = apply(beta.est, 2, sd)  # the standard deviation of beta estimates under B repetitions 
  gamma.SD = apply(gamma.est, 2, sd)  # the standard deviation of beta estimates under B repetitions 
  cens.Rate <<- round(mean(cens.rate), digits = 3)
  cure.Rate <<- round(mean(cure.rate), digits = 3)
  beta.MSE = apply((beta.est - matrix(rep(beta.True, repetition), repetition, n.beta, byrow = T))^2, 2, mean)  # MSE for beta estimators
  gamma.MSE = apply((gamma.est - matrix(rep(gamma.True, repetition), repetition, n.gamma, byrow = T))^2, 2, mean)  # MSE for gamma estimators
  # CP based  using the normal approximation
  Mbeta.True = matrix(beta.True, nrow = repetition, n = length(beta.True),byrow = TRUE)
  Mgamma.True = matrix(gamma.True, nrow = repetition, n = length(gamma.True),byrow = TRUE)
  beta.CP1 = apply(((beta.est-qnorm(0.975,0,1)*beta.StdErr)<= Mbeta.True) & (Mbeta.True<=(beta.est+qnorm(0.975,0,1)*beta.StdErr)), 2, mean)
  gamma.CP1 = apply(((gamma.est-qnorm(0.975,0,1)*gamma.StdErr)<= Mgamma.True) & (Mgamma.True<=(gamma.est+qnorm(0.975,0,1)*gamma.StdErr)), 2, mean)
  options(digits=3)  # decimal point
  summry.beta <- rbind( beta.est.avrge - beta.True
                       , beta.SD, beta.StdErr.avrge
                       , beta.CP1
                       , beta.MSE
  )
  summry.gamma <- rbind(gamma.est.avrge - gamma.True
                        , gamma.SD, gamma.StdErr.avrge
                        , gamma.CP1
                        , gamma.MSE
  )
  summary.BetaGamma = cbind(summry.gamma, summry.beta)
  col.name = c(
    paste('gamma', 0:(n.gamma-1),sep = ''),
    paste('beta', 0:(n.beta-1),sep = '')
  )
  row.name <- c("Bias", "SD", "SE", "CP",'MSE')
  dimnames(summary.BetaGamma) <- list(row.name, col.name)
  
  timeend<-Sys.time()
  runningtime<-timeend-timestart
  Time = runningtime
  cat('---------------------------------------------------------', '\n',
       Method, '\n',
      'Run Time               :', runningtime, 'secs or minus', '\n',
      'Sample size            :', n,   '\n',
      'tau                    :', tau,  '\n',
      'Right-censoring rate   :', cens.Rate, '\n',
      'Cure rate              :', cure.Rate, '\n',
      '---------------------------------------------------------', '\n'
  )
  a = print(t(summary.BetaGamma))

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
Get.Data = function(){
  Get.random = function(){
    Z0 = 1  # intercept
    Z1 = runif(n,-1,1); Z2 = runif(n,-1,1); Z3 = runif(n,-1,1); Z4 = runif(n,-1,1);
    Z = cbind(Z0,Z1,Z2,Z3,Z4)
    W = Z
    # get eta
    gamW = apply(matrix(rep(gamma0,n), nrow = n, byrow = TRUE)*W, 1, sum)  # gamma * W
    peta = logitf(gamW)  # probability of eta = 1
    eta = as.numeric(runif(n)<=peta)  # random number of eta
    # get T0, T
    error = rnorm(n, 0, 1)
    error.tau = error - qnorm(tau, 0, 1)  # stantard normal error with the tau quantile being 0
    T0 = apply(matrix(rep(beta0,n), nrow = n, byrow = TRUE)*Z, 1, sum) + 0.5*( 1 + Z[,2] ) *error.tau  # transformed failure time of failure subjects
    TT = eta*T0 + (1-eta)*Large  # T, transformed failure time of the entire population
    TT = eta*T0 + (1-eta)*Large  # T, transformed failure time of the entire population
    # get C
    C.tilde = runif(n, 0, L)*(Z[,2]<0.5) + (runif(n,0,L)+1)*(Z[,2]>=0.5)
    C = pmin(C.tilde, L)
    # get Y, delta
    Y = pmin(TT,C)
    delta = as.numeric(TT<=C)
    # summarize all simulation data
    data = data.frame(Y=Y, delta=delta, Z=Z)
    data = data[order(data[,1]),]  # order by Y
    censor.rate = sum(delta==0)/n
    cure.rate = sum(eta==0)/n  # eta=1 means uncured
    return(list(data=data, censor.rate=censor.rate, cure.rate=cure.rate))
  }
  data = vector('list', repetition)
  censor.rate = NULL
  cure.rate = NULL
  for (i in 1:repetition) {
    temp = Get.random()
    data[[i]] = temp$data
    censor.rate[i] = temp$censor.rate
    cure.rate[i] = temp$cure.rate
  }
  return(list(data=data, censor.rate=censor.rate, cure.rate=cure.rate))
}
KK = function(x,hn){
  # kernel function
  f = 1/(sqrt(2*pi)) * exp(-(x/hn)^2 / 2)  # Gaussian kernel
  return(f)
}
KK2 = function(x,hn){
  # the indicator function for a discrete covariate 
  f = hn^( ifelse(x!=0, 1,0) )
  return(f)
}
bandwidth = function(data){
  ## compute bandwidth of x.1,...,x.q  
  ## bandwidth is needed to compute the NWwight B.nk(x)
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
  }
  return(hn)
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
  initial = glm(data$delta ~ data$Z.Z1 + data$Z.Z2 +data$Z.Z3 +data$Z.Z4 
                , family = quasibinomial)$coefficients   # initail value of beta computed by losgistic regression   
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
  beta.est = rq(data$Y~data$Z.Z1+data$Z.Z2+data$Z.Z3+data$Z.Z4
                , tau = tau, weights = data$wght)$coef
  return(beta.est)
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
#==================================================#
####               SIR functions                 ####
#==================================================#
"cen.sir" <-
  function(y, delta, x, n.slice, joint.edrs, h, c=0.05){
    "cov1" <-
      function(x, use="pair"){
        n = nrow(x);
        c = cov(x, use=use)*(n-1)/n;
        c
      }
    
    "kernel.est" <-
      function(Bx,h){
        n = nrow(Bx);
        r = ncol(Bx);
        b = rep(h, r);
        
        kernel.x = matrix(rep(0,n*n), nrow=n);
        for (i in 1:n){
          Bx.temp = t(matrix(rep(Bx[i,],n), nrow=r, ncol=n));
          d2 = ((Bx - Bx.temp)/b)^2;
          ds = apply(d2, 1, sum);
          fh = exp(-0.5*(ds));
          kernel.x[i,] = fh;
        }
        kernel.x
      }
    
    "cond.sur.est" <-
      function(kernel.mtr, y, c){
        n = length(y);
        s.hat = rep(0, n)
        for (i in 1:n){
          yi = (1:n)[y>y[i]];
          fh = kernel.mtr[i,];
          if(length(yi)>0){
            s.hat[i] = sum(fh[yi], na.rm=TRUE)/sum(fh, na.rm=TRUE);
            s.hat[i] = max(s.hat[i], c, na.rm=TRUE);
          }else{
            s.hat[i] = c;
          }
        }
        s.hat
      }
    
    "weight.est" <-
      function(t1, t2, index.x, y, delta, kernel.mtr, s.hat){
        if (t1 >= t2){
          cat(paste(t1, "\t", t2, "\n"));
          stop("t1 >= t2!");
        }
        
        # equation (5.2)
        fhatx0 = mean(kernel.mtr[index.x,], na.rm=TRUE)
        lambdahat.ttx.temp = kernel.mtr[index.x,] * (t1<y)*(y<t2) *  delta 
        lambdahat.ttx = mean((lambdahat.ttx.temp / s.hat), na.rm=TRUE) / fhatx0
        
        # equation (5.1)
        weight.ttx = exp(-lambdahat.ttx)
        weight.ttx
      }
    
    "slice.time" <-
      function(t, h){
        lt=length(t);
        n1=ceiling(lt/h);  
        n2=floor(lt/h);  
        if(n1==n2){
          n = lt/h;
          index = rep(n, h);
        }else if(n1 > n2){
          h1 = lt%%h;
          h2 = h - h1;
          index = rep(c(n1, n2), c(h1, h2));
        }
        t.slice=numeric(h+1);  # (h+1) time points
        t.slice[1]=min(t) - 0.000001;
        end = 0;
        for(i in 1:h){
          bgn = end + 1;
          end = end + index[i];
          t.slice[i+1] = t[end];
        }
        t.slice 
      }
    
    # order the data by survival time first
    ordr = order(y, -delta);
    y = y[ordr];
    x = x[ordr,];
    delta = delta[ordr];
    
    # first, estimate the kernel matrix and conditional survial function
    Bx = x %*% joint.edrs;
    kernel.mtr = kernel.est(Bx, h);
    s.hat = cond.sur.est(kernel.mtr, y, c);
    
    # sencondly, calculate the slice mean m_h
    t.slice = slice.time(y, n.slice);
    m = matrix(0, nrow=n.slice, ncol=ncol(x));
    p.hat = rep(1,(n.slice+1));
    p = rep(1,n.slice);
    e.hat.x = matrix(0, nrow=(n.slice+1), ncol=ncol(x));
    x.bar = apply(x, 2, mean, na.rm=TRUE);
    e.hat.x[1,] = x.bar;
    nobs = length(y);
    
    for(j in 1:(n.slice-1)){
      weight.vect = rep(1,nobs);
      idx = (1:nobs);
      idx.case1 = idx[y<t.slice[(j+1)] & delta==0 & s.hat>c];
      idx.case2 = idx[y>=t.slice[(j+1)]];
      
      for(i in idx.case1){
        weight.vect[i] = weight.est(y[i], t.slice[(j+1)], i, y, delta, 
                                    kernel.mtr, s.hat);
      }
      
      p.hat[(j+1)] = sum(weight.vect[idx.case1], na.rm=TRUE)/nobs;
      p.hat[(j+1)] = p.hat[(j+1)]+sum(weight.vect[idx.case2],na.rm=TRUE)/nobs;
      
      if(length(idx.case1)>1){
        x.case1 = x[idx.case1,]*weight.vect[idx.case1]
        ave.case1 = apply(x.case1, 2, sum, na.rm=TRUE)/nobs;
      }else if(length(idx.case1)==1){
        ave.case1 = x[idx.case1,]*weight.vect[idx.case1]/nobs;
      }else if(length(idx.case1)==0){
        ave.case1 = 0;
      }
      
      if(length(idx.case2)>1){
        ave.case2 = apply(x[idx.case2,], 2, sum, na.rm=TRUE)/nobs;
      }else if(length(idx.case2)==1){
        ave.case2 = x[idx.case2,]/nobs;
      }else if(length(idx.case2)==0){
        ave.case2 = 0;
      }
      
      e.hat.x[(j+1),] = ave.case1 + ave.case2;
      
      m[j,] = (e.hat.x[j,]-e.hat.x[(j+1),])/(p.hat[j]-p.hat[(j+1)]) - x.bar;
      p[j]  = p.hat[j] - p.hat[(j+1)];
    }
    
    m[n.slice,] = e.hat.x[n.slice,]/p.hat[n.slice] - x.bar;
    p[n.slice]  = p.hat[n.slice];
    
    # at last, compute the SIR direction
    mp = m*sqrt(p);
    sigma.eta = t(mp) %*% mp;
    sigma.x   = cov1(x, use="pair");
    eign = eigen.decomp(sigma.eta, sigma.x);
    
    ordr  = order(eign$values, decreasing=TRUE);
    e.val = eign$values[ordr];
    e.vec = eign$vectors[,ordr];
    
    if(is.null(colnames(x))){
      x.names = paste("X", 1:ncol(x), sep="");
    }else{
      x.names = colnames(x);
    }
    dimnames(e.vec) = list(x.names, paste("Dir", 1:ncol(e.vec), sep=""));
    
    csir = list(y=y, x=x, delta=delta, eval=e.val, evec=e.vec, nslice=n.slice);
    csir$c = c;
    csir$h = h;
    class(csir) = "csir";
    csir
  }
"double.slice" <-
  function(y, delta, x, n.slice1, n.slice0){
    "cov1" <-
      function(x, use="pair"){
        n = nrow(x);
        c = cov(x, use=use)*(n-1)/n;
        c
      }
    "slice.idx" <-
      function(y, h, m){
        ly = length(y);
        if(m < max(y) ) {stop("y is not a valid index vector");}
        n1 = ceiling(ly/h);
        n2 = floor(ly/h);
        split = numeric(m);
        if(n1==n2){
          n = ly/h;
          index = rep(n, h);
        }else if(n1 > n2){
          h1 = ly%%h;
          h2 = h - h1;
          index = rep(c(n1, n2), c(h1, h2));
        }
        end = 0;
        for(i in 1:h){
          bgn = end + 1;
          end = end + index[i];
          split[y[bgn:end]] = i;
        }
        split
      }
    
    # order the data by survival time first
    ordr = order(y, -delta);
    y = y[ordr];
    x = x[ordr,];
    delta = delta[ordr];
    
    ds.idx = numeric(nrow(x));
    
    y.idx0 = (1:nrow(x))[delta==0];
    y.idx0 = y.idx0[order(y[delta==0])];
    ds.idx0 = slice.idx(y.idx0, n.slice0, nrow(x));
    
    y.idx1 = (1:nrow(x))[delta==1];
    y.idx1 = y.idx1[order(y[delta==1])];
    ds.idx1 = slice.idx(y.idx1, n.slice1, nrow(x));
    
    ds.idx[ds.idx0 > 0] = ds.idx0[ds.idx0 > 0];
    ds.idx[ds.idx1 > 0] = ds.idx1[ds.idx1 > 0] + n.slice0;
    
    n.per.slice = as.vector(table(ds.idx));
    probs = n.per.slice/nrow(x);
    
    for(i in 1:length(n.per.slice)){
      x.slice = x[(1:nrow(x))[ds.idx==i],];
      cov.slice = cov1(x.slice, use="pair");
      if(i==1){
        ave.covx = probs[i]*cov.slice;
      }else{
        ave.covx = ave.covx + probs[i]*cov.slice;
      }
    }
    
    sigma.x = cov1(x, use="pair");
    sigma.eta = sigma.x - ave.covx;
    
    eign = eigen.decomp(sigma.eta, sigma.x);
    ordr = order(eign$values, decreasing=TRUE);
    e.val = eign$values[ordr];
    e.vec = eign$vectors[,ordr];
    
    if(is.null(colnames(x))){
      x.names = paste("X", 1:ncol(x), sep="");
    }else{
      x.names = colnames(x);
    }
    dimnames(e.vec) = list(x.names, paste("Dir", 1:ncol(e.vec), sep=""));
    
    n.s = n.slice1 + n.slice0;
    ds = list(y=y, x=x, delta=delta, eval=e.val, evec=e.vec, nslice=n.s);
    ds$nslice0 = n.slice0;
    ds$nslice1 = n.slice1;
    
    class(ds) = "ds";
    ds
  }
"edr.n" <-
  function(object, n){
    object$evec[,1:n]
  }
"edr.percent" <-
  function(object, percent){
    if(percent > 1 || percent < 0){
      stop("percent should be between 0 and 1\n");
    }
    
    values  = object$eval;
    vectors = object$evec;
    
    j=1;
    while(sum(values[1:j])/sum(values) < percent){
      j=j+1; # take the first j eigenvalues
    }
    pct = round(sum(values[1:j])/sum(values), 2);
    cat(paste("eigen.value =", "\n"));
    cat(signif(values,3));
    cat("\n");
    cat(paste("First", j, "eigen values explain",  pct, "variance", "\n"));
    cat("\n");
    
    vectors.mtr = vectors[,1:j];
    vectors.mtr
  }
"eigen.decomp" <-
  function(m1, m2, tol=1e-5){
    # cholesky decomposition of m2 = t(cm2) %*% cm2
    # and inverse(t(cm2)) = t(inverse(cm2)) 
    cm2 = chol(m2); 
    inv.cm2 = cm2;
    idx.cm2 = diag(cm2)>tol;
    inv.cm2[idx.cm2, idx.cm2] = solve(cm2[idx.cm2, idx.cm2]);
    
    m3 = t(inv.cm2) %*% m1 %*% (inv.cm2);
    svd.m3 = svd(m3);
    eigen.value = svd.m3$d;
    eigen.vect = inv.cm2 %*% svd.m3$v;
    result = list(values=eigen.value, vectors=eigen.vect);
    result
  }
"plot.3d.sir" <-
  function(object, which=1:2, angles=c(60, 120), z.plane=NULL,logY=FALSE) {
    library(scatterplot3d)
    
    if(length(which)!=2){
      stop("Please indicate 2 and only 2 directions for plot.3d\n");
    }
    if(length(angles)>6){
      stop("no more than 6 directions can be plot at one time");
    }
    
    dirs = object$x %*% object$evec[,which];
    if(logY){
      surv = log(object$y);
      labZ = "log(survival time)";
    }else{
      surv = object$y;
      labZ = "survival time";
    }
    labX = colnames(object$evec[,which]);
    
    if(length(angles)==2){ par(mfrow=c(1,2)); }
    if(length(angles)==3 || length(which)==4){ par(mfrow=c(2,2)); }
    if(length(angles)==5 || length(which)==6){ par(mfrow=c(2,3)); }
    
    d = object$delta;
    
    for(i in 1:length(angles)){
      s3d = scatterplot3d(dirs[,1], dirs[,2], xlab=labX[1], grid=TRUE, 
                          ylab=labX[2], zlab=labZ, surv, angle=angles[i], type="n");
      s3d$points3d(dirs[d==1,1], dirs[d==1,2], surv[d==1], 
                   col="blue", type="p", pch=16);
      s3d$points3d(dirs[d==0,1], dirs[d==0,2], surv[d==0], 
                   col="red", type="p", pch=10);
      if(!is.null(z.plane)){
        s3d$plane3d(z.plane, 0 ,0);
      }
    }
  }
"plot.sir" <-
  function(object, which=1:ncol(object$evec), logY=FALSE) {
    if(length(which)>6){
      stop("no more than 6 directions can be plot at one time");
    }
    
    dirs = object$x %*% object$evec[,which];
    if(logY){
      surv = log(object$y);
      labY = "log(survival time)";
    }else{
      surv = object$y;
      labY = "survival time";
    }
    labX = colnames(object$evec)[which];
    
    if(length(which)==2){ par(mfrow=c(1,2)); }
    if(length(which)==3 || length(which)==4){ par(mfrow=c(2,2)); }
    if(length(which)==5 || length(which)==6){ par(mfrow=c(2,3)); }
    
    for(i in 1:length(which)){
      plot(dirs[,i][object$delta==1], surv[object$delta==1], 
           col="blue", type="p", pch=16, 
           xlab=labX[i], ylab=labY, main="", 
           xlim=range(dirs[,i]), ylim=range(surv))
      points(dirs[,i][object$delta==0], surv[object$delta==0], 
             col="red", type="p", pch=10);
      legend(min(dirs[,i]) + 0.05*(max(dirs[,i]) - min(dirs[,i])), 
             min(surv) + 0.95*(max(surv) - min(surv)), 
             legend=c("censored", "uncensored"),  
             col=c("red", "blue"), pch=c(10, 16))
    }
  }
"plot.csir" <-
  function(object, which=1:ncol(object$evec), logY=FALSE) {
    plot.sir(object, which=which, logY=logY)
  }
"plot.ds" <-
  function(object, which=1:ncol(object$evec), logY=FALSE) {
    plot.sir(object, which=which, logY=logY)
  }
"print.csir" <-
  function(object, digits = max(3, getOption("digits") - 3), ...)
  {
    cat("Censored Sliced Inverse Regression Model\n\n")
    cat(paste("Number of observation:           ", length(object$y), "\n"))
    n.censor = length(object$y[object$delta==0]);
    cat(paste("Number of censored observation:  ", n.censor, "\n"))
    cat(paste("Number of predictors:            ", ncol(object$x), "\n"))
    cat(paste("Number of slices:                ", (object$nslice), "\n"))
    cat(paste("Kernel width:                    ", (object$h), "\n\n"))
    cum.e = cumsum(object$eval/sum(object$eval))
    evals = rbind(object$eval, cum.e)
    rownames(evals) = c("Eigenvalues", "Cum.Sum.R^2");
    colnames(evals) = colnames(object$evec);
    cat("Eigenvalues:\n")
    print(evals, digits=digits)
    cat("\nAsym Chi-square test of SIR directions:\n")
    print(sir.test(object), digits=digits)
    cat("\nEigenvectors:\n")
    print(object$evec, digits=digits)
    invisible(object)
  }
"print.ds" <-
  function(object, digits = max(3, getOption("digits") - 3), ...)
  {
    cat("Double Slicing of Survival time\n\n")
    cat(paste("Number of observation:           ", length(object$y), "\n"))
    n.censor = length(object$y[object$delta==0]);
    cat(paste("Number of censored observation:  ", n.censor, "\n"))
    cat(paste("Number of predictors:            ", ncol(object$x), "\n"))
    cat(paste("Number of slices (uncensored):   ", object$nslice1, "\n"))
    cat(paste("Number of slices (censored):     ", object$nslice0, "\n\n"))
    cat("Eigenvalues:\n")
    cum.e = cumsum(object$eval/sum(object$eval))
    evals = rbind(object$eval, cum.e)
    rownames(evals) = c("Eigenvalues", "Cum.Sum.R^2");
    colnames(evals) = colnames(object$evec);
    print(evals, digits=digits)
    cat("\nAsym Chi-square test of SIR directions:\n")
    print(sir.test(object), digits=digits)
    cat("\nEigenvectors:\n")
    print(object$evec, digits=digits)
    invisible(object)
  }
"sir.test" <-
  function(object, nd=length(object$eval)) {
    if(class(object) != "csir" && class(object) != "ds") {
      stop("wrong class of object in sir.test\n"); 
    }
    e = sort(object$eval);
    p = length(object$eval);
    n = length(object$y);
    l = min(p, nd)
    chisq = numeric(l);
    df    = numeric(l);
    p.val = numeric(l);
    for (i in 0:(l-1)){
      j = i+1;
      chisq[j] = n*sum(e[1:(p-i)])
      df[j] = (p-i)*(object$nslice-i-1)
      p.val[j] = 1-pchisq(chisq[j], df[j])
    }
    test = data.frame(Chisq=chisq, df=df, p.value=p.val);
    rnames = character(l);
    for(i in 1:l){
      rnames[i] = paste("D=", i-1, " vs. ", "D>=", i, sep="");
    }
    rownames(test) = rnames;
    test
  }
#==================================================#
####               main programs                  ####
#==================================================#

Data = Get.Data()  # the simulated data over 500 repetations 
G.set = array(0, dim = c(repetition, B, n))  # perturbed value
for (i in 1:repetition) { G.set[i,,] = matrix(data = rexp(B*n, 1), nrow = B, ncol = n) }
Repeat = function(r){
  set.seed(1)
  data = Data$data[[r]]  # the data of r-th repetation
  cens.rate = Data$censor.rate[r]
  cure.rate = Data$cure.rate[r]
  SIR.rslt = SIR(data)  #  effective dimension redution by SIR method
  X = SIR.rslt$DIR  # X = (alpha.1*Z....,alpha.1*Z), effective dimension redution by SIR method
  q.est = SIR.rslt$q.est  # the estimated q, using chi-square test
  data.edr = data.frame(Y = data$Y, delta = data$delta, X = X)  # data after effective dimension redution
  hn = bandwidth(data.edr)  # bandwidth of X.1,...,X.q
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
    ## compute bootstrap estimates gamma.est and beta.est
    # G = rexp(n, 1)  # perturbed value
    set.seed(b+8000)
    index = sample(1:n, n, replace = TRUE)
    data = data.original[index,]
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
    beta.est = Get.beta(data, S.T0, eta.est)  
    gammabeta.est = c(gamma.est, beta.est)
    return(gammabeta.est)
  }
  bootstrap.est = sapply(1:B, SE.bootstrap)
  gamma.StdErr = apply(bootstrap.est[1:p2,], 1, sd)
  beta.StdErr = apply(bootstrap.est[(p2+1):(p2+p1),], 1, sd)
  gamma.percentile = matrix(0, nrow = p2, ncol = 2)  # the i row is gamma.i, the 1 col is the 2.5% quantile, the 2 col is 97.5% quantile
  beta.percentile = matrix(0, nrow = p1, ncol = 2)
  for (i in 1:p2) { gamma.percentile[i,] =  quantile(bootstrap.est[i,], probs = c(0.025,0.975)) }
  for (i in (p2+1):(p2+p1)) { beta.percentile[i-p2,] =  quantile(bootstrap.est[i,], probs = c(0.025,0.975)) }
  rownames(gamma.percentile) = paste('gamma', 0:(p2-1), sep = '')
  rownames(beta.percentile) = paste('beta', 0:(p1-1), sep = '')
  colnames(gamma.percentile) = c('2.5%', '97.5%')
  colnames(beta.percentile) = c('2.5%', '97.5%')
  return(list(beta.est=beta.est, gamma.est=gamma.est,
              gamma.StdErr = gamma.StdErr, beta.StdErr = beta.StdErr,
              gamma.percentile = gamma.percentile, beta.percentile = beta.percentile,
              cens.rate=cens.rate, cure.rate=cure.rate)
  )
}


# parallel
no_cores <- detectCores(logical = FALSE) - 2 # the number of core
if(no_cores>=100){ no_cores = 100 } # the number of core 
cl<-makeCluster(no_cores)  # 
registerDoParallel(cl)  # register parallel
packagelist = c('maxLik', 'np', 'quantreg', 'nleqslv', 'bootstrap')
MyRsult = foreach(r = 1:repetition, .combine = rbind, .multicombine = TRUE, .packages = packagelist)  %dopar%  Repeat(r)
MyRsult = Transform(MyRsult)  
MySummary = GetSummary()
stopImplicitCluster()  # end parallel
#======================  end =========================





