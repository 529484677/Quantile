 

remove(list = ls())
timestart = Sys.time()
library(quantreg)
library(maxLik)
library(np)
library(nleqslv)
library(bootstrap)
library(foreach)
library(doParallel)
library(Formula)
library(here)
source(here("Shared Functions", "cqr.R"))
closeAllConnections()
Method = 'DA Method'


#==================================================#
####             Parameter settings             ####
#==================================================#

set.seed(1)

repetition = 500  # repetition times
n = 400  # sample size
B = 200  # bootstrap times

tau = 0.9  # quantile level


u1 = -1  # adjust the cure rate and censoring rate
u2 = 1  # adjust the cure rate  and censoring rate
# c0 =0  # adjust the censoring rate
L = 10 # adjust the censoring rate

cmin = 1  # the coeff of bandwidth
cmax = 5  # the coeff of bandwidth

# # true parameters
beta0 = c(1,1,1,1,1)
gamma0 = c(-0.2,1,1,1,1)  # low cure rate
# gamma0 = c(-0.5,-1,1,1,1,1,  1,-1,0.5)  # high cure rate

p1 = length(beta0)  # dim of beta
p2 = length(gamma0)  # dim of gamma
Large = 1e4


#==================================================#
####               Sub functions                 ####
#==================================================#



Get.Data = function(){
  
  Get.random = function(){
    Z0 = 1  # intercept
    Z1 = runif(n,-1,1); Z2 = runif(n,-1,1); Z3 = runif(n,-1,1); Z4 = runif(n,-1,1);
    Z = cbind(Z0,Z1,Z2,Z3,Z4)
    W = Z
    
    # get eta
    gamW = apply(matrix(rep(gamma0,n), nrow = n, byrow = TRUE)*W, 1, sum)  # gamma * W
    peta = logitf(gamW)  # probability of eta = 1
    # eta = rbinom(n, 1, peta)  # random number of eta
    eta = as.numeric(runif(n)<=peta)  # random number of eta
    
    # get T0, T
    error = rnorm(n, 0, 1)
    error.tau = error - qnorm(tau, 0, 1)  # stantard normal error with the tau quantile being 0
    # T0 = apply(matrix(rep(beta0,n), nrow = n, byrow = TRUE)*Z, 1, sum) + ((Z[,2]^2 + Z[,3])^(1/2)*sin(Z[,2]) + Z[,2] + Z[,3]) *error.tau  # transformed failure time of failure subjects
    T0 = apply(matrix(rep(beta0,n), nrow = n, byrow = TRUE)*Z, 1, sum) + 0.5*( 1 + Z[,2] ) *error.tau  # transformed failure time of failure subjects
    TT = eta*T0 + (1-eta)*Large  # T, transformed failure time of the entire population
    TT = eta*T0 + (1-eta)*Large  # T, transformed failure time of the entire population
    
    # get C
    C.tilde = runif(n, 0, L)*(Z[,2]<0.5) + (runif(n,0,L)+1)*(Z[,2]>=0.5)
    # C.tilde = rnorm(n,u0,1)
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
GetSummary = function(){
  
  beta.True <- as.numeric(beta0)
  gamma.True <- as.numeric(gamma0)
  n.gamma = length(gamma.True)
  n.beta = length(beta.True)
  cens.rate = NULL
  cure.rate = NULL
  
  beta.est = matrix(0, nrow = repetition, ncol = p1)
  gamma.est = matrix(0, nrow = repetition, ncol = p2)
  
  for(i in 1:repetition){
    beta.est[i,] = MyRsult[[i]]$beta.est
    gamma.est[i,] = MyRsult[[i]]$gamma.est
    cens.rate[i] = MyRsult[[i]]$cens.rate
    cure.rate[i] = MyRsult[[i]]$cure.rate
  }
  beta.est.avrge = apply(beta.est, 2, mean)
  gamma.est.avrge <<- apply(gamma.est, 2, mean)
  
  beta.SD = apply(beta.est, 2, sd)
  gamma.SD = apply(gamma.est, 2, sd)
  
  cens.Rate <<- round(mean(cens.rate), digits = 3)
  cure.Rate <<- round(mean(cure.rate), digits = 3)
  
  
  beta.MSE = apply((beta.est - matrix(rep(beta.True, repetition), repetition, n.beta, byrow = T))^2, 2, mean)
  gamma.MSE = apply((gamma.est - matrix(rep(gamma.True, repetition), repetition, n.gamma, byrow = T))^2, 2, mean)
  Sum.BetaMSE = sum(beta.MSE)
  Sum.gammaMSE = sum(gamma.MSE)
  
  
  options(digits=3)  # decimal point
  summry.beta <- rbind(beta.est.avrge - beta.True
                       , beta.SD
                       , beta.MSE)
  summry.gamma <- rbind(gamma.est.avrge - gamma.True
                        , gamma.SD
                        , gamma.MSE)
  summary.BetaGamma = cbind(summry.gamma, summry.beta)
  col.name = c(
    paste('gamma', 0:(n.gamma-1),sep = ''),
    paste('beta', 0:(n.beta-1),sep = '')
  )
  row.name <- c("Bias", "SD", 'MSE')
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
logitf = function(u){
  exp(u)/(1+exp(u))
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
####               main programs                  ####
#==================================================#

Data = Get.Data()  # the simulated data over 500 repetations 

Repeat = function(r){
  set.seed(1)
  data = Data$data[[r]]  # the data of r-th repetation
  cens.rate = Data$censor.rate[r]
  cure.rate = Data$cure.rate[r]
  X = Z = cbind(data$Z.Z1, data$Z.Z2, data$Z.Z3, data$Z.Z4)
  W = Z
  y = as.vector(data[,'Y'])
  d = as.vector(data[,'delta'])
  mydata = data.frame(y = y, d = d, X = X, Z = Z)
  fit = cqr(formula = y|d ~ X|Z, data = mydata, tau=tau, method = 'DA')
  gamma.est =  as.vector(fit$gamma)
  beta.est = as.vector(fit$beta)
  return(list(beta.est=beta.est, gamma.est=gamma.est, cens.rate=cens.rate, cure.rate=cure.rate))
  
}



# parallel
no_cores <- detectCores(logical = FALSE) - 2 # the number of core
if(no_cores>=100){ no_cores = 100 } # the number of core 
cl<-makeCluster(no_cores)  # 
registerDoParallel(cl)  # register parallel


packagelist = c('maxLik', 'np', 'quantreg', 'nleqslv', 'bootstrap','Formula')
MyRsult = foreach(r = 1:repetition, .combine = rbind, .multicombine = TRUE, .packages = packagelist)  %dopar%  Repeat(r)
MyRsult = Transform(MyRsult)  
MySummary = GetSummary()
stopImplicitCluster()  # end parallel
# filename = paste(Method,' at tau ',tau, '.csv',sep = '')
# write.csv(MySummary, file = filename)

filename = paste(Method,' at tau ',tau, '.csv',sep = '')  # file name of the result
subfolder <- here("Table S1")  #  create a subfolder to save the result
file_path <- here(subfolder, filename)  # file path
write.csv(MySummary, file = file_path)  # save the result

#======================  end =========================





