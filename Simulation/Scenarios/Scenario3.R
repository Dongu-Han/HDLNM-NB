scenario <- 3

## Generate Data for Simulation

if (scenario == 1) { # Unimodal, without delay
  slope <- 0.002
  intercept <- 5000
  mu <- sample(c(0:20),ngroup,replace=TRUE)
  sigma <- sample(c(10:15),ngroup,replace=TRUE)
  alpha <- rep(0,ngroup)
  beta <- sample(c(2:5),ngroup,replace=TRUE)
} else if (scenario == 2) { # Unimodal, with delay
  slope <- 0.005
  intercept <- 300
  mu <- sample(c(0:20),ngroup,replace=TRUE)
  sigma <- sample(c(10:15),ngroup,replace=TRUE)
  alpha <- runif(ngroup,1,1.2)
  beta <- sample(c(2:5),ngroup,replace=TRUE)
} else if (scenario == 3) { # Decreasing, without delay
  slope <-  0.002
  intercept <- 2000
  mu <- sample(c(-(15:20)),ngroup,replace=TRUE)
  sigma <- sample(c(35:40),ngroup,replace=TRUE)
  alpha <- rep(0,ngroup)
  beta <- sample(c(6:9),ngroup,replace=TRUE)
} else if (scenario == 4) { # Decreasing, with delay
  slope <- 0.005
  intercept <- 300
  mu <- sample(c(-(11:15)),ngroup,replace=TRUE)
  sigma <- sample(c(20:25),ngroup,replace=TRUE)
  alpha <- runif(ngroup,0.8,1)
  beta <- sample(c(2:5),ngroup,replace=TRUE)
}

beta0 <- runif(ngroup,1,2)
mux <- runif(ngroup,0,15)
sigmax <- runif(ngroup,10,20)
medx <- sample(1:T,ngroup,replace=T)

llagfun_true <- array(0,dim=c(length(xgrid),length(lgrid),length(tgrid),ngroup))
for (g in 1:ngroup) {
  for (i in 1:length(xgrid)) {
    for (j in 1:length(lgrid)) {
      for (k in 1:length(tgrid)) {
        lagfun_true[i,j,k,g] <- lagsurf(slope,intercept,xgrid[i],lgrid[j],tgrid[k],mu[g],sigma[g],alpha[g],beta[g])
      }
    }
  }
}

for (isim in 1:nsim) {
  print(c(scenario,isim))
  xall <- matrix(0,nr=T+L,nc=ngroup)
  yall <- matrix(0,nr=T+L,nc=ngroup)
  zall <- matrix(0,nr=T+L,nc=ngroup)
  for (g in 1:ngroup) {
    xdata <- sigmax[g]*sin((-(L-1):T)/T*2*pi - (medx[g])/T*pi)+mux[g]+rnorm(L+T,0,4)
    fxg <- rep(0,T+L)
    for (i in (1:T)+L) {
      for (j in (0:L)+1) {
        if (i > L) {
          fxg[i] <- fxg[i] + lagsurf(slope,intercept,xdata[i-lgrid[j]],lgrid[j],tgrid[i-L],mu[g],sigma[g],alpha[g],beta[g])
        }
      }
    }
    zdata <- rep(beta0[g],T+L)
    ydata <- rpois(T+L,exp(fxg+zdata))
    xall[,g] <- xdata
    yall[,g] <- ydata
    zall[,g] <- zdata
  }
  
  ## Fit Models (tDLNM vs tBHDLNM)
  
  varfun <- "bs"; vardeg <- 2; vardim <- 5; varq <- c(0.3,0.5,0.7)
  lagfun <- "ns"; lagdim <- 5
  tdim <- 1
  theta_ind <- 1:(lagdim*vardim*(tdim+1))+1
  
  varknots <- matrix(0,nr=length(varq),nc=ngroup)
  varbknots <- matrix(0,nr=2,nc=ngroup)
  
  xbasisall <- list()
  xbasistimeall <- list()
  xlagall <- list()
  tdlnm_fit <- list()
  tdlnm_coef <- matrix(0,nr=length(theta_ind),nc=ngroup)
  tbhdlnm_coef <- matrix(0,nr=length(theta_ind),nc=ngroup)
  
  makelag <- function(X,L) {
    T <- length(X)-L+1
    Xlag <- matrix(nr=T+L-1,nc=L)
    for (i in 1:L) {
      Xlag[i:(T+L-1),i] <- X[1:(T+L-i)]
    }
    return(Xlag[-(1:(L-1)),])
  }
  
  tbasis <- scale(1:(T+L))
  tbasis <- tbasis - tbasis[L+round(T/2)]
  for (g in 1:ngroup) {
    xg <- xall[,g]
    varknots[,g] <- quantile(xg,varq,na.rm = TRUE)
    varbknots[,g] <-c(floor(min(xg)),ceiling(max(xg)))
    argvar <- list(fun=varfun,degree=vardeg,knots=varknots[,g],Boundary.knots=varbknots[,g])
    arglag <- list(knots=logknots(L,df=lagdim,int=TRUE))
    
    xlagall[[g]] <- makelag(xg,L+1)
    xbasisall[[g]] <- crossbasis(xg, lag=L, argvar=argvar, arglag=arglag)
    xbasistimeall[[g]] <- xbasisall[[g]]
    for (k in 1:tdim) {
      tmat <- matrix(tbasis,nr=T+L,nc=ncol(xbasisall[[g]]))#matrix(timespl[,k],nr=nrow(X[[g]]),nc=ncol(X[[g]]))#
      xbasistimeall[[g]] <- cbind(xbasistimeall[[g]], xbasisall[[g]]*tmat)
    }
    tdlnm_fit[[g]] <- glm(yall[-(1:L),g] ~ xbasistimeall[[g]][-(1:L),], family=quasipoisson)
    tdlnm_coef[,g] <- tdlnm_fit[[g]]$coefficients[theta_ind]
  }
  
  xlist <- list()
  ylist <- list()
  
  for (g in 1:ngroup) {
    xlist[[g]] <- xbasistimeall[[g]][-(1:L),]
    ylist[[g]] <- yall[-(1:L),g]
  }
  
  bhdlnm_fit <- BHCR_tDLNM(xlist,ylist,NULL,L,nburn,nthin,smcmc,lagdim,vardim,negbin=FALSE,time=TRUE,tdim=1)
  
  ## Check Results
  
  tdlnm_matfit <- array(0,dim=c(length(xgrid),length(lgrid),length(tgrid),ngroup))
  tbhdlnm_matfit <- array(0,dim=c(length(xgrid),length(lgrid),length(tgrid),ngroup))
  
  lagbase <- ns(0:L, knots = logknots(L,df=lagdim,int=TRUE), intercept = TRUE)
  lagvec <- rep(lgrid,each=length(xgrid))
  lagat <- predict(lagbase,lagvec)
  varvec <- rep(xgrid,length(lgrid))
  timevec <- tbasis[-(1:L)]
  theta_ind1 <- 1:(lagdim*vardim)
  theta_ind2 <- 1:(lagdim*vardim) + (lagdim*vardim)
  
  for (g in 1:ngroup) {
    tbhdlnm_coef[,g] <- c(apply(bhdlnm_fit$mcmc$theta_mcmc[g,,,,],c(2,3,4),mean))
    cen <- 0
    varbase <- bs(xlagall[[g]], knots = varknots[,g], degree = vardeg, Boundary.knots = varbknots[,g], intercept = FALSE)
    varat <- predict(varbase,varvec)
    varat <- scale(varat,center=varat[which(xgrid==cen),],scale=FALSE)
    predval <- tensor.prod.model.matrix(list(varat,lagat))
    for (k in 1:length(tgrid)) {
      tdlnm_matfit[,,k,g] <- matrix(predval%*%tdlnm_coef[theta_ind1,g] + 
                                      timevec[k]*predval%*%tdlnm_coef[theta_ind2,g], length(xgrid), length(lgrid))
      tbhdlnm_matfit[,,k,g] <- matrix(predval%*%tbhdlnm_coef[theta_ind1,g] +
                                        timevec[k]*predval%*%tbhdlnm_coef[theta_ind2,g], length(xgrid), length(lgrid))
    }
  }
  
  mise[1,scenario,isim] <- mean((lagfun_true-tdlnm_matfit)^2)
  mise[2,scenario,isim] <- mean((lagfun_true-tbhdlnm_matfit)^2)
  mise[3,scenario,isim] <- mean((lagfun_true-jitter(tbhdlnm_matfit))^2)
}

#save.image(file="Results/Result_Scenario3.Rdata")