#' Time-Varying Bayesian Hierarchical Distributed Lag Nonlinear Model
#'
#' This function fits the Time-Varying Bayesian Hierarchical Distributed Lag Nonlinear Model, BHDLNM. This model is typically used as the first stage model for the two-stage meta-analysis framework.
#' @importFrom magic adiag
#' @importFrom Matrix symmpart
#' @importFrom MASS glm.nb
#' @importFrom mvtnorm dmvnorm
#' @param X a list that contains the data for the nonlinear covariate matrix in each value. these matrices should reflect the two or three nonlinearities in advance. for this, note the examples below.
#' @param Y a vector that will be used for the count response variable.
#' @param Z a list that contains the data for the linear covariates matrix in each value.
#' @param L a maximum lag time.
#' @param nburn the number of MCMC in transition period.
#' @param nthin the number of thinning interval.
#' @param smcmc the number of MCMC for analysis.
#' @param lagdim the number of basis which allows the nonlinearity for the lag dimension.
#' @param vardim the number of basis which allows the nonlinearity for the covariate dimension.
#' @param negbin logical, if \texttt{TRUE}, the negative binomial likelihood of model is assumed. otherwise, the poisson likelihood is assumed .
#' @param time logical, if \texttt{TRUE}, the nonlinearity for the time dimension is assumed.
#' @param tdim the number of basis which allows the nonlinearity for the time dimension. for using this nonlinearity, the argument 'time' should be \texttt{TRUE}.
#' @export
#' @examples
#'
#' # Constructing the design matrix reflecting the three nonlinearities
#'
#' ngroup <- 30; L <- 21
#'
#' ## variable dimension
#' varfun <- "bs"; vardeg <- 2; vardim <- 3; varq <- c(0.4)
#' varknots <- matrix(0, nr = ngroup, nc = vardim - 2)
#' varbknots <- matrix(0, nr = ngroup, nc = 2)
#'
#' ## lag dimension
#' lagfun <- "ns"; lagdim <- 5
#'
#' ## time dimension
#' tdim <- 1
#'
#' X <- list() # x: original predictor matrix of all groups
#' for (g in 1:ngroup) {
#'   varknots[g,] <- quantile(x[,g], varq)
#'   varbknots[g,] <- range(x[,g])
#'
#'   argvar <- list(fun = varfun, degree = vardeg, knots = varknots[g,])
#'   arglag <- list(fun = lagfun, knots = dlnm::logknots(L, df = lagdim, int = TRUE))
#'
#'   Xnotime <- dlnm::crossbasis(x[,g], lag = L, argvar = argvar, arglag = arglag)
#'   tmat <- matrix(scale(1:nrow(Xnotime)), nr = nrow(Xnotime), nc = ncol(Xnotime))
#'
#'   X[[g]] <- cbind(Xnotime, Xnotime * tmat)
#' }
#'
#' # Fitting BHDLNM
#'
#' BHDLNM_fit <- tBHDLNM(X = X, Y = Y, Z = Z, L = L, nburn = 5000, nthin = 5, smcmc = 5000,
#' lagdim = 5, vardim = 2, tdim = 1, negbin = TRUE, time = TRUE)
BHCR_tDLNM <- function(X,Y,Z=NULL,L,nburn,nthin,smcmc,lagdim,vardim,initnegbin=F,time=F,tdim=NULL) {

  get_loglik_pois <- function(y,logmu,psi=NULL) {
    sum(dpois(y,lambda=exp(logmu),log=T))
  }

  get_loglik_neg <- function(y,logmu,psi) {
    sum(dnbinom(y,size=psi,mu=exp(logmu),log=T))
  }

  mkomega <- function(L,sigma,eta) {
    A <- diag(sqrt(sigma*exp(eta[1]*(1:L-1))))
    wvec <- exp(eta[2]*(1:L-1))
    cp <- crossprod(1-t(wvec))
    M2 <- diag(wvec^2)
    cov <- M2+cp
    B <- cov2cor(cov)
    return(A%*%B%*%A)
  }

  # Preprocessing
  ngroup <- length(Y); T <- c()
  for (g in 1:ngroup) {
    T[g] <- length(Y[[g]])
  }

  Xdes <- X

  if (is.null(Z)) {
    Z <- list()
    for (g in 1:ngroup) {
      Z[[g]] <- matrix(1,nrow=T[g],ncol=1)
    }
  } else {
    for (g in 1:ngroup) {
      Z[[g]] <- cbind(1,Z[[g]])
    }
  }
  nparz <- sapply(Z,ncol)

  tdim <- ifelse(time,tdim,0)
  nparx <- lagdim*vardim*(tdim+1)

  # Number of iteration
  nmcmc <- nburn + (nthin * smcmc)

  # Matrices for saving MCMC iterations
  theta_mcmc <- array(NA, dim=c(ngroup,smcmc,lagdim,vardim,tdim+1))
  #beta_mcmc <- array(NA, dim=c(ngroup,smcmc,nparz))
  mu_mcmc <- array(NA,dim=c(smcmc,lagdim,vardim,tdim+1))
  eta_mcmc <- array(NA,dim=c(smcmc,2,vardim,tdim+1))
  gamma_mcmc <- array(NA,dim=c(smcmc,2,vardim,tdim+1))
  psi_mcmc <- matrix(NA,nr=smcmc,nc=ngroup)

  # Initializing Parameters & Hyperpriors
  theta <- array(0, dim=c(ngroup,lagdim,vardim,tdim+1))
  beta <- list(); for (g in 1:ngroup) beta[[g]] <- rep(0,nparz[g])
  Xtheta <- Zbeta <- list()#matrix(0,nr=dim(Xdes[[1]]),nc=ngroup)
  mu <- array(0, dim=c(lagdim,vardim,tdim+1))
  eta <-   array(-0.5,dim=c(2,vardim,tdim+1))
  gamma <-   array(-0.5,dim=c(2,vardim,tdim+1))
  psi <- numeric(ngroup)
  psi_step <- numeric(ngroup) # for the adaptive MH


  # Set Hyperparameters

  ## ML estimator

  ## For theta
  ml <- list()
  thetbet.ind <- list()
  for (g in 1:ngroup) {
    if (ncol(Z[[g]]) == 1) {
      thetbet.ind[[g]] <- c(2:(1+nparx),1)
    } else {
      thetbet.ind[[g]] <- c(2:(1+nparx),1,(2+nparx):(nparx+ncol(Z[[g]])))
    }
  }
  thetaML <- array(NA,dim=c(ngroup,lagdim,vardim,tdim+1))
  covML <- list()#array(NA, dim=c(ngroup,vardim,lagdim,lagdim))
  MLvcov <- list()
  for (g in 1:ngroup) MLvcov[[g]] <- matrix(0,length(thetbet.ind[[g]]),length(thetbet.ind[[g]]))

  for (g in 1:ngroup) {
    if(ncol(Z[[g]])==1) {
      if(initnegbin==F) {
        ml[[g]] <- glm(Y[[g]]~Xdes[[g]],family = poisson())
        psi[g] <- 3
        psi_step[g] <- 0.5
      } else {
        ml[[g]] <- glm.nb(Y[[g]]~Xdes[[g]])
        psi[g] <- ml[[g]]$theta
        psi_step[g] <- ml[[g]]$SE.theta/3
      }
    } else {
      if(initnegbin==F) {
        ml[[g]] <- glm(Y[[g]]~Xdes[[g]]+Z[[g]][,-1],family = poisson())
        psi[g] <- 3
        psi_step[g] <- 0.5
      } else {
        ml[[g]] <- glm.nb(Y[[g]]~Xdes[[g]]+Z[[g]][,-1],glm.control(maxit=100))
        psi[g] <- ml[[g]]$theta
        psi_step[g] <- ml[[g]]$SE.theta/3
      }
    }
    MLvcov[[g]] <- vcov(ml[[g]])[thetbet.ind[[g]],thetbet.ind[[g]]]
    thetaML[g,,,] <- array(ml[[g]]$coefficients[-1][1:nparx],c(lagdim,vardim,tdim+1))
    covMLtemp <- array(dim=c(vardim,lagdim,lagdim,tdim+1))
    for (k in 1:(tdim+1)) {
      for (v in 1:vardim) {
        vind <- (lagdim*(v-1)+1):(lagdim*v) + lagdim*vardim*(k-1)
        covMLtemp[v,,,k] <-vcov(ml[[g]])[-1,-1][vind,vind]
      }
    }
    covML[[g]] <- covMLtemp
  }

  ## For beta
  betaML <- list()#matrix(NA,nr=ngroup,nc=nparz)
  for (g in 1:ngroup) {
    betaML[[g]] <- ml[[g]]$coefficients[-c(2:(nparx+1))]
  }
  beta <- betaML
  theta <- thetaML
  Bbeta <- list(); for (g in 1:ngroup) Bbeta[[g]] <- 10^6*diag(nparz[g])# 10^6*diag(nparz)

  for (g in 1:ngroup) {
    Xtheta[[g]] <- Xdes[[g]]%*%c(theta[g,,,])
    Zbeta[[g]] <- Z[[g]]%*%beta[[g]]
  }

  ## For eta & gamma
  sigma2_eta <- sigma2_gamma <-matrix(0,vardim,tdim+1);
  omega_eta <- omega_gamma <- array(dim=c(vardim,lagdim,lagdim,tdim+1))
  for (k in 1:(tdim+1)) {
    for (v in 1:vardim) {
      varml <- c(); for (g in 1:ngroup) varml <- c(varml,covML[[g]][v,1,1,k])
      sigma2_eta[v,k] <- sigma2_gamma[v,k] <- mean(varml)#mean(covML[,v,1,1])
      omega_eta[v,,,k] <- mkomega(lagdim,sigma2_eta[v,k],eta[,v,k])
      omega_gamma[v,,,k] <- mkomega(lagdim,sigma2_gamma[v,k],gamma[,v,k])
      if (k==1 & v==1) {
        omegamat_eta <- omega_eta[v,,,k]
        omegamat_gamma <- omega_gamma[v,,,k]
      } else {
        omegamat_eta <- adiag(omegamat_eta,omega_eta[v,,,k])
        omegamat_gamma <- adiag(omegamat_gamma,omega_gamma[v,,,k])
      }
    }
  }


  Bphi00 <- list(); for (g in 1:ngroup) Bphi00[[g]] <- adiag(omegamat_eta,Bbeta[[g]])
  Bphi0 <- list()#array(NA,dim=c(ngroup,nparx+nparz,nparx+nparz))
  bphi1 <- list()#matrix(NA,nr=ngroup,nc=nparx+nparz)
  Bphi1 <- list()#array(NA,dim=c(ngroup,nparx+nparz,nparx+nparz))
  for (g in 1:ngroup) {
    Bphi0[[g]] <- Bphi00[[g]] %*% solve(MLvcov[[g]] + Bphi00[[g]],tol=1e-22)
    bphi1[[g]] <- c(mu,rep(0,nparz[g])) + Bphi0[[g]] %*%
      (c(thetaML[g,,,],betaML[[g]]) - c(mu,rep(0,nparz[g])))
    Bphi1[[g]] <- (diag(nparx+nparz[g]) - Bphi0[[g]]) %*% Bphi00[[g]]
  }

  # Acceptance rate
  acc_theta <- numeric(ngroup)
  acc_beta <- numeric(ngroup)

  # Likelihood function
  get_loglik <- get_loglik_neg


  # MCMC Iteration
  for (imcmc in 1:nmcmc) {
    # if (imcmc%%20 == 0) {
    #   print(paste(imcmc,"/",nmcmc,sep=""))
    #   if (ngroup > 20) {
    #     sam <- sample(ngroup,20)
    #   } else {
    #     sam <- 1:ngroup
    #   }
    #   print(paste("Acc_theta :",round(acc_theta[sam]/imcmc,4)))
    #   print(paste("Acc_beta :",round(acc_beta[sam]/imcmc,4)))
    # }

    # Generate theta
    for (g in 1:ngroup) {
      theta_old <- c(theta[g,,,])
      Btemp <-  Bphi1[[g]][1:nparx,-(1:nparx)]%*%solve(Bphi1[[g]][-(1:nparx),-(1:nparx)])
      B <- Bphi1[[g]][1:nparx,1:nparx] - Btemp%*%t(Bphi1[[g]][1:nparx,-(1:nparx)])
      b <- bphi1[[g]][1:nparx] + Btemp%*%(beta[[g]]-bphi1[[g]][-(1:nparx)])

      theta_new <- b + t(chol(symmpart(B))) %*% rnorm(nparx)

      loglik_old <- get_loglik(Y[[g]],Xtheta[[g]]+Zbeta[[g]],psi[g])
      loglik_new <- get_loglik(Y[[g]],Xdes[[g]]%*%theta_new+Zbeta[[g]],psi[g])

      prior_old <- dmvnorm(t(theta_old), c(mu), omegamat_eta, log=TRUE)
      prior_new <- dmvnorm(t(theta_new), c(mu), omegamat_eta, log=TRUE)

      prop_old <- dmvnorm(t(theta_old),b,symmpart(B),log=TRUE)
      prop_new <- dmvnorm(t(theta_new),b,symmpart(B),log=TRUE)

      theta_testp <- loglik_new+prior_new-prop_new-
        loglik_old-prior_old+prop_old

      if (log(runif(1)) < theta_testp & !is.nan(theta_testp)) {
        theta[g,,,] <- array(theta_new,c(lagdim,vardim,tdim+1))
        acc_theta[g] <- acc_theta[g] + 1
        # print("acc_theta")
      } else theta[g,,,] <- array(theta_old,c(lagdim,vardim,tdim+1))
      Xtheta[[g]] <- Xdes[[g]]%*%c(theta[g,,,])
    }

    # Generate beta
    for (g in 1:ngroup) {
      beta_old <- beta[[g]]
      Btemp <-  Bphi1[[g]][-(1:nparx),(1:nparx)] %*% solve(Bphi1[[g]][(1:nparx),(1:nparx)])
      if (ncol(Z[[g]]) == 1) {
        Bphi11 <- (Bphi1[[g]][-(1:nparx),(1:nparx)])
      } else {
        Bphi11 <- t(Bphi1[[g]][-(1:nparx),(1:nparx)])
      }
      B <- Bphi1[[g]][-(1:nparx),-(1:nparx)] - Btemp%*%Bphi11
      b <- bphi1[[g]][-(1:nparx)] + Btemp%*%(c(theta[g,,,])-bphi1[[g]][(1:nparx)])

      beta_new <- b + t(chol(B)) %*% rnorm(nparz[g])

      loglik_old <- get_loglik(Y[[g]],Zbeta[[g]]+Xtheta[[g]],psi[g])
      loglik_new <- get_loglik(Y[[g]],Z[[g]]%*%beta_new+Xtheta[[g]],psi[g])

      prior_old <- dmvnorm(t(beta_old),rep(0,nparz[g]),Bbeta[[g]],log=TRUE)
      prior_new <- dmvnorm(t(beta_new),rep(0,nparz[g]),Bbeta[[g]],log=TRUE)

      prop_old <- dmvnorm(t(beta_old),b,symmpart(B),log=TRUE)
      prop_new <- dmvnorm(t(beta_new),b,symmpart(B),log=TRUE)

      beta_testp <- loglik_new+prior_new-prop_new-
        loglik_old-prior_old+prop_old

      if (log(runif(1)) < beta_testp & !is.nan(beta_testp)) {
        beta[[g]] <- beta_new
        acc_beta[g] <- acc_beta[g] + 1
        # print("acc_beta")
      } else beta[[g]] <- beta_old
      Zbeta[[g]] <- Z[[g]]%*%beta[[g]]
    }

    # Generate eta
    eta_old <- eta
    eta_new <- array(runif(2*vardim*(tdim+1),-0.9,-0.5),c(2,vardim,tdim+1))

    for (k in 1:(tdim+1)) {
      for (v in 1:vardim) {
        omega_eta_old <- omega_eta[v,,,k]
        omega_eta_new <- mkomega(lagdim,sigma2_eta[v,k],eta_new[,v,k])

        eta_testp <- sum(dmvnorm(theta[,,v,k], mu[,v,k], omega_eta_new, log=TRUE)-
                           dmvnorm(theta[,,v,k], mu[,v,k], omega_eta_old, log=TRUE))

        if(log(runif(1)) < eta_testp) {
          eta[,v,k] <- eta_new[,v,k]
        } else eta[,v,k] <- eta_old[,v,k]
        omega_eta[v,,,k] <- mkomega(lagdim,sigma2_eta[v,k],eta[,v,k])

        if (k==1 & v==1) {
          omegamat_eta <- omega_eta[v,,,k]
        } else {
          omegamat_eta <- adiag(omegamat_eta,omega_eta[v,,,k])
        }
      }
    }

    # Generate gamma
    gamma_old <- gamma
    gamma_new <- array(runif(2*vardim*(tdim+1),-0.9,-0.5),c(2,vardim,tdim+1))

    for (k in 1:(tdim+1)) {
      for (v in 1:vardim) {
        omega_gamma_old <- omega_gamma[v,,,k]
        omega_gamma_new <- mkomega(lagdim,sigma2_gamma[v,k],gamma_new[,v,k])

        gamma_testp <- dmvnorm(mu[,v,k], rep(0,lagdim), omega_gamma_new, log=TRUE)-
          dmvnorm(mu[,v,k], rep(0,lagdim), omega_gamma_old, log=TRUE)

        if(log(runif(1)) < gamma_testp) {
          gamma[,v,k] <- gamma_new[,v,k]
        } else gamma[,v,k] <- gamma_old[,v,k]
        omega_gamma[v,,,k] <- mkomega(lagdim,sigma2_gamma[v,k],gamma[,v,k])

        if (k==1 & v==1) {
          omegamat_gamma <- omega_gamma[v,,,k]
        } else {
          omegamat_gamma <- adiag(omegamat_gamma,omega_gamma[v,,,k])
        }
      }
    }


    # Generate mu
    for (k in 1:(tdim+1)) {
      for (v in 1:vardim) {
        B2 <- omega_gamma[v,,,k] %*% solve(omega_gamma[v,,,k] + omega_eta[v,,,k]/ngroup)
        B <- (diag(lagdim) - B2) %*% omega_gamma[v,,,k]
        b <- B2 %*% apply(theta[,,v,k],2,mean)
        mu[,v,k] <- b + t(chol(B)) %*% rnorm(lagdim)
      }
    }

    for (g in 1:ngroup) Bphi00[[g]] <- adiag(omegamat_eta,Bbeta[[g]])
    for (g in 1:ngroup) {
      Bphi0[[g]] <- Bphi00[[g]] %*% solve(MLvcov[[g]] + Bphi00[[g]])
      bphi1[[g]] <- c(mu,rep(0,nparz[g])) + Bphi0[[g]] %*%
        (c(thetaML[g,,,],betaML[[g]]) - c(mu,rep(0,nparz[g])))
      Bphi1[[g]] <- (diag(nparx+nparz[g]) - Bphi0[[g]]) %*% Bphi00[[g]]
    }

    # Generate psi (if negative binomial likelihood is used)

    psi_old <- psi # 1/psi : dispersion parameter
    psi_new <- rnorm(ngroup,psi_old,psi_step)
    
    if (sum(psi_new < 0) > 0) {
      psi[psi_new < 0] <- psi_old[psi_new < 0]
      psi_ind <- c(1:ngroup)[psi_new > 0]
    } else psi_ind <- 1:ngroup
    
    nupdate <- length(psi_ind)
    
    loglik_old <- numeric(nupdate)
    loglik_new <- numeric(nupdate)
    for (g in 1:nupdate) {
      u <- psi_ind[g]
      loglik_old[g] <- get_loglik(Y[[u]],Xtheta[[u]]+Zbeta[[u]],psi_old[u])
      loglik_new[g] <- get_loglik(Y[[u]],Xtheta[[u]]+Zbeta[[u]],psi_new[u])
    }
    
    prop_old <- pnorm(psi_old[psi_ind]/psi_step[psi_ind],log=T)
    prop_new <- pnorm(psi_new[psi_ind]/psi_step[psi_ind],log=T)
    
    psi_testp <- loglik_new-prop_new-loglik_old+prop_old
    
    logunif <- log(runif(nupdate))
    acc_ind <- psi_ind[logunif < psi_testp]
    
    psi[acc_ind] <- psi_new[acc_ind]
    psi[!acc_ind] <- psi_old[!acc_ind]
      
    


    # Save MCMC Samples
    if ((imcmc > nburn) && ((imcmc - nburn) %% nthin == 0)) {
      t <- (imcmc - nburn) %/% nthin
      theta_mcmc[,t,,,] <- theta
      #beta_mcmc[,t,]  <- beta
      mu_mcmc[t,,,]     <- mu
      eta_mcmc[t,,,]    <- eta
      gamma_mcmc[t,,,]  <- gamma
      psi_mcmc[t,] <- psi
    }
  }

  model_out <- list(theta_mcmc=theta_mcmc,mu_mcmc=mu_mcmc
                    ,eta_mcmc=eta_mcmc,gamma_mcmc=gamma_mcmc,psi_mcmc=psi_mcmc)

  return(list(mcmc = model_out))
}
