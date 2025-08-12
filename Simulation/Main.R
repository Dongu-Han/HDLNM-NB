rm(list=ls())
library(mvtnorm)
library(dlnm)
library(splines)
library(crs)
source("HDLNM_NB.r")

lagsurf <- function(slope,intercept,x,l,t,mu,sigma,alpha,beta) {
  slope*(t+intercept)/((1+((x-mu)/sigma)^2)-0.3)*(l^alpha/L)*exp(-l/beta)
}

L <- 21
T <- 365
xgrid <- -10:30
lgrid <- 0:L
tgrid <- 1:T
ngroup <- 20
nburn <- 3000; nthin <- 3; smcmc <- 3000
nsim <- 30
mise <- array(0,dim=c(2,4,nsim))
dimnames(mise) <- list(c("ML","HDLNM-NB","HDLNM-NB-VB"),paste("Scenario",1:4),NULL)

par(mfcol=c(3,4))
set.seed(123)

source("Scenarios/Scenario1.R")
source("Scenarios/Scenario2.R")
source("Scenarios/Scenario3.R")
source("Scenarios/Scenario4.R")

rmise <- sqrt(apply(mise,c(1,2),mean))
print(rmise)

