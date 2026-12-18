rm(list = ls(all.names = TRUE))
library(parallel)
library(AssocTests)
library(microbenchmark)
RhpcBLASctl::blas_set_num_threads(1)
source("functions/sim_functions_revised.R")
nsim <- 20
runs <- 100
#n <- 2000
maf <- 0.5
p <- 50
q <- 10
RNGkind("L'Ecuyer-CMRG")
set.seed(1)


pv0 <- pv1 <- pv2 <- pv3 <- pv4 <- pvcat <- pvmax <- pvrec <-  rep(NA, nsim)

comptime <- as.list(rep(NA,5))

for (k in 1:5) {
RhpcBLASctl::blas_set_num_threads(1)

comptime[[k]] <- mclapply(1:nsim, function(u) {
  n <- 200000*k
  Z <- matrix(rnorm(n*q), ncol = q)
  Xmat <- matrix(as.numeric(rbinom(n*p, 2, maf)), ncol = p)
  Y <- rnorm(n)

  mb <- microbenchmark(
    pv2fast = snptest(Xmat, Y, b=2, M = 1e-3, m = 0, covariates = Z),
    pv3fast = snptest(Xmat, Y, b=3, M = 1e-3, m = 0, covariates = Z),
    pv4     = snptest_b4(Xmat, Y, covariates = Z),
    times = runs, control = list(order = "random", warmup = 1))
  mn <- tapply(mb$time, mb$expr, mean)

  return(list(mn["pv2fast"], mn["pv3fast"], mn["pv4"]))
} , mc.cores= 20)
}



pv2naiv <- pv2fast <- pv3naiv <- pv3fast <- pv4 <- pvmax <- matrix(ncol=5, nrow=nsim)

for (k in 1:5) {
  for (j in 1:nsim) {
    if (is.numeric(comptime[[k]][[j]][[1]])) {
    pv2fast[j,k] <- comptime[[k]][[j]][[1]]
    pv3fast[j,k]  <- comptime[[k]][[j]][[2]]
    pv4[j,k] <- comptime[[k]][[j]][[3]]
    }
  }
}

mean_na <- function(x) {mean(x,na.rm=TRUE) }

timeb2fast_big <- 2e5*apply(pv2fast,2,mean_na)/60e9
timeb3fast_big <- 2e5*apply(pv3fast,2,mean_na)/60e9
timeb4_big <- 2e5*apply(pv4,2,mean_na)/60e9




nlist <- c(500,1000,2000,4000,8000)
RhpcBLASctl::blas_set_num_threads(1)
source("functions/sim_functions_revised.R")
for (k in 1:5) {
  comptime[[k]] <- mclapply(1:nsim, function(u) {
    n <- nlist[k]
    Xmat <- matrix(as.numeric(rbinom(n*p, 2, maf)), ncol = p)
    Y <- rnorm(n)
    

    
    mb <- microbenchmark(
      pv2naiv = snptest(Xmat, Y, b=2, M = 1, m = 0),
      pv2fast = snptest(Xmat, Y, b=2, M = 1e-3, m = 0),
      pv3naiv = snptest(Xmat, Y, b=3, M = 1, m = 0),
      pv3fast = snptest(Xmat, Y, b=3, M = 1e-3, m = 0),
      pv4     = snptest_b4(Xmat, Y),
      pvmax   = for (i in 1:p) nmax3(Y, Xmat[,i]),
      times = runs,control = list(order = "random", warmup = 1))
      mn <- tapply(mb$time, mb$expr, mean)
    
    return(list(mn["pv2naiv"], mn["pv2fast"], mn["pv3naiv"], mn["pv3fast"], mn["pv4"], mn["pvmax"]))
  } , mc.cores= 20)
}

for (k in 1:5) {
  for (j in 1:20) {
    if (is.numeric(comptime[[k]][[j]][[1]])) {
      pv2naiv[j,k] <- comptime[[k]][[j]][[1]]
      pv2fast[j,k] <- comptime[[k]][[j]][[2]]
      pv3naiv[j,k] <- comptime[[k]][[j]][[3]]
      pv3fast[j,k]  <- comptime[[k]][[j]][[4]]
      pv4[j,k] <- comptime[[k]][[j]][[5]]
      pvmax[j,k] <- comptime[[k]][[j]][[6]]
    }
  }
}

mean_na <- function(x) {mean(x,na.rm=TRUE) }

timeb2naiv_small <-  2e5*apply(pv2naiv,2,mean_na)/60e9
timeb2fast_small  <-  2e5*apply(pv2fast,2,mean_na)/60e9
timeb3naiv_small  <-  2e5*apply(pv3naiv,2,mean_na)/60e9
timeb3fast_small  <-  2e5*apply(pv3fast,2,mean_na)/60e9
timeb4_small  <-  2e5*apply(pv4,2,mean_na)/60e9
timemax_small  <-  2e5*apply(pvmax,2,mean_na)/60e9



save.image("./results/comptime_revision.RData")


