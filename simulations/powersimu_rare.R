rm(list = ls(all.names = TRUE))
library(parallel)
library(AssocTests)
library(microbenchmark)
RhpcBLASctl::blas_set_num_threads(1)
source("functions/sim_functions_revised.R")
nsim <- 100000
mafs <- c(0.01,0.05)
ns <- c(3e4,6e3)
for (gg in 1:2) {
maf <- mafs[gg]
n <- ns[gg]
#h <- 0.5
diff02 <- 1
siglev <- 5e-8
RNGkind("L'Ecuyer-CMRG")
set.seed(123)

pv0 <- pv1 <- pv2 <- pv3 <- pv4 <- pvcat <- pvmax <- pvrec <-  rep(NA, nsim)

pvalues <- as.list(rep(NA,11))

for (k in 1:11) {
h <- 0.1*(k-1)
pvalues[[k]] <- mclapply(1:nsim, function(j) {
  X <- rbinom(n, 2, maf)
  Y <-  diff02 * (1 * (X==2) + h * 1 * (X==1)) + 5* rnorm(n)
  #Y <- rnorm(n)
  #U <- floor(runif(1, 0, 3))
  #Y <- diff02 * (X==U) + 2*rnorm(n)
  Xmat <- cbind(X,rbinom(n,2,0.5))  
  
  pv0 <- snptest(Xmat, Y, b=0, M = 5.1e-8, m = 4.9e-8)$p.recalc[1]
  pv1 <- snptest(Xmat, Y, b=1, M = 5.1e-8, m = 4.9e-8)$p.recalc[1]
  pv2 <- snptest(Xmat, Y, b=2, M = 5.1e-8, m = 4.9e-8)$p.recalc[1]
  pv3 <- snptest(Xmat, Y, b=3, M = 5.1e-8, m = 4.9e-8)$p.recalc[1]
  pv4 <- snptest(Xmat, Y, b=4, M = 5.1e-8, m = 4.9e-8)$p.recalc[1]
  
  facX <- as.factor(X)
  fit <- lm(Y ~ facX)
  pvcat <- anova(fit)[[5]][1]
  
  
  
  
  pvmax <- try(nmax3(Y, X)$p.value)
  if (class(pvmax) == "try-error") {
    pvmax <- 1
  }
  return(list(pv0, pv1, pv2, pv3, pv4, pvcat,pvmax))
}, mc.cores = 25)


}


save(pvalues, file = paste("./results/", maf, "_power5e8rare.Rdata", sep = ""))
}
