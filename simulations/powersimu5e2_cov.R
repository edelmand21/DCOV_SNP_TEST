library(parallel)
library(AssocTests)

source("./functions/sim_functions_revised.R")
nsim <- 10000
n <- 300
mafs <- c(0.1,0.25,0.4,0.5)
for (gg in 1:4) {
maf <- mafs[gg]
#h <- 0.5
diff02 <- 1
siglev <- 5e-2
RNGkind("L'Ecuyer-CMRG")
set.seed(123)
beta1 <- 1
beta2 <- 0

pv0 <- pv1 <- pv2 <- pv3 <- pv4 <- pvcat <- pvmax <- pvrec <-  rep(NA, nsim)

pvalues <- as.list(rep(NA,11))

for (k in 1:11) {
h <- 0.1*(k-1)
pvalues[[k]] <- mclapply(1:nsim, function(j) {
  X <- rbinom(n, 2, maf)
  Z1 <- rbinom(n, 1, 0.5)
  Z2 <- rnorm(n, 60, 10)
  Y <- beta1*Z1 + beta2* Z2 + diff02 * (1 * (X==2) + h * 1 * (X==1)) + 5* rnorm(n)
  #Y <- rnorm(n)
  #U <- floor(runif(1, 0, 3))
  #Y <- diff02 * (X==U) + 2*rnorm(n)
  cov <- cbind(Z1, Z2)
  Xmat <- cbind(X,rbinom(n,2,0.5))  
  
  pv0 <- snptest(Xmat, Y, b=0, M = 1, m = 0, covariates = cov)$p.recalc[1]
  pv1 <- snptest(Xmat, Y, b=1, M = 1, m = 0, covariates = cov)$p.recalc[1]
  pv2 <- snptest(Xmat, Y, b=2, M = 1, m = 0,  covariates = cov)$p.recalc[1]
  pv3 <- snptest(Xmat, Y, b=3, M = 1, m = 0, covariates = cov)$p.recalc[1]
  pv4 <- snptest(Xmat, Y, b=4, M = 1, m = 0,  covariates = cov)$p.recalc[1]
  
  facX <- as.factor(cbind(X))
  fit <- lm(Y ~ facX + Z1 + Z2)
  fit0 <- lm(Y ~ Z1 + Z2)
  pvcat <- anova(fit,fit0)[[6]][2]
  
  
  #rec <- 1*(X==2)
  #fit <- lm(Y ~ rec)
  #pvrec <- anova(fit)[[5]][1]
  
  return(list(pv0, pv1, pv2, pv3, pv4, pvcat))
}, mc.cores = 25)


}


save(pvalues, file = paste("./results/", maf, "_power5e2cov_test.Rdata", sep = ""))
}
