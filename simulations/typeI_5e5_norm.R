rm(list = ls(all.names = TRUE))
library(parallel)
library(AssocTests)
source("./functions/sim_functions_revised.R")
nsim <- 10000
n <- 300
maf <- 0.5
#h <- 0.5
diff02 <- 0
siglev <- 5e-5
RNGkind("L'Ecuyer-CMRG")
set.seed(2)
p <- 10000

pv0 <- pv1 <- pv2 <- pv3 <- pv4 <- pvcat <- pvmax <- pvrec <-  rep(NA, nsim)

pvalues <- as.list(rep(NA,11))

for (k in 1:5) {
  pvalues[[k]] <- mclapply( 1:nsim, function(j) {
    maf <- 0.1*k
    X <- rbinom(n*p, 2, maf)
    Y <- rnorm(n)
    Xmat <- matrix(X,ncol=p)
    
    pv0 <- snptest(Xmat, Y, b=0, M = 5e-4, m = 5e-7)$p.recalc
    pv1 <- snptest(Xmat, Y, b=1, M = 5e-4, m = 5e-7)$p.recalc
    pv2 <- snptest(Xmat, Y, b=2, M = 5e-4, m = 5e-7)$p.recalc
    pv3 <- snptest(Xmat, Y, b=3, M = 5e-4, m = 5e-7)$p.recalc
    pv4 <- snptest(Xmat, Y, b=4, M = 5e-4, m = 5e-7)$p.recalc
    
    #Xmatf <- matrix(as.factor(X), ncol = p)
    #pvcat <- sapply(1:p, function(u) {
    #  xx <- Xmatf[,u]
    #  fit <- lm(Y~ xx)
    #  pvc <- try(anova(fit)[[5]][1])
    #  if (inherits(pvc, "try-error")) pvc <- 1
    #  return(pvc)
    #})
    pvcat <- NA
    
    
    #pvmax <- try(nmax3(Y, X)$p)
    #if (class(pvmax) =="try-error") pvmax <- 1
    pvmax <- 1
    
    #rec <- 1*(X==2)
    #fit <- lm(Y ~ rec)
    #pvrec <- anova(fit)[[5]][1]
    pvrec <- 1
    
    return(list(pv0, pv1, pv2, pv3, pv4, pvcat))
  }, mc.cores= 25)
  
  
}






pow0 <- pow1 <- pow2 <- pow3 <- pow4 <-  powcat <- rep(NA, 5)
siglev <- 5e-5
for (k in 1:5) {
  pvalues_vec <- unlist(pvalues[[k]])
  pow <- sapply(1:6, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]
}

save(pow2,pow3,pow4,powcat, file="./results/typeI_5e5_norm.RData")