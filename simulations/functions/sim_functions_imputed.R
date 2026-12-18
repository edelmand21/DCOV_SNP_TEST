## Experimental: SNP Test with imputed data option


require(coga)
require(reticulate)
# py_install("mpmath")
file <- "./functions/pvalue_python.py"
source_python(file)

pvalue_appell <- function(x, lambda1, lambda2, v, digits) {
  a <- v *lambda2/2
  xax <- x/(a+x)
  l21 <- lambda2/lambda1
  pv <- pvalue_python(xax, l21, v, digits)
  if (!is.numeric(pv)) {
    pv <- NA
  }
  return(pv)
}



eigvec <- function(X, b, covariates = NULL) {
  
  n <- nrow(X)
  q <- ncol(X)
  if (is.null(covariates)) {
    p0 <- colSums(X==0)/n
    p1 <- colSums(X==1)/n
    p2 <- 1-p1-p0
    a11 <- b/2*(p0+p2-(p0-p2)^2)   
    a12sq  <- b/2*(4-b)/2 * ((p2-p0)*p1) * ((p2-p0)*p1)
    a22 <- (4-b)/2*(p1-p1^2)
    Tr <- a11+a22
    Dt <- a11*a22-a12sq
    Term1 <- Tr/2
    Term2 <- sqrt(Term1^2 - Dt)
    eig1 <- Term1+Term2
    eig2 <- pmax(Term1-Term2,0)
  } else {
    
    Z <- cbind(rep(1,n),covariates)
    qrZ <- qr(Z)
    Q <- qr.Q(qrZ)[, seq_len(qrZ$rank)]
    
    U <- sqrt(b/2) * X
    V <- sqrt((4-b)/2) * 1*(X==1)
    
    Ures <- U - Q %*% crossprod(Q, U)
    Vres <- V - Q %*% crossprod(Q, V)
    
    a11 <- colSums(Ures^2)/n
    a12 <- colSums(Ures*Vres)/n
    a22 <- colSums(Vres^2)/n
    a12sq <- a12^2
    
    Tr <- a11+a22
    Dt <- a11*a22-a12sq
    Term1 <- Tr/2
    Term2 <- sqrt(Term1^2 - Dt)
    eig1 <- Term1+Term2
    eig2 <- pmax(Term1-Term2,0)
  }
  
  return(list("eig1vec"=eig1, "eig2vec" = eig2))
}

stat <- function(X, Y, b, covariates = NULL) {
  n <- nrow(X)
  het <- 1*(X==1)
  
  if (is.null(covariates)) {
    Yc <- Y - mean(Y)
    stat <- 2 * (b/4*crossprod(X,Yc)^2 + (4-b)/4*crossprod(het,Yc)^2)/sum(Yc^2)
  } else {
    Z <- cbind(rep(1,n), covariates)
    Yadj <-  as.vector(qr.resid(qr(Z), Y))
    stat <- 2 * (b/4*crossprod(X,Yadj)^2 + (4-b)/4*crossprod(het,Yadj)^2)/sum(Yadj^2)
  }
  return(stat)
}






stat_eig <- function(X, Y, b, covariates = NULL, imputed = FALSE) {
  # X: genotypes coded 0/1/2 (numeric/double matrix)
  n <- nrow(X)
  H <- X == 1
  storage.mode(H) <- "double"
  if (imputed) H <- abs(X - 1)   # EXPERIMENTAL: dosages in [0,2], interpolated features (Suppl. C.1)
  qrZ <- qr(cbind(rep(1, n), covariates))
  Q <- qr.Q(qrZ)[, seq_len(qrZ$rank), drop = FALSE]
  Yadj <- as.vector(qr.resid(qrZ, Y))
  
  sX <- colSums(X)
  sH <- colSums(H)
  QX <- crossprod(Q, X)
  QH <- crossprod(Q, H)
  sXX <- 2*sX - sH - colSums(QX^2)   
  sHH <- sH - colSums(QH^2)          
  sXH <- sH - colSums(QX*QH)         
  mono <- sH == 0 & (sX == 0 | sX == 2*n)   # monomorphic SNPs: set exactly to 0
  if (imputed) {
    sXX <- colSums(X^2) - colSums(QX^2)
    sHH <- colSums(H^2) - colSums(QH^2)
    sXH <- colSums(X*H) - colSums(QX*QH)
    mono <- colSums(X != rep(X[1, ], each = n)) == 0
  }
  sXX[mono] <- 0; sHH[mono] <- 0; sXH[mono] <- 0
  
  a11 <- b/2 * sXX/n
  a22 <- (4-b)/2 * sHH/n
  a12sq <- b*(4-b)/4 * (sXH/n)^2
  Tr <- a11+a22
  Dt <- a11*a22-a12sq
  Term1 <- Tr/2
  Term2 <- sqrt(Term1^2 - Dt)
  eig1 <- Term1+Term2
  eig2 <- pmax(Term1-Term2,0)
  
  stat <- 2 * (b/4*crossprod(X,Yadj)^2 + (4-b)/4*crossprod(H,Yadj)^2)/sum(Yadj^2)
  stat[mono] <- 0
  return(list("stats" = stat, "eigs" = list("eig1vec"=eig1, "eig2vec" = eig2)))
}



screentest <- function(eig, stat, n, covariates = NULL) {
  k <- stat
  lam1 <- eig$eig1vec
  lam2 <- eig$eig2vec
  
  qcov <- 0
  if (!is.null(covariates)) {
    qcov <- ncol(as.matrix(covariates))
  }
  
  nadj <- n - qcov
  
  
  q <- length(k)
  pv <- rep(NA,q)
  
  pos <- which(lam2*n - k > 1e-6)
  
  neg <- which(lam2*n - k <= 1e-6)
  
  kpos <- k[pos]
  kneg <- k[neg]
  
  lam1pos <- lam1[pos]
  lam2pos <- lam2[pos]
  lam1neg <- lam1[neg]
  
  consneg <- pf(kneg * (nadj-3) / (lam1neg * n - kneg), 1, nadj-3, lower.tail=FALSE)
  acneg <- pf(kneg * (nadj-2) / (lam1neg * n - kneg), 1, nadj-2, lower.tail=FALSE)
  
  
  #conspos <- 5* (pf(kpos * (nadj-3) / (lam1pos * n + lam2pos * n - 2 * kpos), 1, nadj-3, lower.tail=FALSE))
  conspos <- (pf(kpos * (nadj-3) / (lam1pos * n + lam2pos * n - 2 * kpos), 1, nadj-3, lower.tail=FALSE))
  acpos1 <-   pf(kpos * (nadj-3) / (lam1pos * n - kpos), 1, nadj-3, lower.tail=FALSE)
  
  acpos2 <-   pf(kpos * (nadj-3) / sqrt((lam1pos * n - kpos) * (lam2pos * n - kpos))  , 2, nadj-3, lower.tail=FALSE)
  
  qpos <- length(pos)
  acpos3 <- rep(NA, qpos)
  
  if (qpos >0) {
    for (j in 1:qpos) {
      
      acpos3[j] <-  1 - pcoga2dim(kpos[j] * (nadj-3) / n , 1/2, 1/2 , 1/(lam1pos[j] - kpos[j]/n)/2, 1/(lam2pos[j] - kpos[j]/n)/2) 
      
      if (acpos3[j] < 1e-14) {
        acpos3[j] <- 0
      }
      #   if (scale2 > 1e-2) {
      #     approx1 <- 1 - pcoga2dim(statcog, 1/2, 1/2 , 1/scale1/2, 1/scale2/2) 
      #   } else {
      #     approx1 <- 0
      #   }
      
      
      
      #  if (approx2[j] < 1e-15) {
      #   pv[j] <- approx2[j]
      #  } else {
      #    pv[j] <-max(approx1, approx2[j]) 
      #  }
    }
  }
  
  
  
  
  acpos <- pmax(acpos1, acpos2, acpos3)
  
  p.ac <- rep(NA,q)
  p.co <- rep(NA,q)
  
  p.ac[pos] <- acpos
  p.ac[neg] <- acneg
  
  p.co[pos] <- conspos
  p.co[neg] <- consneg
  
  return(list("p.ac" = p.ac, "p.co" = p.co))
}



#.getPnew <- function(stat,eig1, eig2 , n) {
#  distobj <- AbscontDistribution(d = function(x) dwF(x, lambda1 = 2*(eig1-stat/n), lambda2 = 2*(eig2 - stat/n), v =n-3),  low1 = 0)
#  pv <- 1-distr::p(distobj)(stat*(n-3)/n)
#  return(pv)
#}


.getPnew <- function(stat, eig1, eig2 , n, co, ac, alg, qcov, digits) {
  #distobj <- AbscontDistribution(d = function(x) dwF(x, lambda1 = 2*(eig1-stat/n), lambda2 = 2*(eig2 - stat/n), v =n-3),  low1 = 0)
  lambda1 <- 2*(eig1-stat/n)
  lambda2 <- 2*(eig2 - stat/n)
  if (alg == "appell" & (lambda2/lambda1) > 1e-2) {
    pv <- try(pvalue_appell(x = stat*(n-3-qcov)/n, lambda1 =  lambda1, lambda2 =   lambda2 ,  v = n-3-qcov, digits = digits))
    if (class(pv) == "try-error") 
      pv <- co
    # bad <- class(pv) == "try-error" | pv>co | pv < ac
    
    #  if (bad) {
    #   pv <-.getP(c(eig1-stat/n, eig2 - stat/n, rep(-stat/n, n-3-qcov)))  
    # }
  }
  else {
    #if (lambda2 < 0) {
    pv <- co
    #} else {
    #  pv <-.getP(c(eig1-stat/n, eig2 - stat/n, rep(-stat/n, n-3-qcov)))
    # }
  }
  
  return(pv)
}




snptest <- function(X, Y, b=2, M = 1e-4, m = 1e-64,
                    nchisq = 3e4, alg = "appell",
                    covariates = NULL, imputed = FALSE) {
  # X: genotype matrix
  # Y: pheno vector
  # N>nchisq => No python, but just a Chisq-test
  # alg: we don't change
  # covariates: an n x k matrix (k:=#covariates)
  # Categorical variables: 0's and 1's with dummies
  n <- nrow(X)
  q <- ncol(X)
  
  qcov <- 0
  if (!is.null(covariates)) {
    qcov <- ncol(as.matrix(covariates))
  }
  
  se <- stat_eig(X, Y, b, covariates, imputed)
  stats <- se$stats
  eigs <- se$eigs
  screen <- screentest(eigs, stats, n, covariates)
  
  p.recalc <- p.recalc2 <- rep(NA,q)
  
  small <- which(screen$p.co < m)
  p.recalc[small] <- m
  
  big <- which(screen$p.ac > M)
  p.recalc[big] <- screen$p.ac[big]
  
  sel <- setdiff(1:q, union(small, big))
  
  
  eig1 <- eigs$eig1vec
  eig2 <- eigs$eig2vec
  
  const <- which(eig1 < 1e-3)
  sel <- setdiff(sel, const)
  
  if (n < nchisq & b > 0 & b < 4) {
    for (j in sel) {
      p.recalc[j] <- .getPnew(stats[j], eig1[j], eig2[j], n, screen$p.co[j], screen$p.ac[j], alg, qcov, digits = abs(floor(log10(screen$p.ac[j]))) )
    }
  } else {
    p.recalc <- screen$p.ac
  }
  
  
  return(list("eigen1"= eig1, "eigen2" = eig2, "stats"=stats, "p.co"= screen$p.co, "p.ac" = screen$p.ac,  "p.recalc" = p.recalc))
}


### Only for computation time

snptest_b4 <- function(X, Y, covariates = NULL) {
  n <- nrow(X)
  if (is.null(covariates)) {
    qcov <- 0
    Yc <- Y - mean(Y)
    sxx <- colSums(X^2) - colSums(X)^2 / n
  } else {
    qcov <- ncol(as.matrix(covariates))
    qrZ <- qr(cbind(rep(1,n), covariates))
    Q <- qr.Q(qrZ)[, seq_len(qrZ$rank)]
    Yc <- as.vector(qr.resid(qrZ, Y))
    sxx <- colSums(X^2) - colSums(crossprod(Q, X)^2)
  }
  sxy <- drop(crossprod(X, Yc))
  stats <- 2 * sxy^2 / sum(Yc^2)
  eig1 <- 2 * sxx / n
  p <- pf(stats * (n - qcov - 2) / (eig1 * n - stats), 1, n - qcov - 2, lower.tail = FALSE)
  list(eigen1 = eig1, stats = stats, p = p)
}