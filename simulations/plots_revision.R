## Computation time

load("./results/comptime_revision.RData")
ss <- c(500,1000,2000,4000,8000)
ss2 <- 2e5*(1:5)
png("./figures/comptime_revision.png",width=2400/75*240,height=1200/75*240, res=300)
par(mfrow= c(1,2))
par(mar=c(5,6,4,1)+.1)


plot(1:5, log10(timeb2fast_small),type="b", ylim = c(-1,5), ylab ="Time in Minutes", yaxt="n", xaxt = "n", xlab = "Sample Size", col = "blue",cex=2,pch = 20,cex.lab=2, cex.axis=2, cex.main=2, cex.sub=2,lwd=2)
points(1:5, log10(timeb3fast_small),type="b",pch=15,col="red",lwd=2,cex=2, lty=2)
points(1:5,log10(timeb4_small),type="b",pch=17,col="black",lwd=2,cex=2, lty=3)
points(1:5,log10(timeb2naiv_small),type="b",pch=12,col="darkgreen",lwd=2,cex=2, lty=3)
points(1:5,log10(timeb3naiv_small),type="b",pch=10,col="goldenrod",lwd=2,cex=2, lty=3)
points(1:5,log10(timemax_small),type="b",pch=8,col="purple",lwd=2,cex=2, lty=3)
axis(2,at=-1:5,labels = cumprod(rep(10,7))*0.01,cex.axis=2)
axis(1,at=1:5,labels = ss,cex.axis=2)
legend('bottomright', legend=c('b=2 (fast)', 'b=3 (fast)', 'add. (b=4)', "b=2 (naiv)", "b=3 (naiv)", "nmax3"), 
       pch = c(20,15,17,12,10,8), col = c("blue", 'red' ,"black","darkgreen", "goldenrod","purple"),  bty = "n",cex=2)

plot(ss2, timeb2fast_big/60/24,type="b", ylim = c(0,6), ylab ="Time in Days", xlab = "Sample Size", col = "blue",cex=2,pch = 20,cex.lab=2, cex.axis=2, cex.main=2, cex.sub=2,lwd=2)
points(ss2, timeb3fast_big/60/24,type="b",pch=15,col="red",lwd=2,cex=2, lty=2)
points(ss2,timeb4_big/60/24,type="b",pch=17,col="black",lwd=2,cex=2, lty=3)
legend('bottomright', legend=c('b=2', 'b=3', 'add. (b=4)'), 
       pch = c(20,15,17), col = c("blue", 'red' ,"black"),  bty = "n",cex=2)
dev.off()




## Type I Error non-normal

nsim <- 1e5
load("./results/typeI_5e5_t7.RData")
  t.5e5t.2 <- pow2
  t.5e5t.3 <- pow3
  t.5e5t.4 <- pow4
  t.5e5t.cat <- powcat


load("./results/typeI_5e5_lognorm.RData")
t.5e5l.2 <- pow2
t.5e5l.3 <- pow3
t.5e5l.4 <- pow4
t.5e5l.cat <- powcat


xax <- 0.1*(1:5)
png("./figures/typeI_nonnormal.png",width=2400/75*240,height=1200/75*240, res=300)
par(mfrow= c(1,2))
par(mar=c(5,6,4,1)+.1)
plot(xax,  t.5e5t.2,type="b", ylim = c(0,1e-3), xlab ="Minor Allele Frequency (MAF)", ylab = "Type I Error", col = "blue",cex=2,pch = 20,cex.lab=2, cex.axis=2, cex.main=2, cex.sub=2,lwd=2, main = "t7")
points(xax,  t.5e5t.3,type="b",pch=15,col="red",lwd=2,cex=2, lty=2)
points(xax, t.5e5t.4,type="b",pch=17,col="black",lwd=2,cex=2, lty=3)
points(xax, t.5e5t.cat,type="b",pch=10,col="goldenrod",lwd=2,cex=2, lty=3)
legend('topright', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod"),  bty = "n",cex=2)
abline(a=5e-5,b=0,lty=2)
plot(xax,  t.5e5l.2,type="b", ylim = c(0,1e-2), xlab ="Minor Allele Frequency (MAF)", ylab = "Type I Error", col = "blue",cex=2,pch = 20,cex.lab=2, cex.axis=2, cex.main=2, cex.sub=2,lwd=2, main = "lognormal")
points(xax,  t.5e5l.3,type="b",pch=15,col="red",lwd=2,cex=2, lty=2)
points(xax, t.5e5l.4,type="b",pch=17,col="black",lwd=2,cex=2, lty=3)
points(xax, t.5e5l.cat,type="b",pch=10,col="goldenrod",lwd=2,cex=2, lty=3)
legend('topright', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod"),  bty = "n",cex=2)
abline(a=5e-5,b=0,lty=2)

dev.off()




## Type I Error normal

nsim <- 1e5
load("./results/typeI_005_norm.RData")
t.05.2 <- t.05.3 <- t.05.4 <- t.05.max <- t.05.cat <-   rep(NA, 5)
siglev <- 5e-2
for (k in 1:5) {
  pvalues_mat <- matrix(unlist(pvalues[[k]]),byrow=TRUE, ncol = 8)
  t.05.2[k] <- length(which(pvalues_mat[,3] < siglev ))/ nsim
  t.05.3[k] <- length(which(pvalues_mat[,4] < siglev ))/ nsim
  t.05.4[k] <- length(which(pvalues_mat[,5] < siglev))/ nsim
  t.05.max[k] <- length(which(pvalues_mat[,6] < siglev ))/ nsim
  t.05.cat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
}


load("./results/typeI_5e5_norm.RData")

t.5e5.2 <- pow2
t.5e5.3 <- pow3
t.5e5.4 <- pow4


xax <- 0.1*(1:5)
png("./figures/typeI.png",width=2400/75*240,height=1200/75*240, res=300)
par(mfrow= c(1,2))
par(mar=c(5,6,4,1)+.1)
plot(xax,  t.05.2,type="b", ylim = c(0,0.1), xlab ="Minor Allele Frequency (MAF)", ylab = "Type I Error", col = "blue",cex=2,pch = 20,cex.lab=2, cex.axis=2, cex.main=2, cex.sub=2,lwd=2)
points(xax,  t.05.3,type="b",pch=15,col="red",lwd=2,cex=2, lty=2)
points(xax, t.05.4,type="b",pch=17,col="black",lwd=2,cex=2, lty=3)
points(xax, t.05.cat,type="b",pch=10,col="goldenrod",lwd=2,cex=2, lty=3)
points(xax, t.05.max,type="b",pch=8,col="purple",lwd=2,cex=2, lty=3)
legend('bottomright', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)", "nmax3"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod","purple"),  bty = "n",cex=2)
abline(a=5e-2,b=0,lty=2)
plot(xax,  t.5e5.2,type="b", ylim = c(0,1e-4), xlab ="Minor Allele Frequency (MAF)", ylab = "Type I Error", col = "blue",cex=2,pch = 20,cex.lab=2, cex.axis=2, cex.main=2, cex.sub=2,lwd=2)
points(xax,  t.5e5.3,type="b",pch=15,col="red",lwd=2,cex=2, lty=2)
points(xax, t.5e5.4,type="b",pch=17,col="black",lwd=2,cex=2, lty=3)
legend('bottomright', legend=c('b=2', 'b=3', 'add. (b=4)'), 
       pch = c(20,15,17), col = c("blue", 'red' ,"black"),  bty = "n",cex=2)
abline(a=5e-5,b=0,lty=2)

dev.off()



## Power fuer alpha 0.05 with covariates





load("./results/0.1_power5e2cov.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-2
nsim <- 10000
for (k in 1:11) {
  pow <- sapply(1:6, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
pow2.maf01 <- pow2
pow3.maf01 <- pow3
pow4.maf01 <- pow4
powcat.maf01 <- powcat

load("./results/0.25_power5e2cov.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-2
for (k in 1:11) {
  pow <- sapply(1:6, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
pow2.maf025 <- pow2
pow3.maf025 <- pow3
pow4.maf025 <- pow4
powcat.maf025 <- powcat

load("./results/0.4_power5e2cov.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-2
for (k in 1:11) {
  pow <- sapply(1:6, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
pow2.maf04 <- pow2
pow3.maf04 <- pow3
pow4.maf04 <- pow4
powcat.maf04 <- powcat


load("./results/0.5_power5e2cov.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-2
for (k in 1:11) {
  pow <- sapply(1:6, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
xax <- 0.1*(0:10)
pow2.maf05 <- pow2
pow3.maf05 <- pow3
pow4.maf05 <- pow4
powcat.maf05 <- powcat




xax <- 0.1*(0:10)
png("./figures/power005_cov.png",width=2400/75*240,height=1200/75*240*2.2, res=300)
par(mfrow= c(2,2))
par(mar=c(5,6,4,1)+.1)

plot(xax,  pow2.maf01,type="b", ylim = c(0,0.5), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.1", col = "blue",cex=3,pch = 20,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf01,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf01,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf01,type="b",pch=10,col="goldenrod",lwd=3,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod"),  bty = "n",cex=4)
abline(a=5e-2,b=0,lty=2)


plot(xax,  pow2.maf025,type="b", ylim = c(0,0.5), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.25", col = "blue",cex=3,pch = 20,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf025,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf025,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf025,type="b",pch=10,col="goldenrod",lwd=3,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod"),  bty = "n",cex=4)
abline(a=5e-2,b=0,lty=2)

plot(xax,  pow2.maf04,type="b", ylim = c(0,0.5), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.4", col = "blue",pch = 20,cex=3,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf04,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf04,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf04,type="b",pch=10,col="goldenrod",lwd=3,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod"),  bty = "n",cex=4)
abline(a=5e-2,b=0,lty=2)

plot(xax,  pow2.maf05,type="b", ylim = c(0,0.5), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.5", col = "blue",pch = 20,cex=3,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf05,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf05,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf05,type="b",pch=10,col="goldenrod",lwd=2,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod"),  bty = "n",cex=4)
abline(a=5e-2,b=0,lty=2)

dev.off()








## Power fuer alpha 5e-8 with covariates

load("./results/0.1_power5e8cov.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-8
nsim <- 10000
for (k in 1:11) {
  pow <- sapply(1:6, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
pow2.maf01 <- pow2
pow3.maf01 <- pow3
pow4.maf01 <- pow4
powcat.maf01 <- powcat

load("./results/0.25_power5e8cov.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-8
for (k in 1:11) {
  pow <- sapply(1:6, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
pow2.maf025 <- pow2
pow3.maf025 <- pow3
pow4.maf025 <- pow4
powcat.maf025 <- powcat

load("./results/0.4_power5e8cov.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-8
for (k in 1:11) {
  pow <- sapply(1:6, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
pow2.maf04 <- pow2
pow3.maf04 <- pow3
pow4.maf04 <- pow4
powcat.maf04 <- powcat


load("./results/0.5_power5e8cov.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-8
for (k in 1:11) {
  pow <- sapply(1:6, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
xax <- 0.1*(0:10)
pow2.maf05 <- pow2
pow3.maf05 <- pow3
pow4.maf05 <- pow4
powcat.maf05 <- powcat




xax <- 0.1*(0:10)
png("./figures/power5e8_cov.png",width=2400/75*240,height=1200/75*240*2.2, res=300)
par(mfrow= c(2,2))
par(mar=c(5,6,4,1)+.1)

plot(xax,  pow2.maf01,type="b", ylim = c(0,0.5), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.1", col = "blue",cex=3,pch = 20,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf01,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf01,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf01,type="b",pch=10,col="goldenrod",lwd=3,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod"),  bty = "n",cex=4)
abline(a=5e-8,b=0,lty=2)


plot(xax,  pow2.maf025,type="b", ylim = c(0,0.5), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.25", col = "blue",cex=3,pch = 20,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf025,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf025,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf025,type="b",pch=10,col="goldenrod",lwd=3,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod"),  bty = "n",cex=4)
abline(a=5e-8,b=0,lty=2)

plot(xax,  pow2.maf04,type="b", ylim = c(0,0.5), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.4", col = "blue",pch = 20,cex=3,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf04,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf04,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf04,type="b",pch=10,col="goldenrod",lwd=3,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod"),  bty = "n",cex=4)
abline(a=5e-8,b=0,lty=2)

plot(xax,  pow2.maf05,type="b", ylim = c(0,0.5), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.5", col = "blue",pch = 20,cex=3,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf05,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf05,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf05,type="b",pch=10,col="goldenrod",lwd=2,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod"),  bty = "n",cex=4)
abline(a=5e-8,b=0,lty=2)

dev.off()




## Power fuer alpha 0.05 without covariates




load("./results/0.1_power5e2nocov.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-2
nsim <- 100000
for (k in 1:11) {
  pow <- sapply(1:7, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]; powmax[k] <- pow[7]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
pow2.maf01 <- pow2
pow3.maf01 <- pow3
pow4.maf01 <- pow4
powcat.maf01 <- powcat
powmax.maf01 <- powmax

load("./results/0.25_power5e2nocov.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-2
for (k in 1:11) {
  pow <- sapply(1:7, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]; powmax[k] <- pow[7]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
pow2.maf025 <- pow2
pow3.maf025 <- pow3
pow4.maf025 <- pow4
powcat.maf025 <- powcat
powmax.maf025 <- powmax

load("./results/0.4_power5e2nocov.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-2
for (k in 1:11) {
  pow <- sapply(1:7, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]; powmax[k] <- pow[7]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
pow2.maf04 <- pow2
pow3.maf04 <- pow3
pow4.maf04 <- pow4
powcat.maf04 <- powcat
powmax.maf04 <- powmax


load("./results/0.5_power5e2nocov.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-2
for (k in 1:11) {
  pow <- sapply(1:7, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]; powmax[k] <- pow[7]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
xax <- 0.1*(0:10)
pow2.maf05 <- pow2
pow3.maf05 <- pow3
pow4.maf05 <- pow4
powcat.maf05 <- powcat
powmax.maf05 <- powmax




xax <- 0.1*(0:10)
png("./figures/power005_nocov.png",width=2400/75*240,height=1200/75*240*2.2, res=300)
par(mfrow= c(2,2))
par(mar=c(5,6,4,1)+.1)

plot(xax,  pow2.maf01,type="b", ylim = c(0,0.5), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.1", col = "blue",cex=3,pch = 20,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf01,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf01,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf01,type="b",pch=10,col="goldenrod",lwd=3,cex=3, lty=3)
points(xax, powmax.maf01,type="b",pch=8,col="purple",lwd=3,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)", "nmax3"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod", "purple"),  bty = "n",cex=4)
abline(a=5e-2,b=0,lty=2)


plot(xax,  pow2.maf025,type="b", ylim = c(0,0.5), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.25", col = "blue",cex=3,pch = 20,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf025,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf025,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf025,type="b",pch=10,col="goldenrod",lwd=3,cex=3, lty=3)
points(xax, powmax.maf025,type="b",pch=8,col="purple",lwd=3,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)", "nmax3"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod", "purple"),  bty = "n",cex=4)
abline(a=5e-2,b=0,lty=2)

plot(xax,  pow2.maf04,type="b", ylim = c(0,0.5), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.4", col = "blue",pch = 20,cex=3,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf04,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf04,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf04,type="b",pch=10,col="goldenrod",lwd=3,cex=3, lty=3)
points(xax, powmax.maf04,type="b",pch=8,col="purple",lwd=3,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)", "nmax3"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod", "purple"),  bty = "n",cex=4)
abline(a=5e-2,b=0,lty=2)

plot(xax,  pow2.maf05,type="b", ylim = c(0,0.5), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.5", col = "blue",pch = 20,cex=3,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf05,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf05,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf05,type="b",pch=10,col="goldenrod",lwd=2,cex=3, lty=3)
points(xax, powmax.maf05,type="b",pch=8,col="purple",lwd=3,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)", "nmax3"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod", "purple"),  bty = "n",cex=4)
abline(a=5e-2,b=0,lty=2)

dev.off()








## Power fuer alpha 5e-8 without covariates

load("./results/0.1_power5e8nocov.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-8
nsim <- 10000
for (k in 1:11) {
  pow <- sapply(1:7, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]; powmax[k] <- pow[7]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
pow2.maf01 <- pow2
pow3.maf01 <- pow3
pow4.maf01 <- pow4
powcat.maf01 <- powcat
powmax.maf01 <- powmax

load("./results/0.25_power5e8nocov.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-8
for (k in 1:11) {
  pow <- sapply(1:7, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]; powmax[k] <- pow[7]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
pow2.maf025 <- pow2
pow3.maf025 <- pow3
pow4.maf025 <- pow4
powcat.maf025 <- powcat
powmax.maf025 <- powmax

load("./results/0.4_power5e8nocov.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-8
for (k in 1:11) {
  pow <- sapply(1:7, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]; powmax[k] <- pow[7]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
pow2.maf04 <- pow2
pow3.maf04 <- pow3
pow4.maf04 <- pow4
powcat.maf04 <- powcat
powmax.maf04 <- powmax


load("./results/0.5_power5e8nocov.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-8
for (k in 1:11) {
  pow <- sapply(1:7, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]; powmax[k] <- pow[7]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
xax <- 0.1*(0:10)
pow2.maf05 <- pow2
pow3.maf05 <- pow3
pow4.maf05 <- pow4
powcat.maf05 <- powcat
powmax.maf05 <- powmax




xax <- 0.1*(0:10)
png("./figures/power5e8_nocov.png",width=2400/75*240,height=1200/75*240*2.2, res=300)
par(mfrow= c(2,2))
par(mar=c(5,6,4,1)+.1)

plot(xax,  pow2.maf01,type="b", ylim = c(0,0.5), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.1", col = "blue",cex=3,pch = 20,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf01,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf01,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf01,type="b",pch=10,col="goldenrod",lwd=3,cex=3, lty=3)
points(xax, powmax.maf01,type="b",pch=8,col="purple",lwd=3,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)", "nmax3"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod", "purple"),  bty = "n",cex=4)
abline(a=5e-8,b=0,lty=2)


plot(xax,  pow2.maf025,type="b", ylim = c(0,0.5), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.25", col = "blue",cex=3,pch = 20,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf025,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf025,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf025,type="b",pch=10,col="goldenrod",lwd=3,cex=3, lty=3)
points(xax, powmax.maf025,type="b",pch=8,col="purple",lwd=3,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)", "nmax3"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod", "purple"),  bty = "n",cex=4)
abline(a=5e-8,b=0,lty=2)

plot(xax,  pow2.maf04,type="b", ylim = c(0,0.5), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.4", col = "blue",pch = 20,cex=3,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf04,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf04,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf04,type="b",pch=10,col="goldenrod",lwd=3,cex=3, lty=3)
points(xax, powmax.maf04,type="b",pch=8,col="purple",lwd=3,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)", "nmax3"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod", "purple"),  bty = "n",cex=4)
abline(a=5e-8,b=0,lty=2)

plot(xax,  pow2.maf05,type="b", ylim = c(0,0.5), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.5", col = "blue",pch = 20,cex=3,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf05,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf05,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf05,type="b",pch=10,col="goldenrod",lwd=2,cex=3, lty=3)
points(xax, powmax.maf05,type="b",pch=8,col="purple",lwd=3,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)", "nmax3"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod", "purple"),  bty = "n",cex=4)
abline(a=5e-8,b=0,lty=2)

dev.off()








## Power fuer alpha 5e-8 without covariates, strong effect (beta = 1.5)

load("./results/0.1_power5e8nocovbeta2.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-8
nsim <- 10000
for (k in 1:11) {
  pow <- sapply(1:7, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]; powmax[k] <- pow[7]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
pow2.maf01 <- pow2
pow3.maf01 <- pow3
pow4.maf01 <- pow4
powcat.maf01 <- powcat
powmax.maf01 <- powmax

load("./results/0.25_power5e8nocovbeta2.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-8
for (k in 1:11) {
  pow <- sapply(1:7, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]; powmax[k] <- pow[7]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
pow2.maf025 <- pow2
pow3.maf025 <- pow3
pow4.maf025 <- pow4
powcat.maf025 <- powcat
powmax.maf025 <- powmax

load("./results/0.4_power5e8nocovbeta2.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-8
for (k in 1:11) {
  pow <- sapply(1:7, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]; powmax[k] <- pow[7]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
pow2.maf04 <- pow2
pow3.maf04 <- pow3
pow4.maf04 <- pow4
powcat.maf04 <- powcat
powmax.maf04 <- powmax


load("./results/0.5_power5e8nocovbeta2.Rdata")

pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-8
for (k in 1:11) {
  pow <- sapply(1:7, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]; powmax[k] <- pow[7]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
xax <- 0.1*(0:10)
pow2.maf05 <- pow2
pow3.maf05 <- pow3
pow4.maf05 <- pow4
powcat.maf05 <- powcat
powmax.maf05 <- powmax




xax <- 0.1*(0:10)
png("./figures/power5e8_nocovbeta2.png",width=2400/75*240,height=1200/75*240*2.2, res=300)
par(mfrow= c(2,2))
par(mar=c(5,6,4,1)+.1)

plot(xax,  pow2.maf01,type="b", ylim = c(0,01), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.1", col = "blue",cex=3,pch = 20,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf01,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf01,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf01,type="b",pch=10,col="goldenrod",lwd=3,cex=3, lty=3)
points(xax, powmax.maf01,type="b",pch=8,col="purple",lwd=3,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)", "nmax3"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod", "purple"),  bty = "n",cex=4)
abline(a=5e-8,b=0,lty=2)


plot(xax,  pow2.maf025,type="b", ylim = c(0,1), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.25", col = "blue",cex=3,pch = 20,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf025,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf025,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf025,type="b",pch=10,col="goldenrod",lwd=3,cex=3, lty=3)
points(xax, powmax.maf025,type="b",pch=8,col="purple",lwd=3,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)", "nmax3"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod", "purple"),  bty = "n",cex=4)
abline(a=5e-8,b=0,lty=2)

plot(xax,  pow2.maf04,type="b", ylim = c(0,1), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.4", col = "blue",pch = 20,cex=3,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf04,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf04,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf04,type="b",pch=10,col="goldenrod",lwd=3,cex=3, lty=3)
points(xax, powmax.maf04,type="b",pch=8,col="purple",lwd=3,cex=3, lty=3)
legend('bottomright', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)", "nmax3"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod", "purple"),  bty = "n",cex=4)
abline(a=5e-8,b=0,lty=2)

plot(xax,  pow2.maf05,type="b", ylim = c(0,1), xlab ="Heterozygous effect (h)", ylab = "Power", main = "MAF 0.5", col = "blue",pch = 20,cex=3,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.maf05,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.maf05,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.maf05,type="b",pch=10,col="goldenrod",lwd=2,cex=3, lty=3)
points(xax, powmax.maf05,type="b",pch=8,col="purple",lwd=3,cex=3, lty=3)
legend('bottomright', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)", "nmax3"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod", "purple"),  bty = "n",cex=4)
abline(a=5e-8,b=0,lty=2)

dev.off()



## raresnps


load("./results/0.01_power5e8rare.RData")
pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-8
for (k in 1:11) {
  pow <- sapply(1:7, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]; powmax[k] <- pow[7]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
pow2.01 <- pow2
pow3.01<- pow3
pow4.01 <- pow4
powcat.01 <- powcat
powmax.01 <- powmax


load("./results/0.05_power5e8rare.RData")
pow0 <- pow1 <- pow2 <- pow3 <- pow4 <- powcat <- powmax <- powrec <-  rep(NA, 11)
siglev <- 5e-8
for (k in 1:11) {
  pow <- sapply(1:7, function(j) mean(unlist(lapply(pvalues[[k]], `[[`, j)) < siglev, na.rm = TRUE))
  pow0[k] <- pow[1]; pow1[k] <- pow[2]; pow2[k] <- pow[3]
  pow3[k] <- pow[4]; pow4[k] <- pow[5]; powcat[k] <- pow[6]; powmax[k] <- pow[7]
  #powcat[k] <- length(which(pvalues_mat[,7] < siglev))/ nsim
  #powrec[k] <- length(which(pvalues_mat[,8] < siglev ))/ nsim
}
pow2.05 <- pow2
pow3.05 <- pow3
pow4.05 <- pow4
powcat.05 <- powcat
powmax.05 <- powmax




xax <- 0.1*(0:10)
png("rare.png",width=2400/75*240,height=1200/75*240, res=300)
par(mfrow= c(1,2))
par(mar=c(5,6,4,1)+.1)

plot(xax,  pow2.05,type="b", ylim = c(0,0.5), xlab ="Heterozygous effect (h)", ylab = "Power", main = "n= 6,000, MAF = 0.05", col = "blue",pch = 20,cex=3,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.05,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.05,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.05,type="b",pch=10,col="goldenrod",lwd=2,cex=3, lty=3)
points(xax, powmax.05,type="b",pch=8,col="purple",lwd=3,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)", "nmax3"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod","purple"),  bty = "n",cex=4)
abline(a=5e-2,b=0,lty=2)

plot(xax,  pow2.01,type="b", ylim = c(0,0.5), xlab ="Heterozygous effect (h)", ylab = "Power", main = "n = 30,000, MAF = 0.01", col = "blue",pch = 20,cex=3,cex.lab=3, cex.axis=3, cex.main=3, cex.sub=3,lwd=3)
points(xax, pow3.01,type="b",pch=15,col="red",lwd=3,cex=3, lty=2)
points(xax, pow4.01,type="b",pch=17,col="black",lwd=3,cex=3, lty=3)
points(xax, powcat.01,type="b",pch=10,col="goldenrod",lwd=3,cex=3, lty=3)
points(xax, powmax.01,type="b",pch=8,col="purple",lwd=3,cex=3, lty=3)
legend('topleft', legend=c('b=2', 'b=3', 'add. (b=4)', "categorical (ANOVA)", "nmax3"), 
       pch = c(20,15,17,10,8), col = c("blue", 'red' ,"black", "goldenrod","purple"),  bty = "n",cex=4)
abline(a=5e-2,b=0,lty=2)



dev.off()

