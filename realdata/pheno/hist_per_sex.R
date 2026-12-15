GF<-GF[!is.na(GF)]
GM<-GM[!is.na(GF)]

png("Hist_GGT_per_sex.png",
    bg="transparent",type="windows",width=1477,height=807)
par(mfrow=c(1,2))
hist(GF, xlab=expression(GGT),
     main= expression(paste("Females"))
)
hist(GM, xlab=expression(GGT),
     main= expression(paste("Males"))
)
par(mfrow=c(1,1))
dev.off()

png("Hist_logGGT_per_sex.png",
    bg="transparent",type="windows",width=1477,height=807)
par(mfrow=c(1,2))
hist(log10(GF), xlab=expression(log[10](GGT)),
     main= expression(paste("Females"))
)
hist(log10(GM), xlab=expression(log[10](GGT)),
     main= expression(paste("Males"))
)
par(mfrow=c(1,1))
dev.off()
