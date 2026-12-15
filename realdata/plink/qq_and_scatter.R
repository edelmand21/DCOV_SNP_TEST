rm(list=ls())

require(data.table) # fread
require(qqman) # qq

chrs<-matrix(c(rep(0,9),1:9),ncol=2)
( chrs<-apply(chrs,1,paste,collapse="") )
( chrs<-c(chrs,10:22) )

brange<-1:4
for(bb in brange){
  pv<-numeric(0)
  for(i in chrs){
    ff<-paste("pv_agesx/pv_ggt_chr",i,"_b",bb,
              "_agesx.txt",sep="")
    pp<-as.matrix(fread(ff))
    cat("Reading for chr",i,"and b =",bb,"\n")
    pv<-c( pv, as.numeric(pp[,2]) )
    #pv[is.na(pv)]<-1 # I do not want NA's for plotting, etc.
  }
  cat("Plotting for b =",bb," (up to 2 min)\n")
  tit<-paste("DC test for log-GGT with b=",bb,sep="")
  tit<-paste(tit,",\n correcting for Sex and Age",sep="")
  # fm<-paste("qqplot_ggt_b",bb,"_agesx.png",sep="")
  # png(fm,
  #     bg="transparent",type="windows",width=1100,height=900)
  fm<-paste("qqplot_ggt_b",bb,"_agesx.pdf",sep="")
  pdf(fm,width=7,height=7/1.12)
    qq(pv,main=tit)
  dev.off()
}


pv4<-numeric(0)
for(i in chrs){
  ff<-paste("pv_agesx/pv_ggt_chr",i,"_b4_agesx.txt",sep="")
  pp<-as.matrix(fread(ff))
  cat("Reading for chr",i,"and b =",bb,"\n")
  pv4<-c( pv4, as.numeric(pp[,2]) )
  #pv[is.na(pv)]<-1 # I do not want NA's for plotting, etc.
}

ii<-pv4<1e-5

for(bb in 1:4){
  pv<-numeric(0)
  for(i in chrs){
    ff<-paste("pv_agesx/pv_ggt_chr",i,"_b",bb,
              "_agesx.txt",sep="")
    pp<-as.matrix(fread(ff))
    cat("Reading for chr",i,"and b =",bb,"\n")
    pv<-c( pv, as.numeric(pp[,2]) )
    #pv[is.na(pv)]<-1 # I do not want NA's for plotting, etc.
  }
  cat("Plotting for b =",bb,"\n")
  # fm<-paste("qqplot_ggt_b",bb,"_agesx.png",sep="")
  # png(fm,
  #     bg="transparent",type="windows",width=1100,height=900)
  fm<-paste("scatterplot_ggt_b",bb,"_agesx.pdf",sep="")
  tit<-paste("DC test for log-GGT with b=",bb," versus b=4",sep="")
  tit<-paste(tit,",\n correcting for Sex and Age",sep="")
  pdf(fm,width=7,height=7)
    plot(-log10(pv4[ii]),-log10(pv[ii]),xlab="b=4",ylab=paste("b=",bb,sep=""),
         pch=16,main=tit)
    abline(0,1,lwd=2)
  dev.off()
}
