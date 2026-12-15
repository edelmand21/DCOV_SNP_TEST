rm(list=ls())

ph<-read.table("../pheno/pheno_matrix.txt",header=T,sep="")

y<-log10(ph$Ggt_Units_L)
names(y)<-row.names(ph)
y<-y[!is.na(y)]
export<-cbind(names(y),names(y),unname(y))
head(export)

write.table(export,"../pheno/log10_ggt_covar.txt",sep="\t",
            row.names=F, col.names=F, quote=F)

sx<-ph$Sex
table(sx)
length(sx)==2407 # TRUE
names(sx)<-row.names(ph)
export.sx<-cbind(names(sx),names(sx),unname(sx))
head(export.sx)

write.table(export.sx,"../pheno/sex_covar.txt",sep="\t",
            row.names=F, col.names=F, quote=F)


sx<-ph$Sex
table(sx)
length(sx)==2407 # TRUE
names(sx)<-row.names(ph)
export.sx<-cbind(names(sx),names(sx),unname(sx))
head(export.sx)

write.table(export.sx,"../pheno/sex_covar.txt",sep="\t",
            row.names=F, col.names=F, quote=F)


pca<-read.table("pca.eigenvec",header=T,sep="")
head(pca)
age<-ph$Age
table(age)
names(age)<-row.names(ph)
length(age) # 2407
nrow(pca) # 2232
all(pca[,1]%in%names(age)) # TRUE
age<-age[match(pca[,1],names(age))]
table(age)
length(age)==2232 # TRUE
head(age)
expo<-cbind(pca,age)
head(expo)

write.table(expo,"../pheno/pca_age_covar.txt",sep="\t",
            row.names=F, col.names=T, quote=F)
