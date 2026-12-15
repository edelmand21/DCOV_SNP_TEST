rm(list=ls())
D<-read.delim("pht004291_Subject_Phenotypes.txt",
              comment.char = "#")
dim(D) # 2407 x 58

# We are mainly interested in AST, ALT and GGT
colnames(D)
HEM<-as.matrix(D[,c(19:21,6:5)])
rownames(HEM)<-D[,2]
head(HEM)
write.table(HEM,"pheno_matrix.txt",quote=F)

attach(D)
View(matrix(colnames(D),ncol=1))

nrow(D) # 2407

## Sociodemography:
summary(Age) # integers 19 - 28; no NA's
  # Age / years
table(Sex) # 998 1's and 1409 2's; no NA's
table(Birth_place) # 2407 x "Ireland"
  # Country of birth, which is constant by design
table(Race) # 2407 x "Caucasian"
 # Ethnicity, which is constant by design

## Metabolites and nutrients
summary(Ast_Units_L) # 9 - 192 with 80 NA's
 # AST enzyme, in units/L
 # aspartate aminotransferase
summary(Alt_Units_L) # 3 - 170 with 76 NA's
  # ALT enzyme, in units/L
  # alanine aminotransferase
summary(Ggt_Units_L) # 5 - 158 with 87 NA's
  # GGT enzyme, in units/L
  # gamma-glutamyltransferase
png("Hist_GGT_new.png",
    bg="transparent",type="windows",width=1477,height=807)
  par(mfrow=c(1,2))
    GGT<-Ggt_Units_L
    GGT<-GGT[!is.na(GGT)]
    hist(GGT, xlab=expression(GGT),
         main= expression(paste("Histogram of ", GGT ))
    )
    hist(log10(GGT), xlab=expression(log[10](GGT)),
         main= expression(paste("Histogram of ", log[10](GGT) ))
         )
  par(mfrow=c(1,1))
dev.off()

write.table(D[,c(5:6,21)],"ggt_age_sx.txt",quote=F,
            row.names=F)

ASG<-read.table("ggt_age_sx.txt",quote="",header=T)
head(ASG)
SG<-ASG[,2:3]
head(SG)
i<-SG[,1]==1
head(i)
sum(i)==998
ii<-SG[,1]==2
head(ii)
sum(ii)==1409
!any(i&ii) # TRUE
all(i|ii)  # TRUE

head(SG)

# Males:
GM<-SG[i,2]
head(GM)
length(GM) # 998
summary(GM)

#
GF<-SG[ii,2]
head(GF)
length(GF) # 1409
summary(GF)
