rm(list=ls())

require(data.table)

G<-character(0)

for(f in dir("./gws")){
  file<-paste("gws/",f,sep="")
  g<-as.data.frame(fread(file,skip=1))
  g<-g[,c(2,3,5)]
  G<-rbind(G,g)
}

nrow(G) # 97
G<-unique(G)
( nrg<-nrow(G) ) # 51
sno<-order(G[,2])
G<-G[sno,]
cho<-order(G[,1])
G[cho,]

chrs<-matrix(c(rep(0,9),1:9),ncol=2)
( chrs<-apply(chrs,1,paste,collapse="") )
( chrs<-c(chrs,10:22) )

ph<-as.matrix(read.table("../pheno/pheno_matrix.txt",
                         header=T,sep="")
)
dim(ph) # 2407    5

Mode <- function(x) { # Statistical mode
  x <- x[!is.na(x)]
  ux <- unique(x)
  return( ux[which.max(tabulate(match(x, ux)))] )
}
fill<-function(v){ # Filler function
  m<-Mode(v)
  v[is.na(v)]<-m
  if(!is.element(m,0:2))cat("ERROR!\n")
  return(v)
}

for(j in 1:nrg){

  snp<-paste(G[j,2:3],collapse="_")
  i<-G[j,1]
  chr<-chrs[i]
  enz="ggt"
  
  fi<-paste("chr_files/trinity_chr",chr,"_012.raw",sep="")
  D<-fread(fi) # 5 seconds
  subj<-drop(as.matrix(D[,1]))
  ls<-length(subj)
  D<-D[,-(1:6)]
  snps<-colnames(D)
  flag<-which(snps==snp)
  length(flag)==1
  x<-D[[flag]]
  
  if(enz=="ast"){
    Y.orig<-ph[,1] # 1:=AST; 2:=ALT; 3:=GGT
  }else if(enz=="alt"){
    Y.orig<-ph[,2] # 1:=AST; 2:=ALT; 3:=GGT
  }else{
    Y.orig<-ph[,3] # 1:=AST; 2:=ALT; 3:=GGT
  }
  Y.orig<-Y.orig[!is.na(Y.orig)]
  samy<-names(Y.orig)
  ly<-length(samy)
  indiv<-intersect(samy,subj)
  li<-length(indiv)
  ii<-subj%in%indiv
  if(length(ii)!=ls|sum(ii)!=li)cat("ii wrong\n")
  x<-x[ii]
  
  if(length(x)!=li)cat("X wrong\n")
  iy<-samy%in%indiv
  if(length(iy)!=ly|sum(iy)!=li)cat("iy wrong\n")
  if(any(Y.orig<=0))cat("Y not positive\n")
  logY<-log10(Y.orig[iy]) # Do not forget the log10!
  
  x<-fill(x)
  table(x)
  
  tit=paste("SNP ",snp,"\n for enzyme ",toupper(enz),sep="")
  fm<-paste("box/bp_",snp,".png")
  cat("Plotting SNP #",j,"out of",nrg,"\n")
  png(fm,bg="transparent",type="windows",width=1477,height=1207)
    boxplot(logY~x,main=tit)
  dev.off()
}
