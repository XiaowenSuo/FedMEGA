# Run on the analysis host. Reads summary statistics only.
compare <- function(full,base,out,M=296769L,N=97007L,nflip=801L){
 stopifnot(file.exists(file.path(full,"COMPLETED")),dir.exists(out),
           !length(list.files(out,all.files=TRUE,no..=TRUE)))
 save_tab <- function(d,name) write.table(d,file.path(out,name),sep="\t",row.names=FALSE,quote=FALSE)
 b <- read.table(file.path(base,"allN.bim"),colClasses="character",quote="",comment.char="")
 names(b) <- c("CHR","SNP","CM","POS","A1","A2")
 g <- read.table(file.path(base,"gctabinary.fastGWA"),header=TRUE,quote="",comment.char="",
                 colClasses=c(CHR="character",SNP="character",A1="character",A2="character"))
 f <- readRDS(file.path(full,"association_masked.rds"))
 stopifnot(all(c("SNP","T","var","status","pval")%in%names(f)),
           all(c("CHR","SNP","POS","A1","A2","T","SE_T","P","P_noSPA","CONVERGE","N")%in%names(g)))
 for(x in list(b,g,f)) stopifnot(nrow(x)==M,!anyNA(x$SNP),!anyDuplicated(x$SNP),setequal(b$SNP,x$SNP))
 f <- f[match(b$SNP,f$SNP),];g <- g[match(b$SNP,g$SNP),]
 same <- b$A1==g$A1 & b$A2==g$A2
 flip <- b$A1==g$A2 & b$A2==g$A1
 stopifnot(all(xor(same,flip)),sum(flip)==nflip,all(b$CHR==g$CHR),all(as.numeric(b$POS)==g$POS),
   all(g$N==N),all(g$CONVERGE==1),all(f$status=="OK"),all(is.finite(f$T)),all(is.finite(g$T)),
   all(is.finite(f$var)&f$var>0),all(is.finite(g$SE_T)&g$SE_T>0),
   all(is.finite(f$pval)&f$pval>=0&f$pval<=1))
 for(p in list(g$P,g$P_noSPA)) stopifnot(all(is.finite(p)&p>0&p<=1))
 # BEDMatrix counts BIM A1. Express Fed scores on GCTA A1.
 tf <- ifelse(flip,-f$T,f$T)
 z <- tf/sqrt(f$var)
 lp <- pchisq(z^2,1,lower.tail=FALSE,log.p=TRUE)
 stopifnot(all(is.finite(lp)),all(abs(exp(lp)-f$pval)<1e-10))
 L <- cbind(FedMEGA=-lp/log(10),GCTA_noSPA=-log10(g$P_noSPA),GCTA_P=-log10(g$P))
 summary <- data.frame(N=N,M=M,same=sum(same),flipped=sum(flip),fed_zero=sum(f$pval==0),
   r_T_aligned=cor(tf,g$T),r_variance=cor(f$var,g$SE_T^2),r_Z_aligned=cor(z,g$T/g$SE_T),
   r_logP_noSPA=cor(L[,1],L[,2]),r_logP_P=cor(L[,1],L[,3]))
 print(summary);save_tab(summary,"agreement.tsv")
 counts <- list()
 for(j in 2:3) for(a in unique(c(5e-8,.05/M,1.68e-7))){
  s <- L[,1]> -log10(a);t <- L[,j]> -log10(a)
  counts[[length(counts)+1]] <- data.frame(reference=colnames(L)[j],threshold=a,
     fed=sum(s),gcta=sum(t),shared=sum(s&t),fed_only=sum(s&!t),gcta_only=sum(!s&t),
     recovery=if(any(t))sum(s&t)/sum(t) else NA_real_)
 }
 counts <- do.call(rbind,counts);print(counts,digits=9);save_tab(counts,"discoveries.tsv")
 d <- data.frame(SNP=b$SNP,CHR=b$CHR,POS=g$POS,A1=g$A1,A2=g$A2,flip=flip,
    T_fed_aligned=tf,T_gcta=g$T,V_fed=f$var,V_gcta=g$SE_T^2,V_ratio=f$var/g$SE_T^2,
    P_fed=f$pval,P_noSPA=g$P_noSPA,P_gcta=g$P,neglog10_fed=L[,1],delta=L[,1]-L[,2])
 save_tab(d[order(-abs(d$delta))[seq_len(min(M,100))],],"top100_discrepancies.tsv")
 save_tab(d[apply(L,1,max)> -log10(max(.05/M,1.68e-7,5e-8)),],"significant_union.tsv")
 pdf(file.path(out,"UKB_comparison.pdf"),width=10,height=7)
 par(mfrow=c(2,2),mar=c(4,4,3,1))
 for(j in 2:3){
   lim <- range(0,L[,c(1,j)])
   plot(L[,j],L[,1],pch=16,cex=.3,col="#135F8150",xlim=lim,ylim=lim,
     xlab=paste(colnames(L)[j],"-log10(P)"),ylab="FedMEGA -log10(P)",main="Matched SNPs")
   abline(0,1,col="firebrick",lty=2)
 }
 expected <- -log10(ppoints(M))
 for(j in 2:3){
   plot(expected,sort(L[,j],decreasing=TRUE),type="l",lwd=2,col="#C55722",
        ylim=range(0,L[,c(1,j)]),xlab="Expected -log10(P)",ylab="Observed -log10(P)",main="All variants")
   lines(expected,sort(L[,1],decreasing=TRUE),col="#135F81",lwd=1.5)
   abline(0,1,lty=2);legend("topleft",c("FedMEGA",colnames(L)[j]),col=c("#135F81","#C55722"),lty=1,bty="n")
 }
 par(mfrow=c(3,1),mar=c(3,4,2,1))
 ch <- as.integer(sub("^chr","",b$CHR))
 if(!anyNA(ch)){
   ix <- order(ch,g$POS);runs <- rle(ch[ix])
   for(j in 1:3){
    plot(seq_len(M),L[ix,j],pch=16,col=c("#135F81","#69AEB5")[1+ch[ix]%%2],cex=.35,
         xaxt="n",ylab="-log10(P)",xlab="",main=colnames(L)[j],ylim=range(0,L))
    axis(1,at=cumsum(runs$lengths)-(runs$lengths-1)/2,labels=runs$values,cex.axis=.8)
    abline(h=-log10(c(5e-8,.05/M)),lty=c(2,3),col=c("firebrick","gray35"))
   }
 }
 dev.off()
 writeLines("Summary-statistic comparison only. Individual GCTA inputs unverified.",file.path(out,"COMPLETED"))
}
if(sys.nframe()==0L){
 a <- commandArgs(TRUE)
 stopifnot(length(a)==3L)
 compare(a[1],a[2],a[3])
}
