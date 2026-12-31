source("simulations/global_null/run.R")
report <- function(a,dest,B=100L){
 x <- do.call(rbind,lapply(a,"[[","stats"))
 stopifnot(nrow(x)==4*B,!anyDuplicated(x$seed),all(is.finite(x$lambda)),all(x$seed==seed_for(x$panel,x$trait,x$run)))
 write_t(x,file.path(dest,"replicates.tsv"))
 tabs <- list(); curves <- list(); sums <- list()
 for(sc in panels)for(tr in traits){
  id <- paste(sc,tr)
  ix <- which(x$panel==sc&x$trait==tr);v <- x[ix,]
  m <- unique(v$M)
  stopifnot(length(m)==1,length(ix)==B,setequal(v$run,seq_len(B)))
  cuts <- thresholds(m)
  tabs[[id]] <- do.call(rbind,lapply(names(cuts),function(k){
   h <- v[[k]]; r <- h/m; j <- sum(h>0); ci <- binom.test(j,B)$conf.int
   data.frame(panel=sc,trait=tr,threshold=k,alpha=unname(cuts[k]),reps=B,tests=B*m,
    expected_hits=B*m*unname(cuts[k]),observed_hits=sum(h),rate=mean(r),mcse=sd(r)/sqrt(B),
    any_hit_reps=j,FWER=j/B,FWER_lower=ci[1],FWER_upper=ci[2])
  }))
  sums[[id]] <- data.frame(panel=sc,trait=tr,reps=B,M=m,lambda_median=median(v$lambda),lambda_q025=unname(quantile(v$lambda,.025)),lambda_q975=unname(quantile(v$lambda,.975)),mean_y=mean(v$mean_y),tau_zero=if(tr=="binary")sum(v$tau==0) else NA,median_s=median(v$wall_s))
  e <- a[[ix[1]]]$qq
  mat <- sapply(a[ix],function(b){stopifnot(identical(e$rank,b$qq$rank));b$qq$observed})
  curves[[id]] <- data.frame(panel=sc,trait=tr,rank=e$rank,expected=e$expected,med=apply(mat,1,median),lo=apply(mat,1,quantile,.025),hi=apply(mat,1,quantile,.975))
 }
 write_t(do.call(rbind,tabs),file.path(dest,"type1.tsv"))
 write_t(do.call(rbind,sums),file.path(dest,"calibration.tsv"))
 write_t(do.call(rbind,curves),file.path(dest,"qq.tsv"))
 pdf(file.path(dest,"null_QQ.pdf"),width=9,height=8,useDingbats=FALSE)
 par(mfrow=c(2,2),mar=c(4.3,4.3,3.3,1),oma=c(1.5,0,1,0),bty="n",las=1)
 maxv <- ceiling(max(sapply(curves,function(q)max(q$hi,q$expected))))
 for(q in curves){
  n <- if(q$panel[1]=="6k5w")"6,000 / 50,000" else "15,000 / 200,000"
  plot(q$expected,q$med,type="n",xlim=c(0,maxv),ylim=c(0,maxv),main=paste(n,q$trait[1]),xlab="Expected -log10(P)",ylab="Observed -log10(P)")
  polygon(c(q$expected,rev(q$expected)),c(q$lo,rev(q$hi)),col="#D2E9E9",border=NA)
  abline(0,1,lty=2,col="#A4431C")
  lines(q$expected,q$med,col="#006B69",lwd=2)
 }
 mtext(paste("Median and pointwise 2.5th to 97.5th percentiles across",B,"replicates per panel. Dashed line shows equality."),1,outer=TRUE,cex=.85)
 dev.off()
}
if(sys.nframe()==0){
 out <- commandArgs(TRUE)[1]
 f <- list.files(file.path(out,"runs"),pattern="[.]rds$",full.names=TRUE)
 a <- lapply(f,readRDS)
 for(z in a){v=z$stats;stopifnot(if(v$panel=="6k5w")v$N==6000&&v$M==50000 else v$N==15000&&v$M==200000)}
 report(a,file.path(out,"report"))
}
