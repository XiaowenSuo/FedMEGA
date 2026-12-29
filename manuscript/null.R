.fm_release_root <- normalizePath(".")
for(f in c("step2","step3_common","step3_masked","enable_step3_parallel","alignment","fit"))source(paste0(f,".R"))
write_t <- function(x,p)write.table(x,p,sep="\t",row.names=FALSE,quote=FALSE)
panels <- c("6k5w","15w20w")
traits <- c("binary","quantitative")
sites <- c("N","M","S")
seed_for <- function(sc,tr,i) 11200000L+match(sc,panels)*10000L+match(tr,traits)*1000L+i
design <- function(d){
 X <- do.call(rbind,d$X)
 stopifnot(ncol(X)==7,qr(X)$rank==7,all(is.finite(X)),all(X[,1]==1))
 z <- as.numeric(scale(X%*%c(0,.3,rep(.2,5))))*sqrt(.1)
 a <- uniroot(function(t)mean(plogis(t+z))-.3,c(-50,50),tol=1e-12)$root
 list(X=d$X,G=d$geno,z=z,prob=plogis(a+z),alpha=a)
}
load_panel <- function(sc,base){
 j <- match(sc,panels)
 z <- read.delim(file.path(base,paste0(sc,"_h2_03_run_001"),"inputs.tsv"),colClasses="character",quote="",comment.char="")
 stopifnot(nrow(z)==3,setequal(z$site,sites))
 z <- z[match(sites,z$site),]
 dat <- fm_read_aligned_binary(setNames(z$input,sites),setNames(z$bed,sites),"pheno",c("Gender",paste0("PC",1:5)),"IID","FID")
 dat$y <- NULL
 stopifnot(sum(vapply(dat$X,nrow,integer(1)))==c(6000,15000)[j],ncol(dat$geno[[1]])==c(50000,200000)[j])
 design(dat)
}
thresholds <- function(m)c(a05=.05,a01=.01,a001=.001,a0001=.0001,a1e5=1e-5,bonf=.05/m,gw=5e-8)
measure <- function(lp){
 m <- length(lp)
 stopifnot(all(is.finite(lp)),all(lp>=0))
 cut <- thresholds(m)
 counts <- vapply(cut,function(a)sum(lp> -log10(a)),integer(1))
 chi <- qchisq(-lp*log(10),1,lower.tail=FALSE,log.p=TRUE)
 rank <- unique(c(1:min(100,m),round(exp(seq(0,log(m),length.out=500)))))
 list(stats=data.frame(lambda=median(chi)/qchisq(.5,1),max_logP=max(lp),as.list(counts)),
 qq=data.frame(rank=rank,expected=-log10(ppoints(m)[rank]),observed=sort(lp,decreasing=TRUE)[rank]))
}
scan_one <- function(d,sc,tr,i,cpp=TRUE){
 seed <- seed_for(sc,tr,i)
 set.seed(seed)
 n <- length(d$z); m <- ncol(d$G[[1]])
 binary <- tr=="binary"
 y <- if(binary)rbinom(n,1,d$prob) else d$z+rnorm(n,sd=sqrt(.9))
 Y <- split(y,factor(rep(sites,vapply(d$X,nrow,integer(1))),levels=sites))
 stopifnot(identical(names(Y),names(d$X)),length(y)==sum(lengths(Y)))
 t <- proc.time()
 tau <- score <- ratio <- NA_real_
 if(binary){
  fit0 <- fm_fit_binary_null(d$X,Y,backend=if(cpp)"cpp" else "R")
  tau <- fit0$theta[2]; score <- fit0$final_score
  stopifnot(fit0$converged,is.finite(tau),tau>=0,if(tau==0)score<=0 else abs(score)<1e-7)
  f <- fm_step3_masked(fit0,d$G,backend=if(cpp)"cpp" else "R",block_size=2048L,q_tol=1e-6,n_calibration=30L,seed=2025)
  stopifnot(all(f$status=="OK"),all(is.finite(f$var)&f$var>0))
  ratio <- attr(f,"varRatio_null")
  lp <- -pchisq(f$T^2/f$var,1,lower.tail=FALSE,log.p=TRUE)/log(10)
 }else{
  clients <- setNames(lapply(sites,function(s)list(x=d$X[[s]],g=d$G[[s]],y=Y[[s]])),sites)
  f <- fit(clients,TRUE,block=256L,cpp=cpp)
  lp <- f$logP
 }
 tm <- proc.time()-t
 stopifnot(length(lp)==m)
 a <- measure(lp)
 a$stats <- data.frame(panel=sc,trait=tr,run=i,seed=seed,N=n,M=m,mean_y=mean(y),sd_y=sd(y),tau=tau,score=score,ratio=ratio,wall_s=unname(tm[3]),cpu_s=sum(tm[1:2]),a$stats)
 a
}
compile <- function(){
 fm_enable_step3_parallel(8L)
 assign("fm_parallel_local",environment(fm_step3_cross_cpp)$env$fm_parallel_local,.GlobalEnv)
}
worker <- function(out,lane){
 compile()
 base <- readLines(file.path(out,"source.txt"),n=1)
 for(sc in panels){
  d <- load_panel(sc,base)
  for(i in seq(lane,100L,by=4L))for(tr in traits){
   key <- sprintf("%s_%s_%03d",sc,tr,i)
   path <- file.path(out,"runs",paste0(key,".rds"))
   if(file.exists(path))next
   cat(format(Sys.time()),"START",key,"\n")
   a <- scan_one(d,sc,tr,i)
   saveRDS(a,paste0(path,".tmp"))
   stopifnot(file.rename(paste0(path,".tmp"),path))
   cat(format(Sys.time()),"DONE",key,"lambda",a$stats$lambda,"bonf",a$stats$bonf,"\n")
   gc()
  }
  rm(d);gc()
 }
}
if(sys.nframe()==0){
 a <- commandArgs(TRUE)
 worker(a[1],as.integer(a[2]))
}
