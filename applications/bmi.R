source("R/load.R")
tab <- function(path,header=FALSE)read.table(path,header=header,colClasses="character",comment.char="",check.names=FALSE)
ids <- function(d){
  stopifnot(!anyNA(d[,1:2]))
  k <- paste(d[[1]],d[[2]],sep="/")
  stopifnot(!anyDuplicated(k))
  k
}
num <- function(x){
  a <- as.numeric(x)
  stopifnot(all(is.finite(a)))
  a
}
tsv <- function(d,path)write.table(d,path,sep="\t",row.names=FALSE,quote=FALSE)
sex_column <- function(z,client){
  z <- trimws(z)
  missing <- is.na(z) | tolower(z) %in% c("","na","n/a","nan","null","unknown","-9","-999",".","inf","-inf")
  cat("sex.txt categories",length(unique(z[!missing])),"missing",sum(missing),"\n")
  if(any(missing)) stop("Missing or invalid sex.txt category; no imputation")
  if(length(unique(z))!=2 || length(unique(client))!=2)stop("Expected two categories in both sex fields")
  central_code <- as.integer(z==z[1])
  conflicts <- sum(central_code!=as.integer(client==client[1]))
  cat("Sex partition mismatches",min(conflicts,length(z)-conflicts),"\n")
  if(conflicts>0)stop("sex.txt and client sex are not in one-to-one correspondence")
  central_code
}
run_bmi <- function(base,out,reader,cpp=TRUE,full=FALSE){
  path <- function(x)file.path(base,x)
  covs <- c("sex","age","agesex","age2","sexage2",paste0("V",1:10))
  b <- tab(path("allN.bim"))
  names(b) <- c("CHR","SNP","CM","POS","A1","A2")
  stopifnot(!anyNA(b),!anyDuplicated(b$SNP))
  m <- nrow(b)
  roster <- c("N","M","S")
  sites <- lapply(setNames(roster,roster),function(s){
    pre <- path(paste0("all",s))
    stopifnot(identical(unname(b),unname(tab(paste0(pre,".bim")))))
    fam <- ids(tab(paste0(pre,".fam")))
    d <- tab(path(paste0("input",s,"_bmi.txt")),TRUE)
    cat("Client",s,"rows",nrow(d),"columns",paste(names(d),collapse=" "), "\n")
    stopifnot(all(c("FID","IID","phe",covs)%in%names(d)))
    dk <- ids(d[c("FID","IID")])
    stopifnot(setequal(fam,dk))
    d <- d[match(fam,dk),]
    y <- num(d$phe)
    stopifnot(!any(y %in% c(-9,-999)),length(unique(y))>2)
    x <- cbind(intercept=1,sapply(d[covs],num))
    g <- reader(paste0(pre,".bed"))
    stopifnot(nrow(g)==length(y),ncol(g)==m)
    list(x=x,y=y,g=g,id=fam)
  })
  k <- unlist(lapply(sites,"[[","id"),use.names=FALSE)
  stopifnot(!anyDuplicated(k))
  n <- length(k)
  pool <- function(z)do.call(rbind,lapply(sites,function(d)d[[z]]))
  X <- pool("x")
  Y <- unlist(lapply(sites,"[[","y"),use.names=FALSE)
  cat("N",n,"M",m,"phenotype min mean sd max",min(Y),mean(Y),sd(Y),max(Y),"\n")
  central <- function(name){
    a <- tab(path(name))
    if(toupper(a[1,1]) %in% c("FID","#FID"))a <- a[-1,]
    key <- ids(a)
    stopifnot(setequal(k,key))
    a <- a[match(k,key),-(1:2),drop=FALSE]
    cat(name,"aligned rows",nrow(a),"data columns",ncol(a),"\n")
    if(name=="sex.txt"){
      if(ncol(a)!=1)stop("Expected FID IID and one sex category in sex.txt")
      return(sex_column(a[[1]],X[,"sex"]))
    }
    sapply(seq_along(a),function(i){
      v <- suppressWarnings(as.numeric(a[[i]]))
      if(any(!is.finite(v))) stop(name," column ",i+2," invalid values: ",sum(!is.finite(v)))
      v
    })
  }
  yy <- central("phe_bmi.txt")
  stopifnot(ncol(yy)==1,!any(yy %in% c(-9,-999)))
  err <- max(abs(Y-yy[,1]))
  cat("Pooled phenotype max difference",err,"correlation",cor(Y,yy[,1]),"\n")
  stopifnot(err<=1e-6*max(1,sd(Y)))
  # Select the coding without consulting association results.
  original <- X
  bin <- do.call(rbind,lapply(roster,function(s){
    a <- tab(path(paste0("input",s,"2.txt")),TRUE)
    a[c("FID","IID","sex")]
  }))
  bk <- ids(bin)
  stopifnot(setequal(k,bk))
  sx <- num(bin$sex[match(k,bk)])
  raw <- original[,"sex"]
  vals <- sort(unique(raw))
  cat("Original BMI sex codes:",vals,"\n")
  stopifnot(setequal(sx,c(0,1)),length(vals)==2,!any(vals %in% c(-9,-999)))
  mapped <- as.integer(raw==vals[2])
  if(sum(mapped!=sx)>length(sx)/2) mapped <- 1L-mapped
  cat("Mapping to binary input:",mapped[match(vals,raw)],"\n")
  site <- rep(roster,vapply(sites,function(a)length(a$id),integer(1)))
  counts <- vapply(roster,function(s)sum(site==s & mapped!=sx),integer(1))
  cat("BMI main-effect differences N M S:",counts,"\n")
  stopifnot(all(counts==c(34,18,16)))
  sites <- lapply(sites,function(d){
    d$x[,"sex"] <- sx[match(d$id,k)]
    d
  })
  X <- pool("x")
  stopifnot(all(X[,"sex"]==sx),identical(X[,-2],original[,-2]))
  codes <- central("sex.txt")
  z <- scale(X[,c("age","age2")])
  interactions <- scale(X[,c("agesex","sexage2")])
  resid_max <- max(abs(qr.resid(qr(cbind(1,sx,z,z*sx)),interactions)))
  cat("Interaction max residual",resid_max,"\n")
  stopifnot(resid_max<1e-5)
  tsv(data.frame(site=roster,n=as.integer(table(factor(site,levels=roster))),
                 changed=counts),file.path(out,"sex_alignment.tsv"))
  # Common column scaling computed in the single-host QC pass.
  ctr <- colMeans(X); ctr[1] <- 0
  sc <- apply(X,2,sd); sc[1] <- 1
  stopifnot(all(sc>0))
  transformX <- function(x)sweep(sweep(x,2,ctr),2,sc,"/")
  Xs <- transformX(X)
  stopifnot(qr(Xs)$rank==16,rcond(crossprod(Xs))>1e-10)
  cat("Design rank",qr(Xs)$rank,"condition",kappa(Xs,exact=TRUE),"\n")
  refcov <- central("cov_bmi.txt")
  stopifnot(ncol(refcov)==14)
  refcov <- cbind(codes,refcov)
  cat("Covariate check uses sex.txt\n")
  std <- scale(refcov)
  stopifnot(all(is.finite(std)))
  q <- qr(cbind(1,std))
  mismatch <- max(abs(qr.resid(q,Xs)))
  cat("Central design rank",q$rank,"max projection residual",mismatch,"\n")
  stopifnot(q$rank==16,mismatch<1e-4)
  g <- tab(path("gctaquan.fastGWA"),TRUE)
  stopifnot(all(c("CHR","SNP","POS","A1","A2","N","BETA","SE","P")%in%names(g)),
    !anyDuplicated(g$SNP),setequal(b$SNP,g$SNP),all(num(g$N)==n))
  g <- g[match(b$SNP,g$SNP),]
  same <- b$A1==g$A1 & b$A2==g$A2
  flip <- b$A1==g$A2 & b$A2==g$A1
  stopifnot(all(xor(same,flip)),all(g$CHR==b$CHR),all(num(g$POS)==num(b$POS)))
  beta <- num(g$BETA)*ifelse(flip,-1,1)
  se <- num(g$SE)
  p <- num(g$P)
  cat("Alleles same",sum(same),"flipped",sum(flip),"GCTA zero P",sum(p==0),"\n")
  stopifnot(all(se>0),all(p>0 & p<=1))
  # Back-transform the phenotype so reported effects are in the input units.
  ys <- sd(Y); yc <- mean(Y)
  stopifnot(ys>0)
  set.seed(2025)
  j <- if(full) seq_len(m) else sort(unique(c(sample.int(m,min(m,128)),head(order(p),32),head(which(flip),16))))
  sites <- lapply(sites,function(d){
    d$x <- transformX(d$x)
    d$y <- (d$y-yc)/ys
    if(!full)d$g <- as.matrix(d$g[,j,drop=FALSE])
    d
  })
  cat("Testing",length(j),"SNPs; full =",full,"\n")
  t0 <- proc.time()[3]
  f <- fm_fit_quantitative(sites,TRUE,block=2048L,cpp=cpp,progress=TRUE,fast_check=cpp)
  cat("Masked fit seconds",proc.time()[3]-t0,"\n")
  stopifnot(all(is.finite(as.matrix(f))))
  if(!full){
    plain <- fm_fit_quantitative(sites,FALSE,block=2048L,cpp=cpp,progress=TRUE,fast_check=cpp)
    G <- pool("g")
    ref <- t(vapply(seq_along(j),function(i){
      z <- lm.fit(cbind(X,G[,i]),Y)
      stopifnot(z$rank==17)
      est <- unname(z$coefficients[17])
      std <- sqrt(sum(z$residuals^2)/z$df.residual*chol2inv(qr.R(z$qr))[17,17])
      t <- est/std
      lp <- log(2)+pt(-abs(t),z$df.residual,log.p=TRUE)
      c(beta=est,se=std,t=t,P=exp(lp),logP=-lp/log(10))
    },numeric(5)))
    check <- function(x,label){
      x[,1:2] <- x[,1:2]*ys
      diff <- abs(as.matrix(x)-ref)
      cat(label,"vs pooled lm.fit max absolute differences\n")
      print(apply(diff,2,max))
      stopifnot(max(diff/(1+abs(ref)))<1e-6)
    }
    check(plain,"Plain");check(f,"Masked")
  }
  f[,1:2] <- f[,1:2]*ys
  z <- data.frame(b[j,],f,flipped=flip[j],beta_gcta=beta[j],se_gcta=se[j],P_gcta=p[j])
  saveRDS(z,file.path(out,"results.rds"))
  ag <- data.frame(N=n,M=length(j),r_beta=cor(f$beta,beta[j]),r_se=cor(f$se,se[j]),
      r_stat=cor(f$t,beta[j]/se[j]),r_logP=cor(f$logP,-log10(p[j])))
  print(ag)
  tsv(ag,file.path(out,"agreement.tsv"))
  if(full){
    disc <- do.call(rbind,lapply(c(5e-8,.05/m),function(cut){
      u <- f$P<cut; v <- p<cut
      data.frame(cut,fed=sum(u),gcta=sum(v),shared=sum(u&v),fed_only=sum(u&!v),gcta_only=sum(v&!u))
    }))
    print(disc)
    tsv(disc,file.path(out,"discoveries.tsv"))
    tsv(z[pmin(f$P,p)<max(disc$cut),],file.path(out,"significant_union.tsv"))
    tsv(z[head(order(abs(f$logP+log10(p)),decreasing=TRUE),100),],file.path(out,"top100.tsv"))
  }
}
if(sys.nframe()==0){
  args <- commandArgs(TRUE)
  stopifnot(length(args)==4L, args[4] %in% c("pilot","full"), dir.exists(args[1]),
            dir.exists(args[2]), !length(list.files(args[2],all.files=TRUE,no..=TRUE)), dir.exists(args[3]))
  stopifnot(requireNamespace("BEDMatrix"),requireNamespace("RcppParallel"))
  for(s in c("check.cpp","step3_parallel.cpp"))Rcpp::sourceCpp(file.path("src",s),cacheDir=args[3])
  RcppParallel::setThreadOptions(numThreads=8L)

  run_bmi(args[1],args[2],BEDMatrix::BEDMatrix,TRUE,args[4]=="full")
}
