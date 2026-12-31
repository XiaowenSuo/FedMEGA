# Repartition the same records without changing genotypes or phenotypes.
# From the repository root: Rscript --vanilla tests/test_site_count.R [output.tsv]
source("R/load.R")
set.seed(145)
n <- 6000L
m <- 128L
X <- cbind(intercept=1, sex=rbinom(n,1,.5), matrix(rnorm(n*5),n))
G <- matrix(rbinom(n*m,2,.3), n,dimnames=list(NULL,paste0("sim",1:m)))
y <- rbinom(n,1,plogis(-1+.2*X[,3]+.35*G[,1]))
z <- .3*G[,1]+X[,3]+rnorm(n)
ord <- sample.int(n)
scan <- function(k,layout) {
  weights <- if (layout=="equal") rep(1,k) else seq_len(k)
  cut <- round(n*c(0,cumsum(weights))/sum(weights))
  ix <- setNames(lapply(seq_len(k),function(j) ord[seq.int(cut[j]+1L,cut[j+1L])]),paste0("S",seq_len(k)))
  stopifnot(identical(sort(unname(unlist(ix))),seq_len(n)))
  d <- lapply(ix,function(i) list(x=X[i,,drop=FALSE],g=G[i,,drop=FALSE],y=z[i]))
  model <- fm_fit_binary_null(lapply(d,"[[","x"),lapply(ix,function(i) y[i]),backend="R")
  b <- fm_step3_masked(model,lapply(d,"[[","g"),block_size=64L)
  q <- fm_fit_quantitative(d,TRUE,block=64L)
  stopifnot(model$converged,all(b$status=="OK"),identical(b$SNP,colnames(G)),
            all(is.finite(c(b$pval,q$P))),nrow(q)==m)
  list(tau=model$theta[2],bp=b$pval,qp=q$P,small=min(lengths(ix)),large=max(lengths(ix)))
}
ref <- scan(3,"equal")
res <- do.call(rbind,lapply(c("equal","unequal"),function(layout)
  do.call(rbind,lapply(c(2,3,4,5,10,20),function(k){
    a <- if(k==3 && layout=="equal")ref else scan(k,layout)
    data.frame(layout=layout,J=k,n_min=a$small,n_max=a$large,tau=a$tau,
               delta_tau=abs(a$tau-ref$tau),max_delta_P_binary=max(abs(a$bp-ref$bp)),
               max_delta_P_quantitative=max(abs(a$qp-ref$qp)))
  }))))
print(res)
stopifnot(max(res[,6:8])<1e-6)
if(length(commandArgs(TRUE)))write.table(res,commandArgs(TRUE)[1],sep="\t",row.names=FALSE,quote=FALSE)
cat("PASS site-count check across 12 partitions\n")
