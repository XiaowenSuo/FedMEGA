# Small, fully synthetic examples of the study design.
source("R/load.R")
simulate_panel <- function(seed=301L, h2=.3, n=900L, m=200L) {
  stopifnot(h2>0, h2<.9, n>=150L, m>=30L)
  set.seed(seed)
  X <- cbind(Intercept=1, sex=rbinom(n,1,.5), matrix(rnorm(n*5),n))
  colnames(X)[3:7] <- paste0("PC",1:5)
  G <- matrix(rbinom(n*m,2,.35),n,dimnames=list(NULL,paste0("sim",seq_len(m))))
  causal <- sample.int(m,20)
  genetic <- lm.fit(X,drop(G[,causal] %*% rnorm(20)))$residuals
  covariate <- drop(X %*% c(0,.3,rep(.2,5)))
  y <- drop(scale(genetic))*sqrt(h2) + drop(scale(covariate))*sqrt(.1) +
       rnorm(n,sd=sqrt(.9-h2))
  ix <- split(seq_len(n),rep(c("N","M","S"),length.out=n))
  list(X=lapply(ix,function(i) X[i,,drop=FALSE]), G=lapply(ix,function(i) G[i,,drop=FALSE]),
       continuous=lapply(ix,function(i) y[i]), binary=lapply(ix,function(i) as.numeric(y[i]>qnorm(.7))),
       causal=causal)
}
summarize_scan <- function(logP, causal) {
  stopifnot(all(is.finite(logP)),length(causal)==20L)
  hit <- logP > -log10(.05/length(logP))
  data.frame(variants=length(hit), discoveries=sum(hit), causal_hits=sum(hit[causal]),
             power=mean(hit[causal]))
}
